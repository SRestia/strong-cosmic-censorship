# L 第一轮　可见边界逐点问题与紧初值因果归约

## 准备阶段的设想

先用[交接目录](<../../Claude/work/OP56-025-独立标准轮-20261226/>)的 I.md §6、D.md §3、稿_总纲 §2 的记号。T 为大好环，b 为小图卡的尺度。过去集在初始面上无界的边界点称为可见。已知稿件按三维体积排除正测度可见，剩下的困难在一根极细的可见管。要把所有延拓归到紧初值问题，排除稠密可见已足够。

在半径逐层变小的球上记 y=∫u_t dx，u_t 为剩余时间。前沿从无穷远过来，被裁到投影球中的末截面积 a，满足 y≲a^{3/2}。源脉冲前的背景固定。旧稿的单侧脉冲最多可用面能密度量级 E=ε a^{-1/2}，约束的牛顿势临界；测到的图卡能量下界在穿越高度 h 时是 c E h² a²/v（v 为相应段仿射长的面积积分），故只有 v≳ε h² y，临界。目标为增益 a^{-δ}，δ>0 可以很小。还需解决 h→0 时图卡换坐标以及迭代常数问题。

### 构造

到达 S_t 的内行零向量 k，归一 -g(k,n)=1。把初始面改为横截完全相同的入射零面 F_t 的新面，在横向半径 r 以内沿 k 方向施加快度 λ，使 -g(k,n')=B^{-1}，B=e^λ。新 k'=Bk，仿射阶段缩为原来的 1/B，所用脉冲能量不变就可望多得 B。局部模型为 X(x)=Λ_{λ(|x|)}(0,x)，在 Λ 所用的空间方向为 1 时，诱导度量恰为 δ−(x¹)²dλ²。令 λ 在 [r,R] 中按 α log(R/ρ) 变化，于内外截平，则畸变 O(α²)，K=O(α/ρ)，B≈(R/r)^α。只在好环上改面，R 可缩为 T 的负幂，未必改变端上的一阶加权平方可积性质。初值空间考察光滑经典类在 C∞loc 加 h−δ 一致衰减、加 ∥〈ρ〉^w(∂h,K)∥₂ 下的闭包，0<w<1/2。优先争取点态标准幂权。

### 待证事项

1. 原面到新面的移位需足够局部，F_t 截面变动不能让共轭点提前。单侧约束在外侧用向外锥解算子，处理 K=O(α/ρ) 的临界项。I 席与我分别攻。
2. 若 a 很小但方向被高度打散，可直接加大面能密度。希望用一次或少量大快度局部变形涵盖坏的集中部分，或从打散部分抽取相同质量。
3. 另一图卡中的射线高度差要在所有小尺度上有下界。近 Minkowski 图卡若具有任意小的幂损失的双 Hölder 性，则有 h^{1+ε}，但须证公共过去域足够且切向漂移可控。初始尺度用板上锚点比较。
4. 取 h_j~(j+1)^{-2}，时间步长也多项式下降。所需大 T 可能依赖 α 及邻域，须在同一个开集内选择背景，保证所用球的参数不会随 T 失控。
5. 即使逐点排除成功，也只把终局归到紧集初值，不把它当作终局。


## 重新选主攻线（00:32:51 后）

切片构造交 I。亲自研究覆盖局部反例的必要充分条件。基点为旧 GPT §2 的可测选择与 §5 的时空有限路径试验。设标准 X 下可延拓数据非贫乏，能否利用极大性，把剩余集上的强收敛选择，升级为不随尺度退化的整族几何控制？反向看，一个光滑紧过去是否能在微扰下保持可延拓，哪些条件只需在奇点因果过去内检验？寻找**真正**改变局部自由度的机制。特别区分波包能量能否穿出未来域与初始扰动是否能在全部大尺度下保持任意 C^m 小。


主攻起点 00:34:17 UTC。

## 1. 重新判别局部回归

C 席指出 Claude 目录 M3.md 引理 2 的问题。不同生成元上有越来越多次返回，不能据此说极限在同一延拓中返回无穷次。只保留 MGHD 和延拓的一小块，同一光线可从此在延拓中“离开每个紧集”。反例见 R1-C.md。下面我给出不计返回次数的替代定理。

设光滑四维整体双曲时空满足零收敛条件，取任一 C⁰ 未来延拓边界图卡 $V=\{t<f(x)\}$，下侧在 $I^+(\Sigma)$，$\partial_t$ 未来类时，$t$ 时间坐标，$f$ Lipschitz，图与上下壁有正间距。以下在底域 $D$ 内局部论证。记
\[
 P_x=\bigcup_{t<f(x)}I^-_M((t,x)),\quad G^{ab}=\sqrt{|\det g|}\,g^{ab},
 \quad X^a=G^{ab}(f(x),x)\partial_b(f-t).
\]
$P_x$ 是竖线的终端不可分解过去集（TIP）。取可数稠密点列 $q_i\in M$，用 $\ell(x)=(1_{q_i\in P_x})_i$ 编码。编码可测且无损，因为开过去集内每点都严格先于其中某个 $q_i$。本节所说的相同过去只用 $M$ 内的时序。


**定理 L1（面积消失时的回归）。** 设 $S_j\subset I^+(\Sigma)$ 为紧无边光滑类空二面，也可为有限族，两支未来零膨胀均非正，合计面积 $a_j\to0$，整族最终离开 $M$ 每个紧集。记
\[
 H_j=\{x:P_x\cap S_j\ne\varnothing\},\qquad 1_{H_j}\stackrel{*}{\rightharpoonup}w
\]
（可取子列）。则 $0\le w\le1$，图在 $w\,dx$ 几乎处处类光，且每个有界 Borel 函数 $F$ 都满足
\[
 \partial_i\{wX^iF(\ell)\}=0\quad\text{于 }D. \tag{1}
\]
对 $w\,dx$ 几乎每个 $x$，图上有一条经过它、向过去未来两侧均延伸一段的类光 Lipschitz 曲线，沿它几乎处处 $P_y=P_x$（弧长意义）。在任意小邻域里都有不可数个同过去点。存在 $M$ 中一条未来不可延拓类时曲线交替趋于任意指定的两个同过去点，其 TIP 仍是 $P_x$。

**推论。** 若 $E$ 是可测集，且对几乎每个 $x\in E$，同过去纤维在点旁不含正长度的可求长部分（例如局部至多可数，或有强因果的延拓邻域），则 $|H_j\cap E|\to0$。不要求每个 $x$ 被所有大 $j$ 击中。若一族极小 TIP 可数，且每个都在自己的过去遇到一列上述面积趋零、逃离紧集的面，则 $E$ 中包含其中任一 TIP 的点集零测。可数性在这里用于对各自不同的面列取并。


**证明。** $W_j$ 为竖线上 $J^+(S_j)$ 的最早时间，不相交置为 $f$。在任一内紧底域上 $0\le f-W_j\to0$ 一致。否则逃逸的 $S_j$ 会遇到固定紧集的因果过去与 $J^+(\Sigma)$ 的交，违背整体双曲性。用近竖直线段类时得 $W_j$ 一致局部 Lipschitz（高过 $f$ 时用 $f$ 截断），$H_j=\{W_j<f\}$。记 $X_j$ 为代入 $W_j$ 的 $X$。由 $W_j=f$ 处梯度几乎处处相同及线性，
\[
 1_{H_j}X_j=X_j-X+1_{H_j}X\rightharpoonup^* wX. \tag{2}
\]
对 $S_j$ 两族零法线从源到首个割点（含被另一张面截断）之前参数化。交于 $S_j$ 自身的投影零测。割点集投影也零测，用零指数映射对割时图像的面积公式即可。若 $k$ 为未来仿射切向，$\omega=-g(k,\partial_t)$，$\mathcal A$ 为截面面积相对初始面的雅可比，Raychaudhuri 给 $0\le\mathcal A\le1$ 且沿线非增。投影公式为
\[
 dx=|\det g|^{-1/2}\mathcal A\omega\,ds\,dA_{S_j},\qquad
 X_j^a=\sqrt{|\det g|}\,k^a/\omega. \tag{3}
\]
第一式由时空体积型插入 $\partial_t,k$ 及两条截面切向得到，第二式来自零法向归一化。


在内紧底域选固定小高度 $b_0$。前沿上不能在图卡内向后保留 $b_0$ 的点只可能属于该射线从源起第一段未离开图卡的前 $b_0$ 高度。其投影测度 $\le C b_0 a_j$，因 $\omega\,ds\asymp dt$。对弱星收敛子列可再取 $\sum a_j<\infty$。则 $w\,dx$ 几乎处处有无穷多个 $j$ 击中且能向后保留一段。沿这些段 $W_j\to f$ 和斜率界给出图上一条过去因果段。可微处由图的非时序性知切面类光。

取 $\psi\in C_c^\infty(D)$，先令 $F$ 依赖前 $m$ 位，沿生成元用内部标签 $\ell_j=(1_{q_i\ll_M(W_j(x),x)})_i$。式 (3) 将
$\int_{H_j} F(\ell_j)X_j^i\partial_i\psi\,dx$
化成每条射线上的
$\int\mathcal A F\,d(\psi\circ x)$ 再按起点积分。测试函数在离开图卡的段上置零。在任一有限内部参数处，横向支集避开侧壁，低处固定条带与晚期前沿不交，顶图不在 $M$，故无跳跃。每一位沿完整射线单调，至多跳一次。$\mathcal A$ 单调且总降幅至多 1。因此即使有任意多个返回段，对整条射线分部积分给界 $C(1+m)\|\psi\|_\infty\|F\|_\infty$。可先在割点前截断，端项一致有界，最后用 (3) 的绝对可积性。因此原积分绝对值至多上界乘 $2a_j$。这一步承接 M3.md 定理 1 的投影公式，改用整条射线的有界变差消去返回次数。


逐点有 $1_{H_j}|F(\ell_j)-F(\ell)|\to0$，因为固定过去点与竖线上某一内点已有严格时序关系。由有界收敛及 (2) 得 (1) 的柱函数版本。对每个测试函数的推前有限符号测度用单调类定理即可得全结论。

将 $w\,dx$ 按 $\ell$ 分解为条件测度 $\mu_\lambda$。对几乎所有 $\lambda$，向量测度 $X^i\mu_\lambda$ 内部无散，集中在 $\ell=\lambda$（先取可数稠密测试族）。乘光滑紧支非负截断 $\eta$ 即得正规一维流。它无环，因为方向沿图高严格上升，$X^i\partial_i f=X^0\ge c>0$ 在 $w\,dx$ 几乎处处，因而也在几乎每个条件测度下几乎处处成立。具体地，对同向子流用 $f$ 的光滑卷积作测试，梯度在 Lebesgue 点收敛，若子流是环则质量为零。

用 [Paolini–Stepanov 定理 5.1](https://arxiv.org/pdf/1303.5664) 的无环流分解（欧氏情形即 Smirnov 定理），质量无损，故几乎所有分解弧弧长几乎处处有原方向和标签。提升到图上是未来类光 Lipschitz 弧，且 $f$ 沿弧严格增加（按底域弧长导数至少为正常数）。端点不计长度。对取值 1 的区域耗尽 $D$ 的截断逐次应用即得所述穿点性质。这里用的是几乎处处同标签，不需要度量在边界有因果推移性质。


两个同过去点的竖线上可交替选严格类时递增的点，分别共尾，连接成类时曲线。其过去正是共同 TIP，故未来在 $M$ 内不可延拓；若需光滑可在各小接头保留共尾性地修光。它在该延拓内有两个不同聚点，破坏这两点的强因果性。推论由弱星子列及有界收敛立即得到。$\square$

**适用范围与限制。** 结论用到内侧零收敛条件和连续延拓，未用联络正则性。$H_j$ 只涉及未来锥与给定图的关系，不要求球拓扑。它证明共同小陷俘面序列有正测度影响时必出现原时空的时序回归，不能由面序列本身推出影响零测。R1-C.md 另查同一列面能否覆盖不可数个极小 TIP。


## 2. 由时距与局部闭一形式得到边界的面积不等式

以下只需类时收敛条件，未来边界图仍只需 C⁰。目标包括局部初值内部的无穷时长、可见边界和一部分反复绕行的边界。沿用 (1) 的 $G,X$；$X^{\rm sp}$ 指三个空间分量。

**定理 L2。** 令 $\Sigma_0$ 为光滑类空 Cauchy 面。先取 $\alpha=0$，记 $L(q)=d(\Sigma_0,q)$。则任一边界图卡上
\[
 E=\{x:\lim_{t\uparrow f(x)} L(t,x)=\infty\},\qquad
 \operatorname{div}_x(1_E X^{\rm sp})\le0. \tag{4}
\]
在 $E$ 上几乎处处切面类光。不需要假设 $E$ 有内点、沿边界生成元饱和或存在无穷长的单条类时曲线。

更一般地令 $\alpha$ 是 $M$ 上对未来因果向量非负的光滑一形式，图卡分量有界。令 $\mathcal D$ 是 $I^+(\Sigma_0)$ 中相对开过去集，从 $\Sigma_0$ 到其中任一点的过去因果块（含初始边）均在 $\alpha$ 闭的开域内。可取去掉 $J^+(\operatorname{supp} d\alpha\cap J^+(\Sigma_0))$ 所余部分。在 $\mathcal D$ 上取
\[
 L(q)=\max_{\gamma:\Sigma_0\to q}\left\{\operatorname{length}(\gamma)+\int_\gamma\alpha\right\}.
\]
要求图卡的高处位于 $I^+(\Sigma_0)$；$E$ 只计竖线在 $\mathcal D$ 内趋于图且 $L\to\infty$ 的点。则 (4) 仍成立。此项不需要 $\alpha$ 在 $\mathcal D$ 上恰当。


广义情形另要求初始的正膨胀一致有界。令 $n$ 是 $\Sigma_0$ 的未来单位法向，$Z=(\alpha|_{T\Sigma_0})^\sharp$，初始速度 $U_0=\sqrt{1+|Z|^2}\,n+Z$。此处膨胀为从上述速度发出的单位速测地流的散度在初始处的值。只要 $K$ 有界且 $Z$ 光滑紧支即满足。局部过去统一落在紧块时只需相应紧块上的界。$\alpha=0$ 不需此条件。

**证明。** 因果紧性给最大值。在紧因果块内用光滑时间参数，曲线等 Lipschitz，线积分沿一致收敛曲列连续，固有长上半连续。闭性使局部固定端点改动只需极大化固有长。故极大线是测地线，且类时（若为零，稍移初点使首段类时得到平方根阶收益，而初始势损失至多线性）。按初端一阶变分，$g(U_0,v)=\alpha(v)$ 对切向 $v$ 成立。末端则 $dL=\alpha-U^\flat$，其中 $U$ 为终端未来单位速度。

局部 Lipschitz 性可从最末一段的光滑下支撑得到。确实，终点在小紧邻域内变动时初始位置落于固定紧块内，初速有界，全部极大段在固定紧因果块内。以时间参数计欧氏长度有界，平行移动控制速度，故可一致选一小段无共轭的类时末段，换末点给上下差商有界。可微点所有极大段有相同末速，故唯一。


极大段在首割时前可用 $(s,y)\mapsto\exp_y(sU_0(y))$ 表示，$s$ 为固有长。局部取 $\alpha=dA$，首段距离势为 $s-A(y)$，梯度为 $-U$。取一个足够早且在原初片以后的小类空正交等势片，改变交点时沿首段测地流从原初片接入，余段只比较普通长度（窄管上闭形式有原函数）。因而正交焦点后不能再极大。割前若有两条极大段，由折角改进也不可能。割时图像零测，也可用可微点唯一性和 Sard 定理，在唯一且非临界处以极大段紧性得局部光滑参数化。
 
写 $dV_g=J\,ds\,dy$。无旋、类时收敛及 Raychaudhuri 给
\[
 \theta=\partial_s\log J,\qquad U\theta=-|\nabla U|_{U^\perp}^2-\mathrm{Ric}(U,U)\le-\theta^2/3 .
\]
故一般有 $\theta\le C$，$\alpha=0$ 时 $\theta\le 3/L$。对流线积分到割时或首次离开 $\mathcal D$，端点只给负散度。将 $U$ 在 $\mathcal D$ 外延为零，上述散度上界以分布意义成立（只在 $\Sigma_0$ 上方测试）。


取 $0\le\phi\in C_c^\infty(1,2)$，积分为 1，$\Phi$ 为其从左端起的原函数。令
\[
 Y_T=T^{-1}\phi(L/T)U,\qquad b_T=\Phi(L/T).
\]
在 $\mathcal D$ 外 $Y_T=0$。图卡内靠近图的部分
\[
 \operatorname{div}_g Y_T\le (C/T)1_{\{T\le L\le2T\}}+
 C T^{-2}(1+|\alpha(U)|)1_{\{T\le L\le2T\}}.
\]
因为 $U L=1+\alpha(U)$。图卡中 $|U|\lesssim \partial_tL$，因此按竖线积分，右边的体积积分为 $O(T^{-1})$，且 $Y_T dV_g$ 总变差局部一致有界（直至顶图、横向取内紧集）。对空间非负测试 $\psi$，下方截断可放在 $L$ 有界处。上方乘随全局 Cauchy 时间非增的截断再放到无穷，其导数项只会使 $-\int Y_T(\psi)$ 的上界减小。支集确实紧，因为图下高处在某固定紧底片的因果未来，截至有限 Cauchy 时间紧，且趋图序列离开 $M$ 的每个紧集。于是
\[
 -\int_V \partial_i\psi\,Y_T^i\,dV_g\le C_\psi/T.
\]


最后看 $Y_T^a dV_g=-G^{ab}\partial_b b_T\,dt\,dx+O(1/T)\,dt\,dx$（只在 $\mathcal D$ 内）。在小底域上将 $\mathcal D\cap V$ 截至图卡高处，是 Lipschitz 图 $t<l(x)\le f(x)$，有必要时把空竖线的图高设在底壁。由过去集性质和窄锥直接得到 Lipschitz 性。顶迹 $b_T(l(x)-,x)$ 在 $T\to\infty$ 时几乎处处趋于 $1_E$。特别 $l<f$ 处 $L$ 有界，因为趋近 $M$ 内一点的曲线，其整个因果过去至初面在固定紧集内。$b_T$ 内部有界、点态趋零，$\partial b_T$ 一致可积到边（此处仅指总 $L^1$ 范数有界）。用分部积分，$\partial b_T\,1_{\mathcal D\cap V}\,dt\,dx$ 在高处弱星趋于 $1_E(1,-Df)\,\delta_{t=f}\,dx$，用了 $Dl=Df$ 在相等集几乎处处成立。因此可乘连续 $G$，得到 (4)。

若 $x\in E$，取趋近它的竖线点及极大曲线。每条曲线向后走一固定小图卡高度。这一段的长度和一形式积分一致有界，其上的 $L$ 一致趋无穷。极限故在图上且为因果曲线。因此 $E$ 上图可微处均为类光。$\square$


### 2.1 能覆盖的边界

(4) 的 $E$ 包括过去中有一条无穷固有长曲线的点。还包括本题标准全阶渐近平坦初值的所有可见点。取 $\Sigma_0=\Sigma$。若竖线有一列点 $p_j$ 的过去可到半径 $R_j\to\infty$ 的初始点，则从该初始点出发至 $p_j$ 的曲线在远端必须走过一个坐标时间 $cR_j$ 的初始板。确实，以 $R_j$ 缩放，以初始点为中心取固定小球，全阶衰减给出统一的近 Minkowski 短时 Cauchy 柱。缩小中心柱后，从中心出发的因果曲线走到 $cR_j$ 前不会离开，且这段所在内柱的过去落在原球内。$p_j$ 在固定图卡内一点的时序未来，其初始过去还含固定紧块的一点，不会在内柱。走到 $cR_j$ 处的点可从其正下方初始点走等坐标竖线，得 $L(p_j)\gtrsim R_j$。这里不对弱渐近平坦范数作此断言。

反过来，$L$ 在某竖线趋于无穷只给长曲线段，不把它直接等同于存在一条无限长曲线。若初始过去相对紧且附近有严格 Jang 上障碍，则这种无界性由 R1-G.md 的有限高度比较排除。


### 2.2 绕行的局部应用

设两个不同竖线顶点有共同过去 $P$，在同一小图卡满足 $f(x)<a<b<f(y)$，$b,a$ 均足够靠近 $f(y)$。取 $\alpha=\zeta(t)\chi(z)\,dt$，$\zeta\ge0$ 光滑紧支在 $(a,b)$，积分 1，空间截断 $\chi$ 在 $y$ 周围半径大于 $C(f(y)-a)$ 的球上为 1，在底域内紧支。$C$ 大于图卡中因果线的坐标速度上界。在 $M$ 其余部分零延拓，所得形式在 $M$ 内光滑，因为支集不碰侧壁、底壁，图上极限点不在 $M$ 中。

若横向过渡带上满足
\[
 z\in\operatorname{supp}d\chi,\ f(z)\in\operatorname{supp}\zeta
 \ \Longrightarrow\ P_z\not\subset P, \tag{5}
\]
则 $P$ 内充分晚的部分与 $\operatorname{supp}d\alpha$ 分离。否则可取趋于顶图的点列在 $P$ 内、在闭支集中；图点的每个严格过去点按窄锥和时序传递均在 $P$，矛盾。有限部分由 Cauchy 时间截去。$P$ 是过去集，故截去后它在 L2 的 $\mathcal D$ 中。初始面可取在原面未来作紧支弯曲、越过这块紧集的面（局部初始过去相对紧时只需在相关因果块内处理），高处图卡也可再缩，$\alpha$ 仍取自大图卡。


沿 L1 末尾的交替曲线，从 $x$ 一侧到 $y$ 一侧的每一趟，最后留在图卡的一段必从 $a$ 下方穿至 $b$ 上方，因斜率界不允许从侧面抄近路。故每趟至少积 1，$x,y$ 均在 (4) 的 $E$ 中。只要另一个竖线具有同一过去，也可用时序关系接上而得同样的 $L\to\infty$。这只用局部绕行；即使整条空间回路在初始流形中可缩，亦有可能满足 (5)。对满足严格余量的此类绕行，支持带和截断可从可数族中选取。

**限度。** (4) 给的是带 $1_E$ 的分布不等式。它不保证单根绕行有正测邻域，不给出无剪切或 Killing 对称，也未证明 (5) 自动成立。未用前沿剪切的估计，故与 Claude J.md 定理 T3 的覆叠论证互补。终局仍须用真空及泛型性排除这些可能。


## 3. 周期 Gauss 零管的边界剪切

### 3.1 目标与假设

以下是我的独立路线。J4.md 的 (S) 要求零剪切，R1-F.md §1 用第二族光滑零面得到这一点。这里仅从单侧 Gauss 零管出发，不假设第二族无焦，允许割迹造成的 Hessian 奇异测度。额外限制在法向渐近式。先写周期积管，论证实际只在一个内管及略大的外管上用。

**定理 L3。** $v\in\mathbb R/L\mathbb Z$，$x$ 在二维开集，$0<r<r_*$。光滑真空度量
\[
 g=2dv(dr-\psi\,dv)+\gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv)
\]
连续到 $r=0$，$\gamma>0$，$\psi(0)=0,\ \beta(0)=0$，切向一阶导数在每个内管至边界均平方可积。设有常数 $\kappa>0,\delta>0$，使
\[
 |\psi_r+\kappa|+\sqrt r\,|\beta_r|+r|\gamma_r|\le C r^\delta. \tag{5a}
\]
则 $\gamma(0,v,x)$ 不随 $v$ 变化。只需要零收敛条件。证明不用给切向高阶导数任何增长率。

把 $\delta$ 减小到 $(0,1/4)$。约定 $A=\sqrt{\det\gamma}$，$a=A\gamma^{-1}$。由假设，
$\psi=-\kappa r+O(r^{1+\delta})$，$\beta=O(r^{1/2+\delta})$，$\gamma-\gamma_0=O(r^\delta)$。在 $v$ 的覆盖空间上工作。所有角域的估计均可缩小一个固定余量。


### 3.2 构造允许割点的辅助前沿

以 $v=0,\ r=s,\ s\in[s_0,2s_0]$ 为起始截面，$s_0>0$ 固定充分小。$h(v,x;s)$ 为能到达 $(v,x)$ 的最大深度。即取终点 $x$、初点自由，按下式演化后对 $r(v)$ 取最大值，
\[
 \dot r=\psi-\tfrac12|\dot x-\beta|_\gamma^2,\qquad r(0)=s.
\]
这是未来因果条件中取等号的情形，$v$ 不变的未来段只能降低 $r$。标量比较及终点固定而 $x$ 恒定的竞争路径给
\[
 c\,s e^{-\kappa v}\le h(v,x;s)\le C\,s e^{-\kappa v}. \tag{6}
\]
事实上 $r'\le-\kappa r/2$，$\int r^\delta dv\le C s^\delta$；下界用 $|\beta|^2=O(r^{1+2\delta})$。任意竞争路径只要深度保持正，后半程从时刻 $u$ 起的总角位移 $\le C\sqrt{r(u)}$，因为逐单位段有 $\int|\dot x-\beta|^2\le C r(u)$。故可在稍大角域中完整构造，路径不碰侧面。内区的最优路径每条初段同样最优。


在任一有限时间窗，近最优路径处于正深度紧块。可用时间 $v-r$ 参数化，因果锥给一致速度界，极限曲线存在；严格类时段可改进末端，故极大者是正交于初始截面的零测地线。$dv=0$ 的纯径向零线不能到达 $v>0$，且若某点处 $dv=0$，由测地唯一性整条线均为此型。也可对控制式直接用 $\dot x$ 的弱 $L^2$ 紧性，损失的深度由标量比较补回。将最优路径末段用坐标平移加截断作端点变化，标量方程给统一光滑下支撑。其一二阶依赖的常数允许随有限窗变动（正深度紧块上系数光滑，变分方程系数由 $C(1+|\dot x|^2)$ 控制；改末时可重参数化）。故 $h$ 局部 Lipschitz 且半凸。割时图像零测，割前光滑最优分支覆盖几乎处处。这里同样用首个焦点后不极大、两条不同最优线相交后不再极大及光滑指数映射的面积公式。

记 $p=d_xh$，所有系数都在 $r=h$ 取值。前沿方程及其切向为
\[
 h_v=\psi-\beta\cdot p+\tfrac12|p|^2_{\gamma^{-1}},\qquad
 V=\beta-\gamma^{-1}p,\qquad
 k=\partial_v+V^A\partial_A+(\psi-\tfrac12|p|^2_{\gamma^{-1}})\partial_r .
\]
最优线在 $v$ 参数下满足 $\nabla_k k=b k$，
$b=\psi_r-\beta_r\cdot p+\tfrac12(\gamma^{-1})_r(p,p)$。这由取 $d(r-h)$ 的平方范数再求微分即得。


沿最优线，$\int_0^v |p|^2/r\le C$，因
$\frac d{dv}\log r=-\kappa+O(r^\delta)-|p|^2_{\gamma^{-1}}/(2r)$，再用 (6)。故
\[
 \int_0^v|b+\kappa|\,du\le C s^\delta,\qquad
 B=\partial_s h=\exp\!\int_0^v b\,du\asymp e^{-\kappa v}. \tag{7}
\]
第二式在正则点由参数微分或固定最优控制的一阶变分得到；在割点不需要成立。因 $h$ 对 $s$ 局部 Lipschitz，(7) 的两侧界给整段双 Lipschitz 换元，常数按 $e^{-\kappa v}$ 伸缩。

取长整数周期后的固定窗口 $v=m L+u$，$u$ 在任一固定有界区间，$R=e^{-\kappa mL}$。以下积分均可含 $s_0\le s\le 2s_0$。由图方程直接积分并吸收 $\beta p$，
\[
 \int |p|^2\le C R,\qquad
 \|(\partial_x g,\partial_v g)(v,h,x)\|_{L^2(du\,dx\,ds)}=o(R^{-1/2}). \tag{8}
\]
第二式使用 (7) 及原管能量的绝对连续性。还可在 (8) 第二式左方加入拉回后的 $\partial_x\gamma(v,h,x)$（全导数），因附加项 $\gamma_r p$ 的范数为 $O(R^{-1/2+\delta})$。


### 3.3 膨胀趋零及割点前的剪切

上标 $h$ 表示拉回前沿。按分布写
\[
 C=\tfrac12(\partial_v\gamma^h+\mathcal L_V\gamma^h),\quad
 \Theta=A^h\operatorname{tr}_{\gamma^h} C
 =\partial_v A^h+\partial_A(A^h V^A).
\]
在正则部分 $C$ 是 $k$ 的第二基本形式，$\theta=\Theta/A^h$ 是膨胀。在每个有限窗这些都是测度，$C$ 的奇异部分为 $-(D_x^2h)_{\rm sing}$，非正定，故由 $\Theta$ 的奇异部分控制。这里所有测度均按 $du\,dx\,ds$ 或其分解理解，有限窗上可用半凸函数的局部二阶变差。

在每一正则最优线，Raychaudhuri 给
\[
 d_v\theta\le b\theta-|C|_{\gamma^h}^2,\qquad
 d_v(\theta/B)\le-\tfrac12 B(\theta/B)^2,
\]
其中 $d_v$ 为沿线全导数。起始正膨胀在固定正深度上一致有界，故 (7) 给 $\theta_+\le C_0 R$。于是 $\Theta_+\le C R\,du\,dx\,ds$。由 (8)、$A^h\to A_0$，分布极限是 $\partial_v A_0\le0$，周期性即给 $A_0$ 不随 $v$ 变。重新测试，$A^h-A_0=O(R^\delta)$ 且 $\|V\|_2=O(\sqrt R)$，故在任一内窗
\[
 |\Theta|(\text{内窗})\le C R^\delta. \tag{9}
\]


称某正则点好，若射线作为最优线向前还可走至少 $R^2$ 的 $v$ 时间；否则归入坏集 $D_R$，割迹本身体积零。在稍大的固定窗里构造，角位移界保证不碰侧壁。用稍早的截面 $v=mL+u_-$ 作标签。割前截面积雅可比是 $\exp(\int\theta)$，由正部界一致有上界。每个标签至多在最末 $R^2$ 时间不好，故
\[
 |D_R|\le C R^2. \tag{10}
\]
好点处 $\theta\ge-C R^{-2}$，否则 (7) 与 Riccati 不等式迫使在 $R^2$ 内焦聚。令 $a_*=R^{\delta/2}$，则
\[
 \frac{|C|^2}{a_*-\theta}
 \le d_v\log(a_*-\theta)+2|b| .
\]
好段是每条射线上的初段。先做无权的沿线积分，右边至多 $C\log(1/R)$，因为首端 $a_*-\theta\ge a_*/2$，末端至多 $C R^{-2}$。再用雅可比上界和 (9) 做 Cauchy–Schwarz，得到
\[
 \int_{\rm good}|C|\le C\sqrt{(a_*+R^\delta)\log(1/R)}=o(1). \tag{11}
\]
没有把坏集的 $C$ 直接丢去。它含 $D_x^2h$，即使 (10) 成立，仍须处理可能不等可积的部分。


### 3.4 一个二维椭圆估计

以下 $D$ 表示二维 $x$ 导数，范数也对固定有限参数域 $(u,s)$ 积分。考虑小参数 $R\downarrow0$，实对称矩阵 $a(x)$ 一致椭圆有界，局部 Lipschitz，取值在固定正定紧集。令 $p=Dh$，$D^2h$ 为局部有限测度，且
\[
 \|h\|_\infty=O(R),\quad\|p\|_2=O(\sqrt R),\quad
 \|Da\|_2=o(R^{-1/2}),\quad
 \operatorname{div}(a p)=F+\mu,\quad
 \|F\|_2=o(R^{-1/2}),\quad\|\mu\|_{\rm TV}=O(R^\delta).
\]
这里测度按参数作分解，函数在几乎处处正则的开集上光滑，足以逐点识别下述乘子。设 $Q\in L^2$，$\|Q\|_2=O(R^{-1/2})$。若在测度 $O(R^2)$ 的例外集之外，
\[
 \int |(D^2h)_{\rm ac}-Q|=o(1), \tag{12}
\]
则 $Q\to0$ 于内域分布。局部化可把 $h$ 乘固定截断、$a$ 插值到常矩阵，方程附加项 $O(|p|+|h|(1+|Da|))$ 并入 $F$；(12) 只在最终测试函数支集的邻域使用。


**证明。** 固定分量 $i,j$。以 $P_N$ 表示光滑低通（单位附近为 1 的紧支符号按 $N$ 缩放），$T_b$ 为符号 $\xi_i\xi_j/(b^{kl}\xi_k\xi_l)$ 的常系数乘子，$S_N f(x)=[P_N T_b f](x)|_{b=a(x)}$。冻结后逐点有
\[
 \partial_i\partial_j P_N h = S_N F + S_N\mu + e_N,\qquad
 \|e_N\|_1\le C\|Da\|_2\|p\|_2=o(1). \tag{13}
\]
误差即 $a^{kl}P_N T_b\partial_k p_l-P_N T_b\partial_k(a^{kl}p_l)$ 在 $b=a(x)$ 的值。说明三个一致估计。

* $S_N:L^2\to L^2$ 由 Plancherel 及参数 $b$ 上的 Sobolev 嵌入得到（取稍大正定参数紧集）。其核在输入变量满足标准 Calderón–Zygmund 差分界，因为冻结矩阵对该变量为常数。因此弱 $(1,1)$ 界对有限测度成立，逐参数 $(u,s)$ 积分后仍成立。在有界域上截入截出还有 $\|S_N\mu\|_1\le C(1+\log N)\|\mu\|_{\rm TV}$，由核上界 $C\min(N^2,|x-y|^{-2})$。


* 对 $m(D)=P_NT_b\partial_k$ 及其有限阶参数导数，有 $\|[m(D),a]p\|_1\le C\|Da\|_2\|p\|_2$。具体地，记两输入频率为 $\xi,\eta$，符号为 $m(\xi+\eta)-m(\eta)$。$|\xi|\ll|\eta|$ 时 Taylor 提取 $\xi$，余下是零阶 Coifman–Meyer 符号；$|\xi|\gg|\eta|$ 时第一项提取 $|\xi|$ 后同理，第二项按频带 $2^j\gg2^k$ 有 $2^{k-j}$ 的可和增益。可比频率上逐带估计，低通到 $O(2^j)$ 的 $m$ 卷积核 $L^1$ 范数至多 $C2^j$（向低频分解，等比求和），Cauchy–Schwarz 即得。这里用了经典双线性 Coifman–Meyer 定理 $L^2\times L^2\to L^1$，参见 [Muscalu 等](https://arxiv.org/abs/math/0310367) 介绍的一参数版本。最后对 $b$ 用有限阶 $W^{k,1}$ 嵌入 $C^0$ 得 (13)。
* 对固定光滑紧支测试 $\omega$ 和 $N\ge K\ge2$，
\[
 |\langle (S_N-S_K)F,\omega\rangle|
 \le C_\omega K^{-1}(1+\|Da\|_2)\|F\|_2.
\]
因为常参数高频乘子可写成 $x$ 散度，原向量乘子及各参数导数的 $L^2$ 算子范数至多 $C/K$。在 $b=a(x)$ 取值后分部，只多一个 $Da$ 乘参数导数的项，仍用参数 Sobolev 嵌入。


取 $K=R^{-2}$。对 (13) 的 $N=K$ 版本，左边测试后趋零（把两导数移到测试上），测度项至多 $O(R^\delta\log(1/R))$。故对所有 $N\ge K$，$S_NF$ 一致分布趋零。每个 $R$ 可取极大但有限的 $N$，使 $\partial_i\partial_jP_Nh$ 以误差 $R$ 逼近二阶导数的绝对连续密度，所需另删的集合测度至多 $R^2$（测度的 Lebesgue 微分）。再删去 $|S_N\mu|>R^{-3}$ 之处，测度 $O(R^{3+\delta})$。全部例外集上 $S_N F,Q$ 的 $L^1$ 均趋零，由 $L^2$ 界即可。余下部分上弱 $(1,1)$ 界分层积分给 $\|S_N\mu\|_1\le C R^\delta(1+|\log R|)$。于是 (12)(13) 使 $Q_{ij}-S_NF$ 局部 $L^1$ 趋零，证毕。

这里的小测集比较是关键。若直接把零测割迹从分布等式中去掉，将没有理由控制其奇异二阶导数。


### 3.5 完成证明

用 (8)(9) 代入
\[
 \operatorname{div}_x(a^h p)=\partial_v A^h+
 \operatorname{div}_x(A^h\beta^h)-\Theta .
\]
第一项取固定 $r$ 的偏导部分，第二项亦先固定 $r$ 求导，合在一起是 $F$，$L^2$ 范数 $o(R^{-1/2})$。余项为 $\mu$。确有 $\int |A_r h_v|\le C R^{-1+\delta}\int(R+|p|^2)\le C R^\delta$，且 $\int |(A\beta)_r p|\le C R^\delta$。$Da^h$ 也满足 3.4 的条件。

展开 $C$（下标为协变分量）得
\[
 C_{\rm ac} = Q-(D_x^2h)_{\rm ac}+o_{L^1}(1),\qquad
 Q=\tfrac12(\partial_v\gamma)^h+\operatorname{sym}\big(\gamma^h (D_x\beta)^h\big).
\]
右边括号中的导数均先在固定 $r$ 取，$\gamma^h (D_x\beta)^h$ 的 $AB$ 分量指 $\gamma_{AC}^h(\partial_B\beta^C)^h$。误差除上两类链式法则项外，仅有 $O((|\beta|+|p|)|D_x\gamma^h|)$，由 (8) 为 $o_{L^1}(1)$。(10)(11) 正是 (12) 所需。于是 $Q\to0$ 分布。反过来把固定深度偏导改回图上全导数时链式误差仍趋零，对 $\beta^h$ 分部由 (8) 亦趋零，故 $Q\to\tfrac12\partial_v\gamma_0$。得证。$\square$


## 4. 从一阶随动界与有界曲率到局部 Killing 场

### 4.1 陈述

下面亲自补足从低阶到任意高阶的一条路线。与 Claude 的 J2.md 定理 B、C 的想法有交叉，两次高阶估计的证明独立。该稿 3.1′ 的 (3.1) 后将 $\delta_nD_n^{1-\epsilon}$ 直接分成“收缩或 $D_n\le\delta_n^M$”，而在后一种情形用的中性部分假设，仍需独立检查。这里不用这一步，也不把有限阶控制在一层自动传至所有层。

**定理 L4。** 设单侧真空周期积管如 3.1，仍取常数 $\kappa>0$。令
\[
 \tau=-\log r,\quad E_0=\partial_\tau,\quad E_3=V=\partial_v,\quad E_A=\sqrt r\,\partial_A,\quad
 G_{\alpha\beta}=r^{-1}g(E_\alpha,E_\beta).
\]
假设在内管，有某 $\delta>0$ 使
\[
 \begin{split}
 &|G-G_0(x)|+\sum_{\alpha}|E_\alpha G|\le C r^\delta,\qquad
 G_0=\begin{pmatrix}0&-1&0\\-1&2\kappa&0\\0&0&\gamma_0(x)\end{pmatrix},\\
 &|r^{-1}\operatorname{Riem}(E_\alpha,E_\beta,E_\lambda,E_\mu)|\le C . \tag{14}
 \end{split}
\]
其中 $\gamma_0$ 连续正定。则该管缩小后 $g$ 在原 Gauss 坐标中光滑到 $r=0$，在内侧非空开集存在非零 Killing 场。这里无任何二阶以上坐标导数或曲率导数假设。曲率界以降指标的时空曲率书写，等价于在 $r\sim r_0,\ x=x_0+\sqrt{r_0}X$ 的小胞里 $g/r_0$ 的曲率分量有界。

(14) 是真限制，一般 $C^0\cap W^{1,2}$ 不能直接给出。若第一行除 $|E_3 G|$ 外成立，仍有 3.1 的假设，则先用 L3 得 $\gamma_0$ 不依赖 $v$，但这本身还不证明 $E_3G$ 小。这里只证明上述明确版本。主工作是得到每阶共用增长指数的估计。最后用真空特征约束逐级去掉所有增长。

### 4.2 记号与一个插值事实

在以下论证中 $\mathcal R=\operatorname{Riem}$ 全取下指标，$\nabla$ 为时空 Levi-Civita 联络。所有数组取正定的分量模。取 $0\le\sigma<1/4$，$\theta=1/2-\sigma$，$Z_3=V,\ Z_A=r^{-\sigma}E_A,\ Z_0=E_0$。用
\[
 U_j = r^{-1-2\sigma}(\nabla^j\mathcal R)(Z_{i_1},\ldots,Z_{i_j};E_\alpha,E_\beta,E_\lambda,E_\mu),\qquad
 T_j=U_j|_{i_1,\ldots,i_j\ne 0}.
\]
$\nabla^j$ 是完整的协变导数张量，包含在先所有导数槽。$U_0$ 先假设有界。先取 $\sigma=0$，然后取得正增益再用 $\sigma>0$。始终要求 $2\sigma<\delta$。

计算可与平坦模型 $g_*=-2r\,d\tau dv+2\kappa r\,dv^2+\gamma_* dx\,dx$ 比较，$\gamma_*$ 取任一固定正定矩阵。其在 $E$ 架的联络系数为常数，独立于 $\gamma_*$。实际联络与之相差 $O(r^\delta)$（Koszul 公式，$[E_0,E_A]=-E_A/2$）。特别
\[
 \nabla_{E_\alpha}Z_A=-\theta\,d\tau(E_\alpha)Z_A+O(r^{\delta-\sigma})E,\qquad
 \nabla_{E_\alpha}V=B(E_\alpha)+O(r^\delta)E.
\]
$B=\nabla^* V$ 是模型的常系数反对称自同态，只作用在 $(0,3)$ 方向。用实际度量反对称化得 $B_g=B+O(r^\delta)$。$E$ 架中 $\nabla_{E_\alpha}B_g$ 有界。



取 $\Omega=S_L^1\times B_{\rho}(x_0)$，半径在固定内紧区间，用 $dv\,dx$。由真空 Bianchi 的外微分及散度两式
\[
 |U_j|\le C_j\left(|T_j|+\sum_{a+b=j-2}|U_a||U_b|\right),\qquad
 |Z_i U_j|\le C_j(|U_{j+1}|+|U_j|),\quad i\ne0. \tag{15}
\]
第一式把最右的时间导数槽交换到最内，再用切片类空，把它用切向导数表示，递减时间槽数。每次交换留下曲率乘积。交换的两槽至多一个是加权角槽，曲率作用到另一导数槽时也可能损失一个权。总损失至多 $r^{-2\sigma}$，恰由多出的 $r^{-2\sigma}$ 曲率归一化支付。展开外层导数时槽分配给两个张量，均保留原权。第二式由联络界直接得到。作用到加权角槽至多有两次 $r^{-\sigma}$，模型中切向微分不会将角向转成非角向，也不会将角向系数微分出负幂。


对固定 $m\ge2$ 有
\[
 \|U_j\|_{2m/j}\le C_m(1+\|T_m\|_2)^{j/m},\qquad 1\le j\le m. \tag{16}
\]
给出含侧壁的证明。若不成立，取序列
\[
 M=\max_{1\le j\le m}\|U_j\|_{2m/j}^{1/j}\to\infty,\qquad
 M^{-m}\|T_m\|_2\longrightarrow0 .
\]
由 (15) 先有 $M^{-m}\|U_m\|_2\to0$。设 $M^{-j-1}\|U_{j+1}\|_{2m/(j+1)}\to0$，写 $p=2m/j$。$T_j$ 是切向 $Z_i T_{j-1}$ 加 $O_j(|U_{j-1}|)$，对 $\int|T_j|^p$ 分部。域内项为
\[
 O_j\int |U_{j-1}||T_j|^{p-2}(|U_{j+1}|+|U_j|)=o(M^{2m}).
\]
侧壁项至多 $C_j\int_{\partial\Omega}r^\theta |T_{j-1}||T_j|^{p-1}$。对 $1\le i\le m-1$，以 $q_i=(2m-1)/i$，应用角向散度定理于乘 $r^\theta |T_i|^{q_i}$ 的光滑外法向延拓，
\[
 \int_{\partial\Omega}r^\theta |T_i|^{q_i}
 \le C_m\int |T_i|^{q_i-1}(|U_i|+|U_{i+1}|)=O_m(M^{2m}).
\]


$i=j$ 时是 $o(M^{2m})$。因 $1/q_{j-1}+(p-1)/q_j=1$（$q_0=\infty$），侧壁项同为小量。故 $M^{-j}\|T_j\|_{p}\to0$，由 (15) 也得 $M^{-j}\|U_j\|_p\to0$。向下归纳矛盾。特别，各因子为 $U_j$ 且阶数之和 $<m$ 的乘积，$L^2$ 范数可用 $\epsilon\|T_m\|_2+C_{m,\epsilon}$ 控制。$m=1$ 时只用 (15) 和 $U_0$ 的上界。

### 4.3 取消随阶数增长的主项

把 Bianchi 的两式合写为 $\mathscr B W=P(\nabla W)$，$P$ 是代数交替与缩并。在每个有序切向词 $I$ 中，记 $a(I)$ 为角槽数，定义四协变张量
\[
 \mathcal W_I=(\nabla^m\mathcal R)(Z_I;\cdot)
   +\sum_{k:i_k=3}\mathfrak b_g\,(\nabla^{m-1}\mathcal R)(Z_{I\setminus k};\cdot).
\]
这里 $\mathfrak b_g$ 在**四个**余槽各插入 $B_g$ 后相加。关键是对任意五协变张量 $H$（第一槽为微分槽，余四槽同上）有
\[
 P\big[H(B_g\cdot\,;\cdot)+\mathfrak b_g H\big]=\mathfrak b_g^{\,\rm out}P H. \tag{17}
\]
这是 $P$ 的正交等变性求导。下标 out 指输出所有槽的同型作用。


在 $E$ 架写分量，令 $W_I=r^{-1-2\sigma}\mathcal W_I(E,\ldots,E)$。则
\[
 r^{-1-2\sigma}\mathscr B\mathcal W_I
   =-\theta a(I)P(d\tau\otimes W_I)+\mathcal E_I,\qquad
 \|\mathcal E_I\|_2\le o_m(1)\|T_m\|_2+\epsilon\|T_m\|_2+C_{m,\epsilon}. \tag{18}
\]
散度槽所用逆度量按 $r^{-1}g$，即对散度式两边同乘 $r$。验证如下。

* 外微分槽或散度微分槽一路交换到最内，主项由 Bianchi 消去。交换误差为阶数和 $m-1$ 的曲率乘积。移动的槽是无权 $E_\alpha$，仍有 (15) 的权重结算。
* 微分打在 $Z_A$ 恰给阻尼项加 $O_m(r^{\delta-\sigma}|U_m|)$。打在 $V$ 给 $B_g$ 插在对应导数槽及小误差。把这个槽换至最外，误差仍为上述乘积（被移动的 $B_g E_\alpha$ 无权）。因此主项正是 (17) 左端第一项，$H$ 为留有最外微分槽的 $\nabla^m\mathcal R$，其余导数槽插入 $Z_{I\setminus k}$。修正和式微分给第二项，(17) 右边已由第一步处理。打在 $B_g$ 及修正和式的 $Z$ 上的项只有 $O_m(|U_{m-1}|)$。把阻尼项的未知量换成 $W_I$ 同样。由 (15)(16) 得 (18)。


取内管随 $\tau$ 缩小，$\rho(\tau)=\rho_\infty+C_*\sqrt r$，$C_*$ 足够大。对 $\mathcal W_I$ 的前两槽用 Maxwell 能量，余两槽逐个分量处理。具体取 $r^{-1}g$ 的切片单位法向，分解每个二形式为电场与磁场。散度和外微分的演化部分为对称双曲系统，法向主矩阵为单位阵，空间为一对反号旋度，特征速度至多光速。故就 $\tau$ 演化的 $dv\,dx$ 能量与 $\|W_I\|_2^2$ 一致等价，侧壁外流有利，因为角坐标速度 $\le C\sqrt r$。变换标架、体积、$r$ 权、零阶联络与能量系数的导数均一致有界，常数与 $m$ 无关。$P(d\tau\otimes W_I)$ 恰是时间主矩阵乘 $W_I$，故阻尼符号有利。

把所有词能量相加开方得 $e_m$。由 (16)，$\|T_m\|_2\le C e_m+C_m(1+\|T_m\|_2)^{(m-1)/m}$，其中 $C$ 与 $m$ 无关。对每个固定的 $m$ 先取 (18) 的 $\epsilon$ 足够小，再从足够晚开始，使所有小误差在求和后至多 $e_m+C_m$。故
\[
 e'_m\le C e_m+C_m,\qquad 1+\|T_m\|_2\le C_m r^{-b}. \tag{19}
\]
$b$ 与 $m$ 无关。有限初段用光滑性。整个论证中没有估计 $\partial^m\Gamma$，在最上阶也没有以 $C_m$ 乘能量的增长项。


### 4.4 两次应用

第一次取 $\sigma=0$。由 (15)(16)(19)，在 $(v,x/\sqrt r)$ 单位小胞上，一阶 Sobolev 嵌入给任意固定 $j$ 及 $\epsilon>0$
\[
 \sup |U_j|\le C_{j,\epsilon}r^{-\epsilon}.
\]
确实，取 $m$ 大，$p=2m/(j+1)>3$，对 $U_j$ 的 $W^{1,p}$ 范数的损失至多是 $r^{-(b+1/2)(j+1)/m}$。切片逐个用，略缩小角域。于是 $U_0$ 在 $(\tau,v,x/\sqrt{r_0})$ 四维小胞 $r\sim r_0$ 中的一阶普通导数也至多 $C_\epsilon r_0^{-\epsilon}$（用 $U_1$ 和联络界）。另一方面，$g/r_0$ 在该胞与以胞心横向矩阵冻结的平坦模型在 $C^1$ 中相差 $O(r_0^\delta)$。对曲率写作 $\partial\Gamma+\Gamma*\Gamma$，以半径 $r_0^{\delta/2}$ 平滑。平滑后的分量为 $O(r_0^{\delta/2})$，原分量与之差为 $O(r_0^{\delta/2-\epsilon})$。故
\[
 |r^{-1}\mathcal R(E,E,E,E)|=O(r^{\delta/3}).
\]
第二次固定 $0<\sigma<\min(1/4,\delta/7)$，则新的 $U_0=o(1)$，可再用 (15)–(19)。以下用这第二套估计。由此角向求导权已经严格越过 $\sqrt r$ 这一临界值。


### 4.5 回到坐标分量

$D$ 表示 $\partial_v,r^\theta\partial_A$ 的切向导数组，$u=(G,\partial_\tau G)$。用 $g_{r\mu}$ 为常数的坐标公式
\[
 \mathcal R_{rarb}=-\tfrac12\partial_r^2 g_{ab}
        +\tfrac14\gamma^{AB}\partial_r g_{aA}\partial_r g_{bB}
\]
（按此选符号），有
\[
 \partial_\tau u=F(u)+L W,\qquad W=r^{-1}\mathcal R(E,E,E,E). \tag{20}
\]
$F$ 在所用紧值域上光滑，$L$ 为常矩阵。验证时 $g_{ab}=r^{d_a+d_b}G_{ab}$，$d_v=1/2,d_A=0$，用 $r^{2-d_a-d_b}$ 乘曲率公式。

写 $H_m=1+\sum_{j\le m}\|D^j u\|_2,\ K_m=1+\|T_m\|_2$。目标为大 $\tau$ 时
\[
 \sum_{j\le m}\|D^j W\|_2\le \epsilon H_m+C_{m,\epsilon} K_m . \tag{21}
\]
$D_i U_l$ 为 $U_{l+1}$ 的分量加联络系数乘 $U_l$，后者矩阵记为 $A_i$，随槽数变化。这些系数一致有界。对所有 $l\le m$，
\[
 \|D^{m-1} A_i\|_2\le C_m r^{-2\sigma} H_m .
\]
这是因为未加权的联络是 $G,\partial_\tau G,\partial_v G,\sqrt r\,\partial_xG$ 的光滑函数，所有自变量有界，最高导数恰在 $H_m$ 中，转槽至多两次 $r^{-\sigma}$。


上述光滑复合的估计及下述插值用普通 Gagliardo–Nirenberg 于 $(v,x/r^\theta)$ 变量。常数一致，可在切片上按单位胞有限重叠覆盖，边胞为一致光滑域，逐胞用含低阶项的版本，最后 Hölder 求和。亦可用 (16) 的分部证明。于是对 $1\le k\le m-1$
\[
 \|D^k A_i\|_{2(m-1)/k}\le C_m(r^{-2\sigma}H_m)^{k/(m-1)}.
\]
展开 $D^m W$，纯顶项由 $r^{2\sigma} K_m$ 控制。其余每一项为
\[
 r^{2\sigma} U_l \prod_{\nu=1}^q D^{k_\nu}A_{i_\nu},\qquad
 q\ge1,\quad l+\sum k_\nu+q=m
\]
的分量组合。$m\ge2$ 时 $L^2$ 界由 (16) 及上式得 $C_m r^{2\sigma(1-b_1)}K_m^{l/m}H_m^{b_1}$，$b_1=\sum k_\nu/(m-1)$，$b_1+l/m\le1$。$b_1<1$ 时用 Young；$b_1=1$ 时 $l=0$，保留 $U_0=o(1)$ 即可。低阶及 $m=1$ 更直接。故 (21) 成立。

对 (20) 取 $D^m$，除线性主项 $F'(u)D^m u$ 外，其余复合项至多 $o_m(1)H_m$。确实，在上述每个单位胞上，$u$ 减去 $(G_{\rm center},0)$ 后一致小，因 $D G=O(r^{\delta-\sigma})$。在每项至少两个正阶因子的乘积中插值，保留至少一次这种小量。若用含低阶的插值版本，可另加 $C_m$。


因 $[\partial_\tau,D_A]=-\theta D_A$ 仍为阻尼，侧壁缩小，故 (19)(21) 给
\[
 H'_m\le C H_m + C_m r^{-b},\qquad H_m\le C_m r^{-b'}
\]
其中 $C,b'$ 独立于 $m$。普通切片 Sobolev 嵌入再损失固定幂次。特别得到 J2.md §2.1 形式的 $(TR_\theta)$，$\theta<1/2$，无需假设 $\partial_r\gamma\in L^2$。下面直接从 (14) 及这一增长率完成本版本的正则化。



### 4.6 逐级去掉增长

给出细节，尤其是切向高阶导数积分时的齐次项。写 $R=r\partial_r,\ \mathcal A=\sqrt r\,\partial_x$，$\beta_A=\gamma_{AB}\beta^B,\ \phi=\psi-|\beta|^2/2$。置
\[
 Y=R\gamma,\ z=\partial_v\gamma,\quad U^A=\beta^A/\sqrt r,\quad B_A=\sqrt r\,\gamma_{AB}\partial_r\beta^B,\quad
 p=\phi/r+\kappa,\quad q=\phi_r+\tfrac12\beta^A\partial_r\beta_A+\kappa.
\]
本节的 $B$ 与 4.2 的自同态无关。分配数 $d$ 如下，$\gamma,\gamma^{-1}$ 取 0，$U,B$ 取 $1/2$，$Y,z,p,q,RY$ 取 1。对 $a>0$ 记 $\mathcal P(a)$ 为这些量 $F$ 的全部估计
\[
 |\partial_v^i(r^\theta\partial_x)^j F|\le C_{ij\epsilon}\,r^{\min(a,d(F)+j\theta)-\epsilon}\quad(\epsilon>0). \tag{22}
\]
由 (14)、4.5 的共用幂次上界与插值，先得足够小 $a=a_0$ 的估计（$RY$ 由下述第一式解出）。具体而言，$d>0$ 的量本身有 $O(r^\delta)$，对 $\gamma$ 用 $r^\theta\partial_x\gamma=O(r^{\delta-\sigma})$，对这些量在切向单位胞与任意高阶界插值即可。


真空的 $AB,rA,rv$ 式及定义分别给出
\[
 \begin{array}{ll}
 (\partial_v+(\psi/r)R)Y=F_1,& Rz=\partial_vY,\quad R\gamma=Y,\\
 (R-\tfrac12)B=F_2,&(R+\tfrac12)U=\gamma^{-1}B,\\
 Rq=F_3,&(R+1)p=q-\tfrac12 U^A(B_A+Y_{AB}U^B).
 \end{array} \tag{23}
\]
只列所需结构。各积可有 $\gamma^{\pm1}$ 的收缩及常系数，$D_\gamma$ 表示 $\sqrt r$ 乘角面协变导数，$t=\operatorname{tr}_\gamma Y$，$C_A=B_A+Y_{AB}U^B$。
* $F_1$ 由 $r\operatorname{Ric}(\gamma),D_\gamma C,U D_\gamma Y,C C,(p,q,U U)Y,Yz,(\kappa,p,U U)YY,(D_\gamma U)Y,UCY$ 的项组成。括号中为可选取的因子。
* $F_2$ 为 $D_\gamma Y$ 的收缩和 $tB$ 项。
* $F_3$ 由 $D_\gamma C,\partial_v t,(\kappa,q)t,BC,C C,Y(z,D_\gamma U,UC)$ 的项组成。


直接验证可用
\[
 \begin{split}
 \Gamma^r_{AB}&=-\tfrac12(z_{AB}+\nabla^\gamma_A\beta_B+\nabla^\gamma_B\beta_A)-\psi\,\gamma'_{AB},
\quad \Gamma^v_{AB}=-\gamma'_{AB}/2,\quad
 \Gamma^C_{AB}=(\Gamma^\gamma)^C_{AB}-\beta^C\gamma'_{AB}/2,\\
 \Gamma^r_{rA}&=-B_A/(2\sqrt r),\quad
 \Gamma^r_{rv}=\kappa-q,\quad
 \Gamma^A_{rv}=-C^A/(2\sqrt r),\quad
 \Gamma^A_{rB}=Y^A{}_B/(2r),\quad
 \Gamma^v_{r\mu}=0 .
 \end{split}
\]
$AB$ 式的主项乘 $r$ 后为 $-(\partial_v+(\psi/r)R)Y+(\psi/r-\psi')Y$，余项按上列收缩。角协变写法可在每点用该点的角面正规坐标核对。尤其无单独的 $\partial_A\psi$ 或 $\partial_v\beta$，也无未抵消的常数乘 $Y$。

固定 $0<\eta<\min(a_0,\theta,\sigma,1/4)$。设 $\mathcal P(a)$，则 (23) 第一式右侧已有 (22) 的 $a+\eta,d=1$ 界。理由是 $\mathcal A=r^\sigma(r^\theta\partial_x)$ 带 $\sigma$ 收益，其他项至少有两个正 $d$ 因子。若乘积各项均未达 $a$ 上限，指数直接相加至少 $1+j\theta$。若一个达到上限，就有另一项或额外角导数补 $\eta$。切向微分打在系数 $\psi/r$ 产生的 $RY$ 项同样，因 $\psi/r+\kappa=p+|U|^2/2$。


对 $T=\partial_v^i\partial_x^jY$ 用不含权的微分。其输运源是 $O_\epsilon(r^{h-\epsilon})$，$h=\min(a+\eta-j\theta,1)$。若 $h\le0$，从固定内层沿曲线积分即得所需。若 $h>0$，沿曲线有一致连续极限。具体说，以 $\tau$ 作参数时 $dv/d\tau=-r/\psi=\kappa^{-1}+O(r^{a_0/2})$，误差的 $v$ 导数也有可积上界。因此流扣去 $\tau/\kappa$ 后连同逆流一致收敛为连续的纤维同胚，双 Lipschitz 常数在 $v$ 上一致有界。在 $\tau/\kappa$ 模 $L$ 收敛的任意子列上，原坐标 $T$ 遂有一致极限。它必为零，因为 $Y$ 自身一致趋零，在固定坐标中 $T$ 分布趋零。故可从终端积分，得 $T=O_\epsilon(r^{h-\epsilon})$。这避免了对未知的横向流导数作估计。$RY$ 的界再由第一式代数解出。

$Rz,R\gamma$ 两式立即改进 $z,\gamma$，前者用 $z\to0$，后者容许齐次常数项。$F_2$ 的新界由角导数收益和 $tB$ 得到。对 $B$ 从固定层积分，保留 $r^{1/2}$ 齐次项。对 $U$，若目标指数 $\min(a+\eta-j\theta,1/2)$ 大于 $-1/2$，用 $\sqrt r\,U\to0$ 在分布中消掉齐次项，否则从固定层积分。$F_3$ 中孤立的 $t,\partial_v t$ 已经改进，其余同前，$q,p$ 的积分分别用 $q\to0,\ rp\to0$。各端点对数均可由任意小 $\epsilon$ 吸收。得 $\mathcal P(a+\eta)$。


任意次迭代后对固定切向导数，$Y,z,p,q=O(r^{1-\epsilon})$，$B,U=O(r^{1/2-\epsilon})$。再用 (23)，$R\gamma=Y$ 使 $\gamma$ 及其切向导数有连续迹。$F_2=O(r^{3/2-2\epsilon})$，故 $B/\sqrt r$ 有连续迹，$U/\sqrt r$ 同样。第一式此时 $F_1=O(r)$，从终端积分得 $Y=O(r)$，$z=O(r)$，再由后两式得 $p,q=O(r)$，均含任意固定切向导数。

### 4.7 光滑与 Killing

为说明闭合，与 J2.md §2.5–2.7 相同的最后几步也写在这里。若 $\partial_r^{\le j}\gamma$ 及切导有界，$j\ge1$，则 $rA,rv$ 两式依次给 $\partial_r^{\le j+1}\beta,\partial_r^{\le j+1}\phi$ 有界。这里对 $rv$ 用的是 $\partial_v\operatorname{tr}(\gamma^{-1}\gamma')$ 及一阶角导，见 (23)。写 $y=\partial_r\gamma$，把第一式除以 $r$，
\[
 (\partial_v+\psi\partial_r)y+\psi' y=\widetilde F.
\]
$\widetilde F$ 的结构见 $F_1$，已把 $(\psi/r-\psi')Y$ 移去。对上式作 $j-1$ 次 $r$ 导数先得 $Y_*=\partial_r^{j+1}\gamma=O(1/r)$，含所有切导。再作到 $j$ 次得
\[
 (\partial_v+\psi\partial_r)Y_*+(j+1)\psi'Y_*=O(1).
\]


确实，最高项 $Y_*,\partial_xY_*$ 在右侧只乘 $O(r)$（来自 $z,\psi,\beta,\nabla^\gamma\beta$）。再作切导时用已得方程的 $\partial_rY_*=O(r^{-2})$ 与 $\psi+\kappa r=O(r^2)$，对切导次数归纳。沿曲线积分因子与 $r^{j+1}$ 可比，端项消失，得 $Y_*=O(1)$，完成归纳。任意下一阶的有界性即给前一阶的连续迹。

在 $r=0$ 直接用 $R_{vA}=0$，得 $\partial_v\partial_r\beta_A=0$，因 $\partial_A\kappa=0$ 与 $z=0$。由 $rA,rv$ 的三角结构及上一输运式，归纳所有 $r$ 喷射与 $v$ 无关。具体而言，已知 $\gamma$ 至 $j$ 阶及 $\beta,\phi$ 至 $j+1$ 阶的喷射平稳，$Y_*|_0$ 满足 $(\partial_v-(j+1)\kappa)Y_*|_0=S_j(x)$，仅有平稳周期解。再用 $rA,rv$ 即得下一阶 $\beta,\phi$ 平稳。初步 $j=0$ 同式。

令 $K_0=\partial_v$。变形张量 $\mathcal L_{K_0}g$ 及 $\Box_g K_0$ 消失到任意阶，后者由前者取散度减半迹的微分及真空性得到。自 $r=\varepsilon$ 向较大 $r$ 解向量波方程 $\Box_g K_\varepsilon=0$，初值和一阶导数取自 $K_0$。在固定小内管可取共同的依赖域，因为径向角速度至多 $C/\sqrt r$，$v$ 是周期的。


所需波能量只损失固定幂次（每一固定阶各自允许不同）。在坐标分量用 $r\Box_g$，主系数按 $\partial_\tau,\partial_v,\sqrt r\,\partial_x$ 写，光滑性及 $\psi=-\kappa r+O(r^2),\beta=O(r)$ 保证一致双曲及所有系数连同任意普通切导有界，低阶项同样。用未知量及这三组一阶导数作标准波能量，普通切向微分后的系统能量至多按 $\exp(C_s|\Delta\tau|)$ 增长。交换系数时的一阶系统含至多相同总切向阶，时间导数由系统解出。角域随 $r$ 增加向内缩 $C_*\sqrt r$。因此任意高阶消失的源从 $\varepsilon$ 至 $r$ 的贡献仍为 $O_{s,N}(r^N)$。

应用于 $K_\varepsilon-K_0$，两列之差从较大的起始半径比较，给光滑极限 $K$，$K-K_0$ 平坦到边。$\mathcal L_K g$ 在真空中满足齐次 Lichnerowicz 波方程（对 Ricci 作微分同胚变分，波规范项为 $\Box K$），同一估计从任意小半径推出恒零。故 $K$ 为非零局部 Killing 场。$\square$

**范围。** L4 得到的结论可接排除局部 Killing 场的泛型论证，但从通常初值面上排除局部 KID 到任意后期区域仍须用切片传播及约束扰动，见 Claude 的 G.md 引理 6.1。此处不再把该步作为本人的新贡献。未证明任意囚禁片均有这样的管和 (14)。


## 5. 无预定衰减率的有限阶判据

### 5.1 结论与出发点

**定理 L5。** 在 3.1 的单侧周期真空管中，只假设 $\gamma$ 连续正定至边，$\partial_r\gamma\in L^2$，$0<c\le-\psi/r\le C$，以及如下有限阶界。按 (14) 记号，在每个尺度 $r\sim r_0$ 的 $(\tau,v,(x-x_0)/\sqrt{r_0})$ 胞上，$G,G^{-1}$ 及 $G$ 至五阶的一致上界为 $C$（放大 $C$）。取足够大的有限 $M=M(c,C)$，同一描述的 $M$ 阶以下导数有某一致界 $C_M$，可任意大。则 L4 的结论仍成立。

这里不预定表面引力的极限，允许其随 $v,x$ 变化。不要求光滑横向第二族零面。与 L4 的假设各有长短。与 Claude J2.md 定理 B 比，使用其关于中性部分会在固定角域持续的想法，改为对一个局部上确界证明严格超线性不等式。这个证明仍需所有小深度上的有限阶界，并未声称一处好层即够。

用 (23) 记号，本节令 $\kappa=0$ 于 $p,q$ 的定义，即 $p=\phi/r,q=\phi_r+\frac12\beta^A\partial_r\beta_A$。这只是去掉符号中的常数平移。$-\psi/r$ 仍有正下界。各导数的 $O$ 常数在内管一致。$\mathcal A=\sqrt r\,\partial_x$。记 $w=(\psi/r) = p+|U|^2/2$。


### 5.2 先得无速率的平坦性

令 $\Delta(\tau,x)$ 为取遍 $v$ 后下列量的模之和的上确界，
\[
 Y,\ z,\ U,\ B,\ \mathcal A\gamma,\ \mathcal A q,\ \mathcal A p,\ p-q . \tag{24}
\]
有 $\Delta\to0$。先由连续性及胞内插值得 $Y,\mathcal A\gamma=o(1)$，在此等定性收敛中可再取少数阶导数。由 (23) 的 $B$ 式，$\partial_\tau B+B/2=o(1)$，所以 $B\to0$，再由 $U$ 有界，反向积分 $U$ 式得 $U\to0$。$Rq=o(1)$ 由 $F_3$ 得到，故 $\partial_\tau\mathcal A q+\mathcal A q/2=o(1)$。$(R+1)(p-q)=-Rq-\frac12 U^A C_A$ 与有界性给 $p-q=o(1)$。$\mathcal A p$ 由插值亦小。

在任一趋边胞上取子列，极限为
\[
 g_\infty=2dv(d\rho-k(v)\rho\,dv)+\gamma_0(v)\,dX\,dX,\qquad -C\le k\le-c,
\]
$\rho=r/r_0,\ X=(x-x_0)/\sqrt{r_0}$，度量已除 $r_0$。由于 $C^2$ 收敛它真空。$v$ 周期，$\rho=0$ 的 Raychaudhuri 式为
\[
 \partial_v\Theta=k\Theta-\tfrac14|\partial_v\gamma_0|^2,\qquad
 \Theta=\partial_v\log\sqrt{\det\gamma_0}.
\]
故 $\Theta\le0$，周期积分得 $\Theta=0,\ \partial_v\gamma_0=0$。这也证明 $z=o(1)$。这里的极限直接光滑延续到 $\rho=0$。


### 5.3 局部上确界与高角导数

取较大闭底盘、$\tau\ge\tau_0$。以长度元 $|ds|+e^{s/4}|dy|$ 的内距离 $d$ 定义
\[
 H(P)=\max\left(e^{-a(\tau-\tau_0)},\ 
       \max_Q e^{-a d(P,Q)}\Delta(Q)\right),\qquad P=(\tau,x).
\]
$a>0$ 稍后取小。$H$ 在晚时一致趋零，且 $H(Q)\le e^{a d(P,Q)} H(P)$。因此在单位胞上 $H$ 可比，在同一时刻物理半径 $\le e^{-\tau/4}$ 的盘上也可比。下文在稍小盘及足够晚时使用，中间若干次缩盘不再逐次注明。

记 $J$ 为稍后固定的一个大整数。取 $\epsilon<10^{-4}/J^2$。选 $M$ 足够大使胞内插值给 (24) 的每个量及其至 $J+8$ 阶随动导数为 $O(H^{1-\epsilon})$。这里和下文的随动导数即 $\partial_\tau,\partial_v,\mathcal A$。同界也适用于 $Rp,Rq$ 及 $W=r^{-1}\mathcal R(E,E,E,E)$ 到 $J+4$ 阶。确实，$Rp,Rq$ 用 (23)，曲率取坐标公式，只要把 (24) 及其导数、$Rp$ 及其导数置零，便是上式平坦模型（任意 $k(v)$ 和常矩阵）之曲率。因此不需要 $p$ 的纯 $v$ 变化小。$G$ 的任何有至少一个角导数的随动微分也满足该界。


有关键增益
\[
 |\mathcal A^J(W,G,\partial_\tau G)|\le C_J H^{2-2\epsilon}. \tag{25}
\]
证明直接用坐标分量的 Bianchi 对称双曲系统及 (20)，不同于 4.3。前者写成
\[
 \partial_\tau W+P^3(G)\partial_v W+P^A(G)\mathcal A_AW
        = Q(G,\partial_\tau G,\partial_vG,\mathcal AG)W .
\]
取 $J$ 次普通角导数并乘 $r^{J/2}$。线性部分仍为同一系统，另加 $-J/2$ 倍未知量。每个交换误差至少有一个角导数落在系数上，另一因子为 $W$ 或其导数，所以误差及其两阶切向随动导数均为 $O_J(H^{2-2\epsilon})$。(20) 同样，保留 $F'(u)\mathcal A^J u$ 为线性部分，余下的非线性项至少含两个有角导数的因子。注意误差估计只用已经假设的有限 $M$，未对 $O_J$ 常数作一致性要求。

从 $\tau$ 向前回溯至 $s_0=(\tau+\tau_0)/2$，切片取以 $x$ 为心、半径 $C_* e^{-s/2}$ 的盘乘 $v$ 圆，$C_*$ 足以给侧壁外流。取含两阶切向随动导数的对称双曲能量平方根，体积用 $e^s\,dy\,dv$，得到
\[
 e'_J(s)\le (C_0-J/2)e_J(s)+C_J e^{2a(\tau-s)}H(P)^{2-2\epsilon}.
\]


这里 $C_0$ 只取决于 $c,C$，因保留线性项的系数与 $J$ 无关，附加阻尼与两阶切向导数对易。盘上按距离有 $H(s,y)\le C e^{a(\tau-s)} H(P)$。选 $J$ 使 $J/2-C_0>4$。$e_J(s_0)$ 有固定上界。取 $a<1/8$ 积分并作单位胞 Sobolev 嵌入即得 (25)，其左侧还可取一阶 $v$ 导数的版本，只需在上述能量中一开始取三阶切向导数，相应放大 $C_0$ 和 $J$。确定次序是 $C_0,J,\epsilon,M,a$。

特别，对 $F=Y,z,U,B$ 有 $|\mathcal A^J F|\le C H^{2-2\epsilon}$。在同层角盘上作插值，单位为 $\sqrt r$，取半径 $H^{-1/J}$，仍落在 $e^{-\tau/4}$ 范围内。于是 $|\mathcal A F|\le C H^{1+1/J-2\epsilon}$。其余三个角导数在此指 $\mathcal A\gamma,\mathcal A q,\mathcal A p$，可由径向方程给出，见下。先用
\[
 (\partial_\tau+\tfrac12)\mathcal A\gamma=-\mathcal A Y
\]
沿固定 $x$ 从 $s_0$ 积分得同界（$a$ 取足够小）。再次胞内插值，对 $\mathcal A(Y,z,U,B,\gamma)$ 及两阶随动导数可一律用 $C H^{1+4b}$，取 $b=1/(10J)$，若必要先选更大 $M$。


由 $\mathrm{Ric}_{rr}=0$，$(\partial_\tau+1)t=|Y|^2/2$，所以 $t,\partial_v t,\mathcal A t,\mathcal A\partial_v t=O(H^{2-2\epsilon})$。现在 (23) 给
\[
 |F_1|+|F_2|+|F_3|+|\mathcal A F_3|\le C H^{1+4b}. \tag{26}
\]
这里 $F_1$ 的 $(p,q)Y$ 具体为 $(w-\psi')Y$，而 $w-\psi'=O(H^{1-\epsilon})$。$F_3$ 的孤立 $t$ 项用刚才的迹方程。因 $(\partial_\tau+1/2)\mathcal A q=-\mathcal A F_3$，得 $\mathcal A q=O(H^{1+4b})$。$(R+1)(p-q)$ 与其一个角导数由 (26) 控制，向未来用有界性消去齐次解（角导数方程的齐次增长率为 $1/2$），得 $p-q,\mathcal A p=O(H^{1+4b})$。由 $B$ 式向过去回溯至 $s_0$、$U$ 式向未来无穷积分，亦得 $B,U=O(H^{1+4b})$。这些积分用 $e^{a|s-\tau|}$ 权并预取 $(1+4b)a<1/8$ 即够。

### 5.4 排除留存的中性模式

只余 $Y,z$。取 $P=(\tau,x),\ h=H(P)$，取 $T=8\log(1/h)$。在 $\tau\le s\le\tau+T$，$H(s,y)\le C h^{1-8a}$，只要 $|y-x|\le\sqrt r$（先走横向再沿时间）。固定 $a$ 足够小使 $(1-8a)(1+4b)>1+3b$。


若 $|Y(P,v_0)|\ge h^{1+2b}$，则在该角盘和一段长度 $\ge c_1h^{1+2b}$ 的 $v$ 区间保持一半下界，因 $\mathcal A Y=O(h^{1+4b})$ 且 $\partial_vY$ 有界。沿 $dv/ds=-1/w$ 的线，用 (26)，直到 $\tau+T$ 的变化至多 $C T h^{1+3b}=o(h^{1+2b})$，对每个 $y$ 均成立。在晚端单位时间内，像区间的长度仍至少为常数乘 $h^{1+2b}$，可直接用 $\partial_vY$ 有界在每条线上重新取区间。因此
\[
 \int_{\tau+T-1}^{\tau+T}\int e^s |Y|^2\,dv\,dy\,ds
       \ \ge c_2 e^T h^{3(1+2b)}\longrightarrow\infty .
\]
这与 $\partial_r\gamma\in L^2$ 矛盾。得 $Y=O(H^{1+2b})$，再插值 $\partial_vY=O(H^{1+3b/2})$。如必要将 $a$ 一次选得更小。

若 $|z(P,v_0)|\ge h^{1+b}$，用 $Rz=\partial_vY$ 得在 $s=\tau+T$、同一角盘上仍有 $|z(s,v_0,y)|\ge h^{1+b}/2$。因 $\partial_v z$ 有界，每条 $y$ 上的一个分量在长度 $\gtrsim h^{1+b}$ 的区间内是同号且大小 $\gtrsim h^{1+b}$。故
\[
 \int |\gamma(s,v,y)-\gamma_0(y)|^2\,dv\,dy\ge c_3 e^{-\tau} h^{5(1+b)} .
\]


而由 $\partial_r\gamma\in L^2$，左侧 $\le C e^{-s}= C e^{-\tau}h^8$，矛盾。综上
\[
 \Delta(P)\le C H(P)^{1+b}. \tag{27}
\]
这给内盘上 $H(P)=O(e^{-a\tau/2})$。确实，若上确界于 $Q$ 达到，则三角不等式使 $H(Q)=\Delta(Q)$。由 (27) 及一致趋零，$Q$ 只能处于固定早期或更外侧的角环。后一情形下若连接曲线不先走到时刻 $\le\tau/2$，其横向代价至少 $c e^{\tau/8}$，故两种情形都有要求的距离下界。若第一项达到最大就已满足。

至此，(24) 及少数阶随动导数皆以某幂次衰减。由 (26)，$q,p,w$ 收敛至同一个 $k(v,x)\le-c$，有同样结论的纯 $v$ 低阶导数。$k$ 对 $x$ 一致 Hölder，因为各层的角导数至多 $C/\sqrt r$，而逼近误差有幂次。$G$ 的角块也一致以幂次趋于 $\gamma_0(x)$，$W$ 有幂次衰减。还不能直接用 L4，因 $k$ 可变。

### 5.5 可变表面引力下的高阶估计

说明怎样修改 4.2–4.5。现有某 $\delta_1>0$ 使 $G$ 于每个单位胞在 $C^2$ 内与平坦模型
\[
 g_*=2dv(dr-k_*(v)r\,dv)+\gamma_*\,dx\,dx
\]
的随动分量相差 $O(r^{\delta_1})$。可用胞心 $(r_0,x_0)$ 的 $w(r_0,v,x_0)$ 作 $k_*$。所有比较均在尺度化的胞上。


在每一 $(\tau,x)$ 解正周期方程
\[
 h_v+w h=-1,\qquad
 h(v)=\int_v^\infty\exp\left(\int_v^s w(u)\,du\right)ds.
\]
有一致正上下界。把 $Z_3$ 换成 $h V+h_v E_0$。在模型上以 $k_*$ 代 $w$ 解出的 $Z_3^*$ 是精确 Killing 场，$g_*(Z_3^*,Z_3^*)/r=2h_*$，直接由方程求导。从积分式，$Z_3$ 与模型相差 $O(r^{\delta_1})$，含所需前两阶随动导数（缩小 $\delta_1$）。于是 $\nabla Z_3$ 的对称部分为 $O(r^{\delta_1})$，反对称部分与其一阶导数有界。用该反对称部分作 (17) 中的 $B_g$。$Z_A$ 的公式保持。选 $0<2\sigma<\delta_1$，再缩小以保证 $r^{-2\sigma}W=o(1)$。

$Z_3$ 现在不必切于积分切片。为明确 (15)(16) 的使用，令 $T'_m$ 用 $V,Z_A$，$T_m$ 用 $Z_3,Z_A$，$U_m$ 用 $V,Z_A,E_0$ 全部槽。两个三平面均一致类空，故 (15) 第一式对 $T_m,T'_m$ 各自成立，改换 $V,E_0$ 的基及其逆有界，不产生角权损失。对 $T'_j$ 证明 (16) 时仍沿切片分部，底端只用 $M^{-m}\|U_m\|_2\to0$，它由 $M^{-m}\|T_m\|_2\to0$ 及 (15) 已得。故 (16) 不变。对实际张量 $\mathcal W_I$ 的能量积分仍在原切片上，无需改变切片。


4.3 的运算只对这些向量场求一次导，对 $B_g$ 求一次导，无需转换高阶坐标导数。得 (19)。4.5 转换坐标时使用 $U_m$ 原基，(15)(16) 已足够。$E_0,V$ 方面模型联络只需一致有界，角向联络仍与原来相同。复合函数中两正阶因子的估计需要一项小量。这里 $u$ 可能随 $v$ 振荡，但其 $D$ 一阶导数有界（含 $\partial_\tau\mathcal A G=O(r^{\delta_1})$）。在 $D$ 单位下用直径 $\lambda$ 的小胞减常值，插值主项常数尺度不变，低阶项允许 $C_{m,\lambda}$。故先取 $\lambda$ 小再估计，仍得
\[
 |D^m(G,\partial_\tau G)|\le C_m r^{-b_*}
\]
其中 $b_*$ 独立于 $m$。这里关于 $\partial_\tau\mathcal A G$ 的界指取 $\delta_1$ 足够小的同一胞内结论。

### 5.6 可变表面引力的正则化

对 $p,q$ 改取 $d=0$，对 $p-q$ 取 $d=1$，其余同 4.6。$p,q$ 的纯 $v$ 导数起初由插值是 $O_\epsilon(r^{-\epsilon})$。实际上对每阶均有界。由
$\partial_\tau q=-F_3,\ \partial_\tau p=p-q+U^AC_A/2$
及 (27) 后的幂次衰减，用高阶共用幂次估计插值，全部纯 $v$ 导数在右边仍有正幂次，故积分即得。$w$ 同样。于是 $\mathcal P(a_0)$ 成立。


$\mathcal P(a)\Rightarrow\mathcal P(a+\eta)$ 的改动只有以下几项。

1. $F_1$ 中单个 $Y$ 的系数为 $w-\psi'$，由 $p-q$ 与 $U,B,Y$ 的积组成，仍取 $d=1$。用
\[
 \mathcal L=\ell\partial_v,\qquad \ell=-1/w,\qquad
 (\partial_\tau+\mathcal L)Y=\ell F_1 .
\]
先取 $\partial_x^j$ 再取 $\mathcal L^i$。角交换项含至少一个角导数打在 $\ell$，按 (22) 至少增 $\min(a,\theta)$ 或按正常角权相加。$[\partial_\tau,\mathcal L]=(\partial_\tau\ell/\ell)\mathcal L$ 的系数有正幂增益，由 $p-q,U,B$ 的方程，它及纯 $v$ 导数满足 $d=1$。所以 $T=\mathcal L^i\partial_x^jY$ 的源仍为 $O_\epsilon(r^{h_1-\epsilon})$，$h_1=\min(a+\eta-j\theta,1)$。
2. $h_1>0$ 时须排除一个角向变速的齐次解。先取 $i=0$。从任意足够晚的固定 $S$ 起，$T$ 在时刻 $\tau$ 与其 $S$ 层函数沿流搬运的差 $\le C e^{-h_1 S/2}$。此流沿 $v$ 的畸变一致有界，因为沿流
\[
 \partial_v\ell=(\partial_\tau+\ell\partial_v)\log\ell-\partial_\tau\log\ell
\]
而最后一项一致可积。对 $x$ 的依赖具有如下控制。$\ell$ 对 $x$ 一致 Hölder，由幂次逼近及胞内导数界得此结论（在逼近误差大于两点距离的适当幂次时，直接用当层的导数界）。


   将参数 $x'$ 的流代入参数 $x$ 的逆流求导，得两逆流偏差至多 $C(\tau-S)|x-x'|^\alpha$，$\alpha>0$。故对任意固定 $b_2>0$，$T(\tau,v,\cdot)$ 在半径 $e^{-b_2\tau}$ 上的振幅趋零。确实先固定 $S$ 令 $\tau\to\infty$，再令 $S\to\infty$。但这个尺度的角向平滑为 $O(e^{jb_2\tau}\|Y\|_\infty)$，取足够小 $b_2$ 即趋零。所以 $T$ 一致趋零，可从终端积分。对 $i>0$，同样在 $v$ 上有一致微小尺度的等度连续性（沿流搬运固定 $S$ 层再放大 $S$）。又 $\partial_x^jY$ 已一致趋零，$\ell$ 的所有纯 $v$ 导数有界。对 $v$ 分布测试给 $T$ 一致趋零。由此得所需幂次，普通 $\partial_v^i$ 与 $\mathcal L^i$ 可互换。
3. 其余三角步骤照旧。$q$ 从固定层积分，容许齐次常数，$(R+1)(p-q)$ 的源用 $F_3$ 与 $UC$ 改进。两者合成 $p$。所以可以迭代到任意 $a$。此时所有普通切导的 $F_3$ 都为 $O(r^{1-\epsilon})$，故 $q$ 的切导收敛，$p,k$ 也有了光滑迹或为光滑函数。再回送 (23)，各阶切导下 $U,B=O(\sqrt r),Y,z,p-q=O(r)$。对 $Y$ 的高阶切导在这最后一步可直接沿 $\partial_\tau+\mathcal L$ 的流积分，流的固定阶参数导数至多按航时多项式增长，由一阶 $v$ 畸变界和变分方程归纳。


在 4.7 的 $Y_*$ 步骤，先验 $Y_*=O(1/r)$（含切导）照旧。把输运式乘 $\ell$，左侧为
$(\partial_\tau+\mathcal L)Y_*+ (j+1)\ell\psi'Y_*$，
$\ell\psi'=-1+O(r)$ 含切导。右侧仍连同所有切导有界，因含 $Y_*$ 的项有 $r$ 因子。用终端积分公式，流的固定阶参数导数至多多项式增长，积分因子带 $e^{-(j+1)(s-\tau)}$，导数也只多出多项式，故所有切导有界。得光滑延伸。

最后换标。边上 $R_{vA}=0$ 给 $\partial_A k$ 是 $\partial_v(\partial_r\beta_A)$ 的常数倍，故 $\int_0^L k(v,x)\,dv$ 与 $x$ 无关。解 $h_v+k h=-1$，取未来生成元 $h\partial_v$，其非仿射率为 $-1$，周期 $\int_0^L h^{-1}dv=-\int_0^L k\,dv$ 固定。以新参数及原角标签为边界坐标，重建光滑 Gauss 零坐标。它们在小管中存在，因只需从周期边界射出横截边界、正交新截面的零向量，定内积为 1，按仿射参数走短程。此后 4.7 的平稳喷射与 Killing 场证明原样适用。$\square$


## 6. 一处角胞能否启动上述证明

### 6.1 结论

**定理 L6。** 设仍为周期 Gauss 真空管，$\gamma$ 连续正定到边界，$\beta,\psi$ 连续、零边值，$g\in W^{1,2}$，且 $c\le-\psi/r\le C,\ |U|\le C$。在一内管作如下平均假设。每个小深度 $r_*$、每个半径 $\sqrt{r_*}$ 的角盘上，对
\[
 z,\quad \sqrt r\,\partial_x\gamma,\quad
 \partial_x\beta,\quad q \tag{28}
\]
在 $r_*/2\le r\le r_*$、$v$ 全周期、该角盘取的均方根有统一上界。$\beta$ 取上标分量。随动一阶有界是充分条件。

设还存在 $r_j\downarrow0,\ x_j$ 留在该管的内紧盘，$K_j\to\infty$，使每个柱
\[
 r_j/2<r<2r_j,\qquad |x-x_j|<K_j\sqrt{r_j},\qquad v\in S_L^1 \tag{29}
\]
上的 $G$ 在随动变量中有统一的有限高阶界。如下文所示，所需阶数仅依赖 $c,C$、椭圆性、周期和这些柱的低阶界。则内侧一非空开集有非零 Killing 场。更明确地，在某个较小周期子管上可用 L5 的光滑结论。

(29) 只要求稀疏深度，柱所占的物理角盘可趋于一点。$K_j$ 的发散允许任意慢。该定理使用的平均假设及 $|U|$ 上界也是额外假设，不由原题直接获得。本节集中处理两个难点，分别是初始柱中未必小的 $\beta/\sqrt r$ 和 $\phi/r$ 模式，以及从该柱向未来推进时的高角导数损失。


### 6.2 从尚未控制的更小深度取端点估计

在深度 $r$ 取角盘 $D$，半径 $l=L_1\sqrt r$，$L_1\ge1$，分别用 $s$ 表更小深度，用 $\langle\cdot\rangle$ 表以 $l^{-2}\,dx\,dv$ 积分，用双括号再以 $ds/r$ 在 $(0,r)$ 积分。允许固定因子扩大盘，用非负角截断 $\chi$，$|\chi|+l|\partial_x\chi|\le C$。记
\[
 E(r)=\left(\int_{0}^r\int_{\text{大管}}|\partial_s\gamma|^2\,dx\,dv\,ds\right)^{1/2}\to0.
\]
(28) 按小盘覆盖、分层求和给这些量的双括号 $L^2$ 一致有界。此外
\[
 \langle\!\langle (r/s)|Y|^2\rangle\!\rangle\le E(r)^2/L_1^2 .
\]
令 $A=\sqrt{\det\gamma},\ y=\partial_s\gamma,\ b_A=\gamma_{AB}\partial_s\beta^B$。$\mathrm{Ric}_{rA}$ 的精确式为
\[
 \partial_s(A b_A)=A(\operatorname{div}_\gamma y-d\operatorname{tr}_\gamma y)_A .
\]
用 $\chi\beta^A$ 测试并分部，得
\[
 \left\langle\int_0^r\chi|\partial_s\beta|^2\,ds\right\rangle
 \le C\langle\chi|U(r)B(r)|\rangle+ C E(r)/L_1 . \tag{30}
\]
角分部的误差至多为 $|y|$ 乘 $|\partial_x\beta|+|\sqrt s\,\partial_x\gamma|+C\sqrt s/l$，用 (28) 即可。下端 $\beta b$ 沿序列积分趋零，因 $\beta(0)=0,\partial_s\beta\in L^2$。故同一右侧还控制 $\langle\!\langle\chi|B|^2\rangle\!\rangle$。


同一式乘 $s/\sqrt r$，测试任意向量分量，得
\[
 \big|\langle \chi f A(r)(B(r)-\gamma(r) U(r))\rangle\big|
 \le C\|f\|_\infty E(r)/L_1,\quad f=f(v). \tag{31}
\]
左边由 $\int A\gamma\beta_s$ 再分部得到，$\partial_s(A\gamma)\beta$ 用 $|U|\le C$。

以下对 $p-q$ 用 (23)，$R$ 在深度 $s$ 指 $s\partial_s$，
\[
 \partial_s(s A(p-q))= A\{-F_3-U^AC_A/2+t(p-q)/2\}.
\]
$F_3$ 中的角散度是 $\sqrt s$ 乘 $C$ 的角面散度，$\partial_v t$ 也作分部。其余含 $Y$ 的项由 (28) 和 (30) 控制，$A_v$ 由 $z$ 控制。令 $D_0^2=\langle\widetilde\chi|U(r)B(r)|\rangle+C E(r)/L_1$，$\widetilde\chi$ 为稍大截断。则
\[
 |\langle\chi f A(r)(p-q)(r)\rangle|
 \le C(\|f\|_\infty+\|f'\|_\infty)
 \{(1+D_0)E(r)/L_1+D_0/L_1+D_0^2\}
     +C\|f\|_\infty\langle\!\langle\chi |U B|\rangle\!\rangle . \tag{32}
\]
下端 $s A(p-q)$ 同样沿序列趋零，由 (28) 的分层界。这里最末项可估为 $C\|f\|_\infty D_0^2$，因为由零边值和 Cauchy 不等式，
$\langle\!\langle\chi |U|^2\rangle\!\rangle\le\langle\int_0^r\chi|\beta_s|^2 ds\rangle$。


### 6.3 初始柱的极限

取 (29) 的随动光滑子列极限（仅取低于给定阶数的阶），$X=(x-x_j)/\sqrt{r_j},\rho=r/r_j$。由连续性，角块仅依赖 $v$，极限在整张角平面上有界。$rA$ 式使极限的位移 $\beta/\sqrt{r_j}$ 对 $\rho$ 仿射，斜率的降指标记为 $b_A^*$。因 $Y=0$ 且角块不依赖 $X$，$AB$ 式恰为
\[
 \partial_A b_B^*+\partial_B b_A^*=-b_A^* b_B^* .
\]
沿任一直线收缩得无全实轴非零解的 Riccati 方程，故 $b^*=0$。这里不曾先假定 $U$ 或 $B$ 小。

在每个内层、任意固定随动角紧集上，$B\to0$。式 (31) 随即给 $U\to0$，式 (30)(32) 给 $p-q\to0$。把测试截断改成任意固定随动截断只改常数，故确为点态极限，且由紧性带有所有可用的较低阶导数。于是极限 $p=q$ 与 $\rho$ 无关。此处还要排除 $X$ 依赖。直接用 $vA$ 式，在极限度量 $2dv(d\rho-\rho p(v,X)\,dv)+\gamma_0(v)dX\,dX$ 中给 $\partial_A p=0$（亦可用 $vv$ 的 $\rho$ 系数给调和性）。由 5.2 的周期论证得 $z=0$。因而在任意固定随动子柱上，(24) 连同低于给定阶数若干阶的导数任意小，$G$ 任意接近某个 $k(v)$ 模型。


### 6.4 要保持的估计

固定初始柱，置 $t_*=\log(r_j/r)$，下文简写为 $s$（不再用 $s$ 记深度）。以 $X$ 为角坐标，$\mathcal A=e^{-s/2}\partial_X$。区域取
\[
 |X|\le D(s)=D_\infty+C_*e^{-s/3},\qquad D_\infty>10 .
\]
$C_*$ 固定足够大，使侧壁严格出流，并容许下文的向过去扩大的小球。所需 $D(0)$ 固定，初始柱可包含其几倍。符号 $t$ 仍为 $\operatorname{tr}Y$。

选足够大但固定的 $J$，记 $\lambda=20a$，取 $a>0$ 小到 $a+\lambda J<1/100$。要求下列各项在本区域满足
\[
 \begin{array}{ll}
 |\mathcal A^l(Y,z,U,B,p-q)|\le e^{-(a+\lambda l)s},&0\le l\le J,\\
 |\mathcal A^l(\gamma,p,q)|\le e^{-(a+\lambda l)s},&1\le l\le J . \tag{33}
 \end{array}
\]
另要求 (24) 至六阶随动导数小于一个固定小数 $\nu$，而 $p,q$ 至八阶纯 $v$ 导数有固定界 $C'$，选得有一倍以上初始余量。可将初始柱低阶界约定为十阶的界。由 (23)，这些条件保证模型比较用到的前两阶及低阶能量系数控制。例如 $Rq$ 至两阶由 $F_3$ 给出。取 $J$ 大，使 5.3 三阶能量中的 $J/2-C_0>4$，$C_0$ 由上述固定低阶上界决定，选取时可令 $\nu\le1$。


**有限阶粗界。** 在上述条件保持的任意时段 $[0,S]$，对任意预选的大整数 $N$（先定 $N$ 再缩小 $\nu$），有至 $N$ 阶普通切向随动导数的界
\[
 \|(G,\partial_sG)\|_{C^N_{\rm tang,sc}}\le C_N e^{b_0 s}. \tag{34}
\]
$b_0$ 与 $N$ 无关，$C_N$ 允许依赖充分高阶的初始柱上界，不依赖 $S,j,\nu$。这里 $j$ 为初始柱序号。用 5.5 的 $Z_3$、4.2–4.5 的证明，取 $\sigma=0$。具体地，$U_0$（4.2 中的归一曲率）为 $O(\nu)$，$\nabla Z_3$ 的对称部分与 $\nabla E_A+\frac12 d\tau\otimes E_A$ 皆 $O(\nu)$；这些由 (23)(24) 及 $h$ 的积分式直接给出。于是 (18) 的 $o_m(1)$ 和 (21) 的顶端小系数均可用 $C_m\nu$。只需 $m\le N+4$，先选 $\nu$ 使各自吸收即可。所有切片能量用 $dv\,dX$，半径在固定内紧区间，(16) 的侧壁证明适用。$u$ 的带 $v$ 变化的光滑复合仍按 5.5 的小胞处理。故得到同一个粗指数，最后 Sobolev 只损失固定的 $e^{s/2}$。初始柱足够取到 $N+10$ 阶。


**插值与低阶界。** 取 $N$ 足够大。由 (33)(34)，(33) 中任意一项再取至四十阶切向随动导数，均有
\[
 C_N e^{-(a+\lambda l-a/100)s}. \tag{35}
\]
在单位角胞上用插值即可，边胞常数一致，$N$ 只需使插值中的粗指数损失小于 $a/100$。对 (33) 的第二行仍须 $l\ge1$。若需对裸 $p,q$ 超过八阶的纯 $v$ 导数，可在 $L^\infty$ 和 (34) 间插值得任意预取的小增长率，再放大 $N$。由 (23) 从 (35) 解出至六阶随动导数的 (24) 各量为 $O_N(e^{-0.9as})$。这是有限步的代入，每换一次 $R$ 至多添两次切向微分，$RY$ 用 $w\ne0$ 解出，$Rp,Rq$ 中均有衰减因子。所需的少量小增长率总和预取 $<a/20$。同时
\[
 |\partial_v^i Rq|+|\partial_v^i Rp|\le C_N e^{-0.9as},\qquad i\le8.
\]

关于固定有限时段的改进，给出统一理由。若初始柱序号趋无穷，任取满足暂定条件的时段，截在固定的 $S_0$。由 (34) 和 (23) 有低阶紧性。初始极限是 6.3 的平坦模型，极限管中 $W$ 满足齐次 Bianchi，初值为零，出流侧壁给 $W=0$。再由 (20) 的唯一性得该模型保持。故在所有这些截短时段内，(33) 左边及 (24) 的低阶导数一致趋零。结合上面的指数界，$\nu,C'$ 条件严格改进，包括 $p,q$ 的八阶纯 $v$ 导数（先使积分尾小，再取晚的初始柱）。


### 6.5 顶端与底端的改进

**顶端。** 对 $\mathcal A^J(W,G,\partial_s G)$ 重复 (25) 的三阶切向能量。由 (35) 各交换余项及其至三阶随动切导为
\[
 O_N\big(e^{-(1.9a+\lambda J)s}\big). \tag{36}
\]
说明这里角导数的计数。在原分量中 $W$ 的公式里每项至少含一个 (24) 量或其导数，因 $p(v)$ 单独给平坦模型。对其取 $l$ 次指定角导数，可把这 $l$ 次全部分配给因子。若打在裸 $\gamma,p,q$ 上至少一次，即可用 (35) 第二行；若打在已有的角微分因子上，已有的角微分可计入额外的四十阶。$Rp,Rq$ 先按 (23) 消去，$RY$ 同样。由此 $\mathcal A^l W$ 及所需的至四阶额外切向随动导数至多 $C_N e^{-(0.98a+\lambda l)s}$。交换 Bianchi 的误差中，有一项是至少一次角微分的系数，另一项为带导数或不带导数的 $W$。两者的指定角导数数目之和为 $J$，故有 (36)。对 (20) 的复合余项同理。没有对损失的一两次额外导数再收取 $\lambda$。

回溯至 $s/2$，可在终点取半径 $C_1 e^{-s/2}$ 的盘，位于工作域内并含目标点（可相切）。向过去用同心半径 $C_1 e^{-u/2}$，均落在 $D(u)$ 内，由 $C_*$ 选择保证。初端所需能量由 (35) 及上述 $W$ 界给出。与 (25) 同样积分，得
\[
 |\mathcal A^J(G,\partial_s G,\partial_vG)|\le C_N e^{-(1.9a+\lambda J)s}.
\]


因此 (33) 的 $l=J$ 两行都严格改进，变换变量的非线性余项仍有 (36)。

**底端的受迫项。** 由 (35)，$t,\partial_v t$ 用迹方程，$B$ 用 $F_2$ 和阻尼，得
\[
 |t|+|\partial_v t|+|F_1|+|F_2|+|F_3|+|B|\le C_N e^{-1.9as}.
\]
其中每项都有两小因子或至少一个额外角导数的 $\lambda$ 增益。用 (31)(32) 于终层，$L_1=e^{6as}$，盘可向内平移使其全在当前角域中，测试支集和扩大一倍的盘距目标点至多 $C L_1\sqrt r$。取角截断积分约为 $l^2$，$v$ 用归一非负光滑测试，宽 $e^{-as/4}$。$U,p-q$ 在这两个方向上的变化至多
\[
 C_N \left(e^{-(0.99a+\lambda-6a)s}+e^{-(0.99a+a/4)s}\right)
\]
由 (35) 即得。测试权 $A$ 有正上下界，(31) 的 $\gamma$ 为正定，故用平均即可控制点值。$D_0^2\le C_N e^{-2.9as}$，$E(r)$ 有界，$\|f\|_\infty+\|f'\|_\infty\le C e^{as/2}$。从而
\[
 |U|+|p-q|\le C_N e^{-1.2as}. \tag{37}
\]
这里 $l$ 在积分估计中为角盘半径，勿与导数阶数混同。所有估计只使用终层及其以前的暂定控制，更深处只用全局假设。


**底端的 $Y,z$。** 用相同角盘，若 $|Y|\ge e^{-1.2as}$，由 (35) 及 $\partial_vY$ 有界，整个盘上在一段长度 $\gtrsim e^{-1.2as}$ 的 $v$ 区间保持一半下界。沿输运线退一单位 $s$，$F_1$ 的积分仅 $O_N(e^{-1.9as})$，每个角点上仍可取得同阶的区间。因而 $\int|\partial_r\gamma|^2\,dr\,dv\,dx$ 至少为常数乘 $L_1^2 e^{-3.6as}$，与有限性矛盾。若 $|z|\ge e^{-1.2as}$，如 5.4，用 $\gamma_0$ 不随 $v$ 变、$z_v$ 有界，得同盘
\[
 \int|\gamma-\gamma_0|^2\,dv\,dx\gtrsim r L_1^2 e^{-6as}
\]
与上界 $Cr$ 矛盾。6.3 已在任一极限中心 $x_\infty$ 得到 $z(0,x_\infty)=0$，但这**尚不足以**直接在整个小盘使用 $\gamma_0$ 不随 $v$ 变。下一段给无需这一点的替代证明。


**用周期方程收紧 $z$，无需假设 (S)。** 先将上段对 $Y$ 的阈值换成 $e^{-1.8as}$，理由相同（$1.8<1.9$，$3\cdot1.8<12$）。于是由 $t$ 的阻尼式及 $|\partial_vY|\le C_N e^{-0.99as}$，
$|t|+|\partial_vt|+|Rt|\le C_N e^{-2.7as}$。引入
\[
 n=\partial_v+\beta^A\partial_A+\psi\partial_r,\quad
 T=\tfrac12(\partial_v\gamma+\mathcal L_\beta\gamma+\psi\partial_r\gamma),\quad
 \Theta=\operatorname{tr}_\gamma T=\partial_v\log A+\operatorname{div}_\gamma\beta+w t/2 .
\]
用 R1-F §6.1 的 $\mathrm{Ric}_{nn}=0$ 式，
\[
 n\Theta=\psi'\Theta-|T|^2+\Delta_\gamma\psi+2\zeta\cdot d_x\psi,\qquad
 \zeta_A=-B_A/(2\sqrt r).
\]
也可从 $\nabla_n n=\psi'n+\nabla^\gamma\psi$ 直接求散度。$\psi'=w+o(1)\le-c/2$。$\mathcal A w$ 及其一阶随动切导、$\mathcal A U$ 及其所需导数皆 $O_N(e^{-(0.99a+\lambda)s})$。对 $R\Theta$ 用 $R\partial_v\log A=\partial_vt/2$，其余用上式和 (23)。故
\[
 \partial_v\Theta=\psi'\Theta-|T|^2+O_N(e^{-2.7as}),
 \qquad \int_0^L\Theta\,dv=O_N(e^{-2.7as})
\]
在每一角点成立。先由周期极大值得 $\Theta_+\le C_N e^{-2.7as}$，再积分得 $\int_0^L |z|^2\,dv\le C_N e^{-2.7as}$，其中 $Y^2=O(e^{-3.6as})$。


若 $|z|\ge e^{-1.2as}$，由 $|\partial_v z|\le C_N e^{-0.99as}$，左侧至少 $c_N e^{-2.61as}$，矛盾。此证优先于需 (S) 的比较。$Y,z$ 的论证均可对一切足够大的 $s$ 同时使用，常数与初始柱序号无关。

**中间角导数。** 对第一行从 $l=0,J$ 插值。具体在 $\mathcal A$ 单位下半径 $e^{\lambda s}$ 的盘上重标至单位域，此时底端和顶端均有 $C_N e^{-1.2as}$，故中间亦有同界，恢复原单位即多出 $e^{-\lambda l s}$。边盘可用相切内盘。第二行的 $\gamma$ 用
$(\partial_s+l/2)\mathcal A^l\gamma=-\mathcal A^lY$。
对 $1\le l<J$，$\mathcal A^l F_3$ 至多 $C_N e^{-(1.8a+\lambda l)s}$，因为孤立的 $t,\partial_vt$ 用迹方程和 (35) 的二次项，$D_\gamma C$ 用 (35) 的 $l+1$ 阶，其余项均同 (36)。由 $(\partial_s+l/2)\mathcal A^l q=-\mathcal A^l F_3$，得 $q$ 的改进，$p$ 随之。至此 (33) 的所有估计在足够大 $s$ 有严格余量，例如右端可乘 $1/2$。对有界 $s$ 区间，6.4 的有限时段论证提供同样改进。


取足够晚的一个初始柱。由连续性，上述所有估计保持到 $s=\infty$。初始条件与常数选取次序为 $C',C_*,J,a,N,\nu$，再取高阶常数下所需的有限时间截点，最后选柱。没有从一个有限柱外推一项未证的统一高阶界。由 (33)(35) 及 (23)，在固定小内管已有 5.4 末的幂次结论和 5.5 所需的低阶模型比较，故后续调用 5.5–5.6 即可。$\square$

**历史与范围。** 6.2 用到 R1-F §2 也使用的 $rA$ 方程，另加带 $\beta$ 的局部端点测试。6.5 的周期方程核算参考 R1-F。单层启动的目标沿用 Claude J2.md §3.1″，其 (BG₁) 只用高阶柱和无速率 $C^0,W^{1,2}$，还需处理横向规范两支增长模。L6 另加 (28) 与位移、符号界，柱的角覆盖大幅缩小。不能从 L6 反推原 (BG₁) 版本已解决。


## 7. 去掉 L6 的平均假设

### 7.1 陈述与改变的地方

**定理 L7（候选）。** 取周期单侧 Gauss 真空管，
$\gamma,\beta,\psi$ 连续且 $W^{1,2}$ 到边，$\gamma(0)>0,\beta(0)=\psi(0)=0$，只假设
\[
 0<c\le -\psi/r\le C . \tag{38}
\]
若有 (29) 的柱列和其中所述统一有限高阶随动界，则某内管上光滑到边，内侧有非零局部 Killing 场。

要点是把增长较快的两个模式放在较慢的衰减尺度。如果其中一个先越界，真实曲率、角变化和横向剪切已经小了很多。利用这个差异再向前走一小段对数时间，即可在没有任何未来一阶控制的情况下迫使原有的零阶界失效。证明替换 6.2–6.3 和 6.5 的相应部分。这里的上下界是在假设的坐标管中，不声称每个图卡可化成这种管。

### 7.2 所需的两个先验界

第一个是 R1-F §2 的结论
\[
 \|\beta(r)\|_{L^2_{v,x}}\le C_1 r\quad\text{于任一内紧角盘}. \tag{39}
\]
复核如下。$A=\sqrt{\det\gamma},\ S=\partial_r\gamma/2,\ X=\operatorname{tr}S,\ \zeta=-\gamma\partial_r\beta/2$。由 $\mathrm{Ric}_{rr}=0$，$X'=-|S|^2$，故层上 $\|X\|_1$ 一致有界。记 $K$ 为二维高斯曲率。交叉聚焦及 $rA$ 式给


\[
 \partial_v(AX)+\partial_i(\beta^i AX)+\partial_r(\psi AX)
   =A(K+\operatorname{div}_\gamma\zeta-|\zeta|^2),\qquad
 \partial_r\{A(K+\operatorname{div}_\gamma\zeta)\}
    =-2\partial_i(AS^{ij}\zeta_j).
\]
后式由二维曲率变分得出。故 $A(K+\operatorname{div}\zeta)$ 对每个固定光滑截断一致有界。以只依赖角坐标的截断积分前式至深度 $r$。底端 $\psi AX$ 为零，顶端贡献 $O(r)$，$\int_0^r\int|\beta X|=o(r)$ 由 $\partial_r\beta,X\in L^2$ 及零迹。得 $\int_0^r\int|\zeta|^2\le Cr$，再积分得 (39)。第二个界为 6.5 用到的 $\partial_r\gamma\in L^2$，能在一片比 $\sqrt r$ 宽得多的区域上排除 $Y$ 持续。

### 7.3 初始柱中的刚性

取如 6.3 的极限，$rA,AB$ 仍给 $\partial_\rho\beta^*=0$，其中 $\beta^*=\lim\beta/\sqrt{r_j}$。极限 $rv$ 式给 $\partial_\rho^2\psi^*=0$，$\psi^*=\lim\psi/r_j$。暂时在固定的 $\rho$ 带中
\[
 \gamma^*=\gamma_0(v),\qquad
 \beta^*=b(v,X),\qquad \psi^*=k(v,X)\rho+f(v,X). \tag{40}
\]
需要将原序列的约束传给此模型的任意更小固定深度。说明这一点，避免擅自把 (38)(39) 施加给一个只在一圈上得到的极限。


给定 $\epsilon_0>0$ 及任一固定终端角盘，在 $[\epsilon_0,1]$ 上 (40) 的全部所需有限阶导数有一致界，因原柱上的界对整张极限角平面一致。用从终端向过去线性扩大的角盘，速度选得大于在 (38) 以及 $|\beta/\sqrt{r_j}|\le\|b\|_\infty+1$ 下的锥速。直到实际解首次在 $C^3$ 距离 (40) 达到小的固定数，切片一致类空且全部低阶系数有界。高阶切向导数在此有限域上有统一界。具体用 4.2–4.5 取 $\sigma=0$，只需有限阶，(18) 的小系数改为有界 $C_m$ 即够，也可直接对完整的 $\nabla^m\mathcal R$ 取能量。此时 (21) 顶端也允许 $C_m H_m$，(20) 保证没有导数损失。$C_m$ 可依赖 $\epsilon_0$。时间高阶用 (23) 或 Bianchi 和 (20) 补足。由此有 $C^3$ 紧性直到首次退出，若退出时间变化可在收缩圆盘上拉回固定盘，使用单侧的同一导数界。

任一极限在此段上仍有 $\gamma=\gamma_0(v)$，因为原度量连续。由 $rA,rv$ 对固定 $(v,X)$ 的径向唯一性，只能是 (40)。这排除首次退出，也将 (38) 和 (39) 传到任意固定 $\rho=\epsilon_0$，无需事先知道 (40) 在更小深度的切片类空。由
$\|b\|_{L^2_{v,X}(\text{终端盘})}\le C_1\epsilon_0$ 和 $|k\epsilon_0+f|\le C\epsilon_0$ 得 $b=f=0$。再用 6.3 最后的 $vA,vv$ 式，得到启动所需的小性。


### 7.4 短时推进引理

以下估计不要求 $w=\psi/r$ 的纯 $v$ 导数或 $U$ 的纯 $v$ 导数在后续时间内有界。设起始小层用自身尺度归一，时间 $\xi=\log(r_{\rm in}/r)$，角坐标 $X=(x-x_0)/\sqrt{r_{\rm in}}$。令
\[
 L=r\partial_r,\qquad N=\partial_v+\beta^A\partial_A+\psi\partial_r,\qquad E_A=\sqrt r\,\partial_A
\]
其中右侧 $\partial_A$ 仍为原物理角导数。用 $(L,N,E_A)$ 取分量。记 $\mathcal U_i=r^{-1}\nabla^i\mathcal R$ 的全分量数组。$g/r$ 在此架只有 $g(L,N)/r=1$ 与角块。令 $P=p-q$。假设 (38)，初始盘上 $\gamma^{\pm1},q,\partial_vq$ 有固定界，且
\[
 |\mathcal U_{\le3}|+
 |Y|+|z|+|B|+|U|+|\partial_vY|
       +|\mathcal A(\gamma,Y,B,U,p,q)|\le\eta. \tag{41}
\]
初盘半径取固定但足以容纳下述依赖域。则有仅依赖固定界的 $C_2$，当 $\eta e^{C_2 T}$ 足够小，固定小内盘上 $0\le\xi\le T$ 有
\[
 |U|+|Y|+|B|+|z|+|\partial_\xi q|\le C_2\eta e^{C_2\xi},
 \quad |\partial_\xi P-P|\le C_2\eta e^{C_2\xi}. \tag{42}
\]
为避免歧义，(41) 不含 $|P|$ 本身。


**证明。** 先假定 (41) 中除 $\mathcal U_2,\mathcal U_3$ 外各量至多 1，$\gamma^{\pm1},q$ 留一固定余量。于是 $|p|\le C+O(1)$。$g$ 的联络在所用架中一致有界。具体用 Koszul，$[L,N]$ 只含 $B$ 与 $R w$，$[L,E_A]=E_A/2$，$[N,E_A]$ 只含 $w,\mathcal A U,\mathcal A w$，且 $N\gamma$ 只含 $z,U\mathcal A\gamma,wY$。由定义 $R w$ 代数依赖 $p,q,\gamma,Y,U,B$。这里没有 $\partial_v p,\partial_v U$。

从固定半径盘随 $\xi$ 缩小，法向速度取 $C_*e^{-\xi/2}$，总损失有限。用两式 Bianchi 对 $\mathcal U_i,\ i\le3$ 取 Maxwell 能量，得
\[
 \sum_{i=0}^3\|\mathcal U_i(\xi)\|_{L^2(dv\,dX)}\le C\eta e^{C\xi}.
\]
给出所需系数检查。在每一组后指标及导数槽上，把前两槽作为二形式，取时向乘子 $N-L$（按时间定向可整体变号），其变形张量在该架以 $r$ 归一有界。$\xi$ 切片的归一法向与它一致类时且相对快度有界，因 $d\xi(L)=-1,d\xi(N)=-w$ 及 (38)。通量和体积的标量 $r$ 幂只产生有界零阶项。亦可对前两槽直接用 $g/r$ 作散度，其联络与 $g$ 的差有界，切片体积相对 $dv\,dX$ 仅有 $e^\xi$ 及有界因子，取电磁应力张量的 $e^{-\xi}$ 倍即可。


   余槽当作标架分量时，所生的项只乘一次联络。协变交换误差是 $a+b=i-1$ 的 $\mathcal U_a\mathcal U_b$，总有一因子属 $0,1$ 阶，暂定界足够。因而能量常数不涉及任何未控导数。对切片单位胞，分量沿 $\partial_v,\mathcal A$ 的一阶普通导数至多 $C(|\mathcal U_{i+1}|+|\mathcal U_i|)$，用 $W^{1,2}\subset L^6,\ W^{1,6}\subset L^\infty$ 两次，得
$|\mathcal U_{\le1}|\le C\eta e^{C\xi}$。从 $dv\,dX$ 转为单位胞体积的 $e^{\xi/2}$ 损失已计入。边胞同样。

径向公式 (20) 给 $\gamma,Y,U,B,p,q$ 的常微分系统。除了 $\partial_\xi\gamma=-Y$ 与
$\partial_\xi P=P+U^AC_A/2-\partial_\xi q$，还需注意当 $Y=B=\mathcal U_0=0$ 时 $Y,B,q$ 的径向导数均零，无论 $p,U$ 为何值（$g_{ab}$ 此时仿射且 $g_{aA}'=0$）。$U$ 的式见 (23)。所以
\[
 |\partial_\xi(Y,B,q)|\le C(|Y|+|B|+|\mathcal U_0|).
\]
对系统作一次角导数亦可用 Gronwall，因 $\mathcal A\mathcal U_0$ 由上一步控制，系数是有界值域上的光滑代数函数。最后 $Y$ 的径向式只用 $\gamma,Y$ 及 $\mathcal U_0(L,E_A,L,E_B)$。在此式取 $\partial_v$ 时，不会微分到 $p,U$，而 $\partial_v$ 是 $N-U^AE_A-wL$。故 $\partial_v Y$ 与 $z$ 同样有界于 $C\eta e^{C\xi}$。增大 $C_2$，暂定界严格改进，得 (42)。$\square$


### 7.5 把不稳定项单列

继续使用 6.4 的 $s,X,D(s),J,a,\lambda$，取
$0<d< a/(100(1+C_2))$。这里 $C_2$ 的固定界可用全管椭圆性、(38) 及初始低阶常数的放大值，在 $N,\nu$ 和柱选择之前固定。将 (33) 改为
\[
 \begin{array}{ll}
 |(Y,z,B)|\le e^{-as},\qquad |(U,P)|\le e^{-ds},\\
 |\mathcal A^l(\gamma,p,q,Y,z,U,B)|\le e^{-(d+\lambda l)s},&1\le l\le J .
 \end{array} \tag{43}
\]
不设未来的 $U$ 上界。仍取低阶暂定条件。以下证明 (43) 在任一足够晚的时刻 $S$ 可严格改进，常数与 $S$ 无关。

6.4 的粗界与有限时段证明只用暂定侧的量，所以原样适用。取 $N$ 更大，(35) 对 (43) 所列各项再取至四十阶随动切导时指数只损失 $d/100$。低阶随动导数和 $p,q$ 的纯 $v$ 导数界同样改进，容许以 $d$ 代替 $a$。顶端的 (36) 改成
\[
 O_N(e^{-(1.9d+\lambda J)s}).
\]
全部指定角权仍按 $\lambda$ 分配，每项中的两个小因子各至少给 $d$，其余同 6.5。因此 $\mathcal A^J$ 各项有此改进。

底端 $t,\partial_vt,B$ 仍有 $O_N(e^{-1.9as})$ 界。这里 $F_2$ 用 $\mathcal A Y$ 和 $tB$，不消耗 $U,P$ 的衰减率。$F_1$ 中的 $(w-\psi')Y$ 只给有界系数乘 $Y$，将其留在输运左侧；在一个单位时段内积分因子一致有上下界。


除可留在左边的有界矩阵乘 $Y$ 外，$F_1$ 其余项至多 $O_N(e^{-1.9as})$，因为独立源为角导数项或 $B B$。因此 6.5 仍以同一证明给出 $|Y|\le e^{-1.8as}$。同样的周期方程给 $|z|\le e^{-1.2as}$，用到 $\psi'=w+o(1)\le-c/2$，其中 $o(1)$ 允许慢至 $O_N(e^{-0.9ds})$。$R\Theta$ 的 $(Rw)t$ 项只需 $Rw$ 有界。

对 $U$ 直接使用 (39)。若 $|U|\ge e^{-2as}$，则在半径 $e^{6as}\sqrt r$ 的内移角盘及长度 $\gtrsim e^{-2as}$ 的 $v$ 区间上保持一半，因 $\mathcal A U=O_N(e^{-(\lambda+0.99d)s})$，$\partial_v U$ 有界。于是
\[
 C_1^2 r\ge\int|U|^2\,dv\,dx\gtrsim r e^{(12-6)as},
\]
矛盾。至此只有 $P$ 未改进。

### 7.6 终端越界的矛盾

在时刻 $S$ 的任意足够大的**固定**随动角盘上（先取盘留在工作域内），(41) 的左侧至多
\[
 \eta=C_N e^{-0.8a S}. \tag{44}
\]
特别说明曲率和 $\mathcal A p$。后者由 (43) 的 $\lambda$ 增益。此层 $U$ 已有 $e^{-2aS}$ 的点态界，亦可再插值得到有限个纯 $v$ 导数界。$P$ 本身无此快衰减，但在无角变化且 $Y=z=B=0$ 的情形，(23) 给 $Rq=0$，$g$ 是


\[
 2dv\{dr-(k(v)r+f(v))dv\}
  +\gamma_* (dx-b(v)dv)^2 .
\]
此式恒平坦，局部平移角坐标后直接算二维基底曲率为零。因此在坐标曲率及前三个协变导数的表达式中，先以 (23) 递归消掉径向导数后，若令 $Y,z,B$ 及其切导、所有至少含一次角导的量为零，余式恒为零。这里允许 $p,q,U$ 的任意纯 $v$ 喷射，因为在固定层 $k,f,b$ 的纯 $v$ 喷射可任取。于是每项至少有一个快衰减因子。用 (43) 的切向插值及 (23) 即得 (44)。所用的纯 $v$ 喷射阶数有限，超过预先控制的部分可由 (34) 与零阶界插值，取总损失小于 $a/10$。$Rz,RB,Rq,RY$ 的每次代入最多增加两次切导。这个核对避免对尚缓慢变化的 $P$ 直接作过强的衰减假设。

若 $|P(S)|\ge e^{-dS}/4$，内移固定个随动单位使该点成为可用初盘中心，$\mathcal A P$ 界使其仍有 $e^{-dS}/8$ 的下界。向更深处取 $T=2dS$，(44) 满足 7.4 的小性要求。由 (42)
\[
 |e^{-T}P(S+T)-P(S)|\le C T\eta e^{C_2T}=o(e^{-dS}).
\]
故 $|P(S+T)|\gtrsim e^{dS}$。但 $q(S+T)$ 有界，$U(S+T)$ 仍小，$p=w-|U|^2/2$ 由 (38) 有界，矛盾。此步没有在 $S$ 以后假设 (43)。


最后在 $\mathcal A$ 单位下半径 $e^{(\lambda+0.9d/J)s}$ 的盘上由 $0,J$ 两端插值，得 $Y,z,B,U,P$ 中间阶有严格增益 $0.9dl/J$。$\gamma,q,p$ 仍如 6.5 用阻尼的角导数方程，其中 $F_3$ 对 $1\le l<J$ 的目标界可换为 $C_N e^{-(1.8d+\lambda l)s}$。$p-q$ 的中间角导数已经改进。故 (43) 在大时刻的所有项均有严格余量。固定有限时刻由 6.4 的紧性论证处理。连续性给出无限时间的 (43)，5.5–5.6 随即完成证明。$\square$

**第一轮的主要局部结论。** L7 的高阶条件只要求在稀疏柱列上成立。若一块无局部 Killing 场的周期弱边界满足 (38)，则不能有这样的柱列。具体可先固定十阶常数，随之确定有限 $M$，再固定 $M$ 阶常数。若其余假设相同，则在任意内紧角域存在有限的 $K_*$ 和足够小的 $r_*$，使每个 $r<r_*$、每个中心处半径 $K_*\sqrt r$ 的柱，至少一项指定界失效。否则逐次取 $K_j\to\infty,r_j\to0$ 即与定理矛盾。这未给出一个从 $C^0\cap W^{1,2}$ 自动满足的高阶界，也未处理未必有周期坐标管的一般回归。


### 7.7 一个非闭轨版本

以下说明怎样把周期改为无理回转。取横截为圆柱 $I\times S^1$，在展开的 $v\in\mathbb R$ 上用坐标 $x=(y,\vartheta)$，过一圈把角标签按
$F(y,\vartheta)=(y,\vartheta+\alpha)$ 粘合，$\alpha/(2\pi)$ 无理，即 $g(v+L,x)=g(v,Fx)$。两侧截面内缩只在 $y$ 上进行。(29) 的柱取为
$|y-y_j|<K_j\sqrt{r_j}$ 及整条角圆、整圈 $v$。在该情形下，若
\[
 \partial_v\gamma_0(v,x)=0 \tag{S}
\]
则 L7 的结论仍成立。(S) 可单列为假设，或在 R1-F §§5–8 的弱剪切论证成立时使用该稿的回归推论。若好柱覆盖固定开子圆柱的一列完整薄层，则下述证明本身给出该子圆柱上的 (S)，无需外加。

*初始柱。* 7.2 的角截断只依赖 $y$，过圈边界项相消，(39) 成立。7.3 在展开图上使用，固定终端盘只取有限 $v$ 段，由有限的内域锥速，可在初始层上加大 $v$ 段包含其依赖域。变换 $F$ 是平移，随动界、(39) 及所有连续模在所有圈一致。由此任意柱心列的极限仍为 $b=f=0$ 的模型。若覆盖固定开子圆柱，则 $\gamma_0(v,x)$ 在每个这种中心亦满足 Raychaudhuri 式。它沿整条实轴有界，$k\le-c$ 给 $\Theta\le0$，而面积密度在整圈平移的子列下回到原值，故 $\Theta=0$ 及 (S)。


*估计。* 6.4 的粗界现在在 $v$ 与放大的 $\vartheta$ 两个实轴上用指数权
\[
 \omega=\exp(-\sqrt{1+(v-v_*)^2}-\sqrt{1+(X_2-X_{2*})^2})
\]
乘积分，中心任意，$X_2=\vartheta/\sqrt{r_j}$。$y$ 仍在收缩的带上。权的导数不超过权乘常数，所以能量增至多多一个固定常数，(16) 分部只添同类低阶项。插值时权在每个单位胞可比，可用带权 Hölder 求和，再由任意中心恢复逐点界。中心与柱序号无关的 (34)(35) 遂成立。6.5 的高角能量只需固定大小角盘，在展开的 $v$ 轴取指数权。相应地，7.4 可只取 $v$ 指数权，外流角盘缩小同前。$h_v+w h=-1$ 的积分在整个展开轴上一致收敛，保持黏合关系。

$Y,U$ 的底端证明只用短 $v$ 区间和单位时间的回溯，故照旧。$z$ 的底端直接用 6.5 中有 (S) 时的 $\gamma-\gamma_0$ 的角盘积分估计。它只需带上任意短 $v$ 区间，不需沿无理回转等待一个近回返时间。中间角导数亦不变。5.5–5.6 可用相同权，特别是 $Y$ 的终端极限论证只用一致的流变分界。展开轴上等度连续性来自紧商。


*光滑后的换标。* 写边上 $R_{vA}=0$ 为 $d_x k=\partial_v b$，其中 $b$ 是 $\partial_r\beta_A|_0$ 的固定带号倍数。于是
\[
 d_x\int_0^L k(v,x)\,dv=F^*b_0-b_0,\qquad b_0=b(0,\cdot).
\]
$d b_0$ 在 $F$ 下不变，故在全部角平移下不变。以横杠表示角平均，$b_0-\overline b_0$ 闭且沿角圆积分为零，故等于 $d f_0$。从 $h_v+k h=-1$ 得
\[
 T(x)=\int_0^L h^{-1}dv
      =T_0+u(x)-u(Fx),\qquad u=f_0+\log h(0,x).
\]
$T_0$ 为 $T$ 的角平均，严格正。故以新参数 $\int_0^v h^{-1}dv-u(x)$ 可使过圈的参数差恒为 $T_0$（比较 $(v+L,x)$ 与 $(v,Fx)$）。在此参数下重建 Gauss 管，横截黏合仍为固定平移。喷射的输运方程中有界整线解唯一，平稳性归纳与周期情形相同。最后的波能量可在紧商上积分。$\square$


### 7.8 已有结果的界限

检索到的光滑紧视界代表结果包括 [István Rácz 的闭轨工作](https://arxiv.org/abs/gr-qc/0101102)、[Petersen–Rácz](https://link.springer.com/article/10.1007/s00023-023-01335-9) 和 [Bustamante–Reiris](https://arxiv.org/abs/2006.08934)。这些支持光滑阶段的背景与目标。L4–L7 的研究内容是从带定量初阶或稀疏高阶信息的弱边界推进到这个阶段，在局部管内完成最后的波估计。未核查所有近期非公开稿件，无优先权断言。Claude 目录 J2.md 是这一支最直接的组内在先材料。



## 8. 合并研究　双零管中的两个比较标架

个人第一轮主攻已于 01:44:43 UTC 满 60 分钟，跳时见状态。以下为收齐其他席之前的同轮合并研究。独立接续 R1-H.md §§4–6、9–11 的相对流。这里改用两个不同的同构比较角张量，希望允许非脐截面、光滑非恒曲率以及非零的旋转一形式。

### 8.1 判据和记号

**命题 L8（候选）。** 在小角盘与周期 $v$ 上有真空双零管
\[
 g=2a\,dv(dr+\kappa r\,dv)+
       \gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv),\qquad \kappa>0,
\]
$0<r<r_0$ 光滑，连续且 $W^{1,2}$ 至边，$\gamma_0>0,\ a_0=1,\ \beta_0=0$。设存在光滑到边的同型真空参照管 $\bar g$，系数不依赖 $v$，$\bar\gamma_0=\gamma_0$，$\bar\beta_0=0$。要求

* $a=\bar a$，即同一管内整个双零 lapse 已给定；
* $|\beta|\le C r^\delta$，$\delta>0$；
* 下面的 $X$ 有与 $\bar X$ 相同的 $L^1$ 边值，$\beta/r\to\partial_r\bar\beta(0)$ 于分布。

则在更小内盘及充分小深度有 $g=\bar g$。这里没有对内部剪切、挠率或切向高阶增长的假设。要求同一 lapse 是实质性限制，亦未从任意数据构造参照延拓。为自足，仅要求引用 H5 中用到的两个流界时明示，后面另说明它们的取用条件。


沿用 H 稿 $Q=\sqrt{\det\gamma},\ L=a^{-1}\partial_r,\ n=\partial_v+\beta-\kappa r\partial_r$，$B=\frac12\gamma^{-1}L\gamma,\ P=\frac12\gamma^{-1}(\partial_v+\mathcal L_\beta-\kappa r\partial_r)\gamma,\ X=\operatorname{tr}B,\ Y=\operatorname{tr}P$。定义 $\sigma=d_x\log a,\ \zeta=(\gamma\beta_r/a+\sigma)/2,\ \eta=\zeta-\sigma,\ b=n\log a-\kappa$。$D_L,D_n$ 表示角丛上的度量联络，向量上分别是 $L+B$ 和 $\partial_v+\mathcal L_\beta-\kappa r\partial_r+P$，协变槽取对偶。使用交叉聚焦及真空结构式，见 R1-H §§6、10、11。下文的 $N$ 是空方向第二基本形式之差。

### 8.2 边值和积分界

在内管有
\[
 |X|+|Y|/r\le C,\qquad \int_0^{r_0}|B|^2\,dr\le C,\qquad
 \int_0^{r_0}|P|^2\,dr/r^2\le C . \tag{45}
\]
第一积分沿固定 $v,x$，第二积分沿 $n$ 的线。前一半由 $LX=-|B|^2$ 和有界的 $X_0=\bar X_0$。后一半用 H5，其分布
$\mathcal F=\kappa Q_0 X_0-\partial_v(Q_0 X_0)-\operatorname{div}\lim Q\beta_r$
与参照解相同，因 $Q\beta_r$ 有分布迹且等于 $Q\beta/r$ 的极限。为说明最后的乘法，$\int|\beta(r)|^2=o(r)$，$\|Q(r)-Q_0\|_2=o(\sqrt r)$，故可替换系数。$\mathcal F$ 光滑有界。这里取用 H5 的无角塌缩论证，不从弱迹直接推逐线界。


$n$ 的角流直到端点双向一致 Lipschitz，因沿线度量和逆度量的畸变至多 $e^{C\int |P| dr/r}$。端点角标存在，位移 $\le Cr^\delta$。$Y/(ar)$ 沿这些线有迹，等于参照迹。确实其沿流导数为 $-|P|^2/(ar)$，取整圈子列，像测度雅可比由 $Y=O(r)$ 收敛到正函数；双向 Lipschitz、换元和 $\mathcal F$ 鉴别此迹，参照迹不随 $v$ 变。

又有
\[
 R^{-1}\!\int_{r<R}(|\zeta-\bar\zeta|^2+|\eta-\bar\eta|^2)\,dr\,dv\,dx\ \longrightarrow0. \tag{46}
\]
先证 $\zeta$。把
\[
 nX+(b+Y)X=K-\operatorname{div}_\gamma\zeta-|\zeta|^2
\]
乘 $Q$，在周期及深度平均，测光滑紧支角截断。左侧变为
$\partial_v(QX)+\operatorname{div}_x(Q\beta X)-\kappa r\partial_r(QX)+bQX$。$QX$ 有 $L^1$ 迹，$b\to-\kappa$，极限已知。$QK$ 的分布平均迹为 $Q_0K_0$，因为在光滑代数选择的角标架中它是联络一形式的外微分，该一形式是 $A(\gamma)\partial_x\gamma$ 型；替换系数为 $A(\gamma_0)$ 的误差除以 $R$ 后由径向 Poincaré 和两个 $L^2$ 尾量控制。挠率同样先替换系数再用 $\beta(R)/R$ 分布迹，得到参照迹。故平方范数平均收敛，由极化得 (46)。$\eta$ 用 $\sigma$ 已知。


### 8.3 两个标架和比较方式

固定定向光滑 $\gamma_0$ 正交余标架 $e_0$。$e_l$ 由 $D_L e_l=0$ 自边上径向搬入。$e_n$ 由 $D_n e_n=0$ 自末端角标 $e_0$ 沿 $n$ 反向搬入。参照标架亦如此。对 $e_l$，(45) 保证通常的绝对连续构造；对 $e_n$，先把余标架反拉到固定的起始角盘，在反拉束中以 $F_{r,0}^*e_0$ 为终值解可积系数的线性常微分方程，其中 $F_{r,s}$ 为 $n$ 流从深度 $r$ 到 $s\le r$ 的角映射，沿流同时移动 $v$。下面说明它等于从正深度 $s$ 以 $e_l(s)$ 反向搬运的极限。

对固定 $r$ 有 $D_x F_{r,s}\to D_x F_{r,0}$ 局部强 $L^2$。事实上 $F_{t,s}$ 在 $s<t\downarrow0$ 一致接近恒等，角微分对初末 $\gamma$ 的等距缺陷由 (45) 至多 $C\sqrt t$。两端度量都一致接近 $\gamma_0$，从而角微分到当地保向等距群的距离一致趋零。用任一固定内盘上的截断，展开 $|D_x F_{t,s}-I|_{\gamma_0}^2$，首项趋 2，交叉项由分布收敛趋应有值，故强趋零。复合与双 Lipschitz 给出所需 Cauchy 性。$D_L e_l=0$ 给 $|e_l(s)-e_0|\le C\sqrt s$，所以终值与搬运后的标架都强收敛。


记 $\omega_i$ 为 $e_i$ 的角联络，符号取 H 稿 §9.2 的约定。则
\[
 \partial_r(\omega_l-*\zeta)=a*(2B\zeta-X\sigma),\qquad
 (\partial_v+\mathcal L_\beta-\kappa r\partial_r)(\omega_n+*\eta)
      =-*(2P\eta+Y\sigma). \tag{47}
\]
这是角度量变分 $\dot\omega=*(\operatorname{div}D-d\operatorname{tr}D)$，其中 $\dot\gamma=2\gamma D$ 且余标架无额外旋转，配合 $\dot*=*((\operatorname{tr}D)I-2D)$ 及两条挠率式。两个式子的边值为 $\omega_0-*_0\zeta_0,\omega_0+*_0\eta_0$，第二式按反拉解释，$\zeta_0,\eta_0$ 均取参照迹。

细节如下。$e_l$ 可以先从正深度 $s$ 用 $\gamma(s)$ 关于 $e_0$ 的对称平方根标架出发。其初始角联络沿 $s\|\partial_x\gamma(s)\|_2^2\to0$ 的列分布趋于 $\omega_0$。同时按 (46) 可令挠率在该列强收敛。若要直接识别真实 $e_l$ 的角联络，在对称平方根标架中取相对旋角，其径向导数为一个光滑矩阵一形式作用于 $\gamma_r$，一形式在恒等处为零。相对旋角自零深度的积分一致 $O(s)$，其角导数分布趋零。先对该旋角取分布角导数，用 (47) 第一式，所得表达在各内紧域为 $L^2$，因 $\int |B||\zeta|\,dr\le C(\int|\zeta|^2dr)^{1/2}$。故 $e_l$ 有局部平方可积角导数，且沿上述列 $\omega_l(s)\to\omega_0$ 强 $L^2$。


用 $e_l(s)$ 为第二个搬运的初始值，按 (47) 第二式反拉；一形式反拉只用一阶角微分。$D_x F_{r,s}$ 的强收敛与双向界处理初值，右端沿流的积分由
$\int |P||\eta|\,ds/s\le C(\int|\eta|^2ds)^{1/2}$
控制，雅可比有界。故 $\omega_n$ 的式子在局部 $L^2$ 中成立，进而 $e_n$ 的角导数也在此类中。所有分部可用角弱导数和沿各自流的绝对连续性，不需求 $D_L e_n$ 或 $D_n e_l$。

在 $e_i,\bar e_i$ 中保留同一组分量来搬入参照张量，写作 $[\,\cdot\,]_i$。作如下交错选择
\[
 M=B-[\bar B]_n,\qquad N=P-[\bar P]_l,\qquad
 Z=\zeta-[\bar\zeta]_l,\qquad H=\eta-[\bar\eta]_n,
\quad m=\operatorname{tr}M,\quad p=\operatorname{tr}N .
\]
原因是 $B,\eta$ 的演化方向为 $n$，$P,\zeta$ 的演化方向为 $L$。这样同一差在求输运导数或角导数时恰有需要的标架。记
\[
 D=|e_l-\bar e_l|+|e_n-\bar e_n|+|\beta-\bar\beta|,\quad
 O=|\omega_l-\bar\omega_l|+|\omega_n-\bar\omega_n|,\quad
 A=|M|^2+|N|^2/r^2,\quad U=|Z|^2+|H|^2 .
\]
这里 $A,U$ 局限本节。则 $|Z-H|\le CD$，且 $D$ 一致有界。


### 8.4 标架误差的加权估计

取 $0<\alpha<\min(\delta,1/2)$，$w=\exp[-\lambda(r^\alpha+c_0 |x-x_*|)]$，$\lambda\ge1$。$c_0>0$ 固定小，$\lambda$ 足够大。$\|\cdot\|_w$ 用权 $w\,dr\,dv\,dx$。取外角盘内的固定截断，后面所有估计容许右侧加 $C e^{-c_1\lambda}$，$c_1>0$ 仅依赖截断及 $r_0$，且可对中心 $x_*$ 在一个内盘统一。具体作法是把同一个固定光滑截断乘在各量上，导数或平移导致的误差在外环处计入指数项。选 $r_0$ 小使轨道位移不及外环到中心距离的 $1/4$，并把截断取成在该内环上恒为 1。下式先略写这些指数项。置
$\mathcal E=\|\sqrt A\|_w+\|\sqrt U\|_w+\|D\|_w$。
要证
\[
 \|D\|_w\le C\sqrt{r_0}\,\mathcal E,\qquad
 \|O\|_w\le C\mathcal E,\qquad
 \|(1+\lambda r^\alpha)^{1/2}(|m|+|p|/r)\|_w
       \le C\sqrt{r_0}\,\mathcal E. \tag{48}
\]

沿 $L$ 或 $n$ 由小深度 $s$ 积至 $r$ 时有
\[
 w(r,x)\le w(s,F_{r,s}x)e^{-\lambda(r^\alpha-s^\alpha)/2},
\]
后文径向积分取 $F$ 为恒等映射。雅可比有统一双侧界。反拉记号略去，积分算子 $Tf(r)=\int_0^r f(s)\,ds$ 因此满足


\[
 \|Tf/r\|_w\le C\|f\|_w,\quad
 \|\lambda Tf\|_w\le C r_0^{1-\alpha}\|f\|_w,\quad
 \int w(1+\lambda r^\alpha)T(|f|^2)\le C r_0\|f\|_w^2 . \tag{49}
\]
第一式为沿线 Hardy 不等式，第二式用 $r^\alpha-s^\alpha\ge\alpha r_0^{\alpha-1}(r-s)$ 及卷积，第三式换序用 $r\le r_0$。沿线参数改为固定深度标号，雅可比有界即可。以后 $T$ 可作用于绝对值。

沿 $L$ 用余标架方程及 $\partial_r\beta=a\gamma^{-1}(\zeta+\eta)$，得
\[
 |e_l-\bar e_l|+|\beta-\bar\beta|
       \le C T_l(\sqrt A+\sqrt U+D).
\]
由 $LX=-|B|^2$ 与 $n(Y/(ar))=-|P|^2/(ar)$，取差后沿各自线积分，用 (45) 作 Cauchy–Schwarz 得
\[
 |m|^2+|p|^2/r^2\le C(T_l+T_n)(A+D^2).
\]
沿 $n$ 竖向参照差还包含 $\Delta\beta\cdot d_x(\bar Y/(ar))$ 再除以 $r$；此处应在右侧的 $T_n$ 内补加 $|\Delta\beta|^2/r^2$，其中 $\Delta\beta=\beta-\bar\beta$。上一行及 (49) 控制该项。因此 (48) 的末式成立。


比较 $F=F_{r,s}$ 和参照 $\bar F=\bar F_{r,s}$，以下估计对 $0\le s\le r$ 一致。位移差 $V=F-\bar F$ 至多 $C T_n(|\Delta\beta|/r)$，用光滑 $\bar\beta=O(r)$ 比较流方程即可。写
\[
 K_* = T_l(\sqrt A+\sqrt U+D)+
 T_n(\sqrt A+D+|\Delta\beta|/r).
\]
有
\[
 |V|\le C K_*,\qquad
 |F^*\gamma_s-\bar F^*\bar\gamma_s|\le C K_*+Cr\sup_{0\le t\le r}|D_x(F_{r,t}-\bar F_{r,t})| . \tag{50}
\]
取 $\gamma_s$ 时 $v$ 随流走到该层。后式将反拉度量积分至 $s$，导数为反拉 $2\gamma P$ 乘 $-1/(\kappa s)$。比较时在同一点先相减，差由 $|N|/s+D$ 控制，余下的参照项 $C^1$ 有界，只需位移及微分差。$s=0$ 取强极限。为避免把对连续多层的上确界放到 $L^2$ 里面，实际在 (50) 最后一项使用更精细的
$C\int_s^r |D_x(F_{r,t}-\bar F_{r,t})|\,dt$。


在 $\gamma_0$ 的局部等温坐标作比较。两映射均保向、双向 Lipschitz，$D_x\bar F=I+O(r)$，$\gamma_s,\bar\gamma_s$ 距 $\gamma_0$ 一致 $O(\sqrt r)$。于是
\[
 |\partial_{\bar z} V|
 \le C\big(|F^*\gamma_s-\bar F^*\bar\gamma_s|+
        |(\gamma_s-\bar\gamma_s)(F)|+|V|\big)+C\sqrt r\,|D_x V| .
\]
验证时把两端的目标度量都改成 $\bar\gamma_s(\bar F)$，误差为括号中后两项。对 $D_x F(D_x\bar F)^{-1}$ 作该度量的极分解，距保向等距群由度量差控制。因该度量与欧氏共形矩阵差 $O(r)$，其旋转 $R$ 的反全纯部分至多 $Cr|R-I|$，乘回 $D_x\bar F$ 即得。

对截断乘 $\sqrt w V$ 用二维 $\|D f\|_2\le C\|\partial_{\bar z} f\|_2$。权误差 $\lambda |V|$ 由 (49) 控制。对每一固定 $s$ 在 $r\ge s$ 取范数，$\|(\gamma_s-\bar\gamma_s)(F)\|_{w,r\ge s}\le C\sqrt{r_0 s}\mathcal E$，由径向积分及 $w(r)\le w(s,F)$ 即得。以 $L^2$ 范数的上确界吸收 (50) 的积分余项，得
\[
 \sup_{0\le s\le r_0}\|D_x(F_{r,s}-\bar F_{r,s})\|_{w,r\ge s}
       \le C r_0^{1-\alpha}\mathcal E .
\]


比较 $e_n$ 的反拉方程。末端的误差由 $s=0$ 的位移与微分差控制。沿线方程的系数积分有界，系数差的积分如 (50)，用 $|N|/s+D$ 及参照的位移和微分差估计。因此 (48) 第一式成立。对 (47) 两式同样处理，沿 $L$ 的被积式之差至多
$C[(1+|B|)(\sqrt U+D)+|M|]$，
沿 $n$ 除以 $s$ 后至多
$C[(1+|P|/s)(\sqrt U+D)+|N|/s]$
再加两种流差。两式的积分由 (45)(49) 控制；末端的参照一形式光滑，仍只需一阶映射差。于是得 (48) 第二式。

### 8.5 差能量的散度

令
\[
 \mu=|M|^2-m^2,\quad \rho=|N|^2-p^2,\quad
 J_1=n\mu-L|Z|^2+2(M-mI)Z^\sharp,\quad
 J_2=L\rho-n|H|^2-2(N-pI)H^\sharp .
\]
右式里的 $n\mu,L\rho$ 等表示向量乘标量。证明
\[
 \begin{split}
 |\operatorname{div}_g J_1 + b\mu|+
 r^{-1}|\operatorname{div}_g J_2+b|H|^2|
 \le C\{rA+\sqrt A(\sqrt U+D+O)+U+D^2+O^2\}. \tag{51}
 \end{split}
\]
这里第二个绝对值内的最后一项是 $b\,|H|^2$。散度式是本证明中使用不同标架的主要原因。写 $S=M^{\rm tf},\ T=N^{\rm tf}$。从 H 稿的角结构式取差，有


在 (51) 及以下，把 $O$ 扩为 $O+|\Delta\beta|/r$，仍满足 (48)，见 (49)。用 $\mathcal D$ 表无迹对称梯度，$\mathcal P=\sqrt U+D+O$。具体的差式为
\[
\begin{array}{rl}
 D_n S=&-(b+Y/2)S-XT/2-\mathcal D Z-(Z\otimes Z)^{\rm tf}+e_1,\\
 n(m)=&-bm-\operatorname{tr}(MN)+2|Z|^2-\operatorname{div}Z+e_2,\\
 D_L Z=&\operatorname{div} M-dm-XZ-BZ+e_3,\\
 D_L T=&-XT/2-YS/2+\mathcal D H-(H\otimes H)^{\rm tf}+e_4,\\
 L(p)=&-\operatorname{tr}(MN)+2|H|^2+\operatorname{div}H+e_5,\\
 D_n H=&-\operatorname{div} N+dp-YH-PH+e_6.
\end{array}
\]
满足
\[
 |e_1|+|e_2|+|e_4|+|e_5|\le C(r\sqrt A+\mathcal P),\qquad
 |e_3|\le C(\sqrt A+\mathcal P),\qquad
 |e_6|\le Cr(\sqrt A+\mathcal P).
\]
说明各阶。对任意光滑参照量，角导数与搬入的差至多 $C(D+O)$，这是在对应标架中分别对分量及联络矩阵求差。对 $\bar P$ 还带 $r$。$D_L$ 对 $l$ 标架差无余项，$D_n$ 对 $n$ 标架差仅多 $\Delta\beta$ 乘参照分量的角导数。故 $e_6$ 中这一项用扩充后的 $rO$。这里没有把两个标架认作同一标架。


三次项所需的精确部分来自
\[
 n(X)=-Lb-bX-\operatorname{tr}(BP)+2\zeta\cdot\eta-\operatorname{div}\zeta,\quad
 L(Y)=-Lb-\operatorname{tr}(BP)+2\zeta\cdot\eta+
              |\zeta|^2-|\eta|^2+\operatorname{div}\eta .
\]
$Lb-\bar L\bar b=L(\Delta\beta\cdot\sigma)$，故为 $O(\sqrt U+D)$。这里用了 $a=\bar a$。$|Z-H|\le CD$ 及参照张量在两标架中相互相差 $O(D)$，使挠率二次项减去所列同一变量的二次项与参照项后，至多 $C(\sqrt U+D)$。两个第二基本形式的乘积按 $B=M+[\bar B]_n,\ P=N+[\bar P]_l$ 展开，留下的交叉项至多 $C(|N|+r|M|+rD)$。在 $e_3,e_6$ 用 $L\zeta+X\zeta=\operatorname{div}B-dX+B\sigma$ 及 $\mathcal L_n\eta+Y\zeta=-\operatorname{div}P+dY$（$\mathcal L_n$ 在此取屏幕部分）。$\sigma$ 有界，故替换 $\zeta$ 与 $\eta$ 的差也只有上述误差。


将 $\mu=|S|^2-m^2/2,\rho=|T|^2-p^2/2$ 代入。第一式的角梯度项为 $-2(M-mI):\nabla Z$，与角流散度相消，余下的 $2(\operatorname{div}M-dm)\cdot Z$ 代入 $D_L Z$ 式。二次挠率乘 $M,m$ 的项合计
\[
 -2M(Z,Z)-m|Z|^2+2B(Z,Z)+X|Z|^2 ,
\]
只有有界参照系数留下。剪切交叉部分为 $-(X-m)S:T-(Y-p)m^2/2$。第二式同样计算，交换 $(M,m,Z)$ 与 $(N,p,H)$，角项符号相反，留下系数为 $O(r)$ 的挠率二次项和 $O(r^2 A)$ 的交叉项。$\operatorname{div}_g n=b+Y,\operatorname{div}_g L=X$，角向时空散度与角散度的差为 $\sigma$ 收缩，故有 (51)。注意第二个时空散度中 $b|H|^2$ 移到左边，$L$ 是仿射的。

取 $J=J_1-J_2/(\kappa r)$，则
\[
 \begin{split}
 J^r&=-\kappa r\mu-\rho/(\kappa a r)-|Z|^2/a-|H|^2,\\
 \operatorname{div}_g J&=-b\mu+\rho/(\kappa a r^2)
   +(b+\kappa)|H|^2/(\kappa r)+\operatorname{Err},
 \end{split}
\]
其中误差有 (51) 右边的界。



$b+\kappa=O(r)$，且 $|J^x|\le C(r^\delta+r^{1/2})(A+U/r)$。乘上 $w$，取 $c_0$ 足够小，令 $\mathcal T=m^2+p^2/r^2$。对任意小 $\epsilon>0$ 有
\[
 \operatorname{div}_g(wJ)\ge
 w\{c(1+\lambda r^\alpha)A+c\lambda r^{\alpha-1} U
     -C(1+\lambda r^\alpha)\mathcal T
     -(\epsilon+Cr)A-C_\epsilon(U+D^2+O^2)\}.
\]
在应用 (48) 时须保留 $O$ 的更精细界。具体由 (47) 及 8.4 的证明，
\[
 \|O\|_w\le C\|\sqrt U\|_w+C\|D\|_w+
             C r_0^{1/2}\|\sqrt A\|_w+C e^{-c_1\lambda}.
\]
确实不带径向积分的项只有挠率和角度量的差，新增的 $|\Delta\beta|/r$ 也由 $\sqrt U+D$ 的 Hardy 控制，不含 $M,N$。其余项至少带 $T$ 或 $T(|B|\,\cdot),T_n(|P|\,\cdot/r)$，后两者有 $\sqrt{r_0}$ 因子，反拉微分差有 $r_0^{1-\alpha}$ 因子。由此依次取 $\epsilon$ 小，$r_0$ 小，再取 $\lambda$ 大即可吸收所有负项。


最后作 8.4 约定的角截断并积分。上端及角截断项为指数小量，后者可积，因为 $\int A<\infty$，$U$ 在 $dr/R$ 平均有界，故 $r^{\min(\delta,1/2)-1}U$ 可积。下端沿一列 $r\downarrow0$ 有 $\int |J^r|\to0$。这是由 (46)、$\int A<\infty$ 和两个标架逐层趋向 $e_0$ 于 $L^2$ 得到；对 $e_n$ 用 $D F_{r,0}\to I$ 的 8.3 论证。在截断层积分再取极限即可，毋需预先假定所有带奇权误差可积。故
\[
 \int_{\rm inner} w(A+U)\,dr\,dv\,dx\le C e^{-c_2\lambda}.
\]
由 (48) 对 $D$ 也成立。取 $r^\alpha+c_0|x-x_*|<c_2/2$ 再令 $\lambda\to\infty$，得 $g=\bar g$。$\square$

**结果的边界。** 在相同光滑 lapse 下，L8 对参照张量的各向异性或旋转没有限制。它不要求 L7 的好层。H 席处理的是若干不必把 lapse 给成参照函数的曲率类。这两个结果不能直接互相包含。L8 未对一般可变 lapse 证明同样结论。关键断点在 $Lb-\bar L\bar b$ 乘 $m,p/r$ 的项，包含一个混合二阶导数。另有一般 $W^{1,2}$ 图卡到双零管的问题。


## 9. 可变 lapse 的比较

### 9.1 放宽条件

**命题 L9（候选）。** L8 中去掉 $a=\bar a$，代之以
\[
 |\partial_r\log a|+|L b|\le C . \tag{52}
\]
其余假设不变。则仍有 $g=\bar g$ 于小内管。

关键是借用 H 席 (16) 的两条角曲率密度输运式，分别对付两个迹的相反方向导数。不能把 $Lb-\bar L\bar b$ 按有界误差直接乘一个相对迹后吸收，因后者在一般光滑参照解处有线性部分。以下所有内积、积分用显式 $Q$ 时指 $dr\,dv\,dx$；纯估计允许等价密度。沿用第 8 节符号，另置
\[
 \chi=\log(a/\bar a),\quad t=n\chi,\quad u=\partial_r\chi,\quad
 \Lambda=\lambda r^\alpha,\quad W=1+\Lambda,\quad
 \pi=Y/(ar)-\bar Y/(\bar a r).
\]
由 (52)，$b$ 有连续迹，该迹为 $-\kappa$，因沿 $n$ 的固定短弧积分 $n\log a=b+\kappa$，用 $a_0=1$ 及 $\beta\to0$ 即得。故
\[
 |\chi|+|t|\le Cr,\quad |u|+|\partial_r t|\le C(1+|\partial_r\beta|\,r)
\]
（$u$ 本身一致有界）。后一式用 $b-\bar b=t+\Delta\beta\cdot\bar\sigma$ 及 $|\bar\sigma|\le Cr$。第 8 节的 $D$ 中加上 $|\chi|$ 时会明示。取 $0<\alpha<\min(\delta,1/2)$。


以下记
\[
 \mathcal I=\int w\{WA+(\Lambda/r)U\},\qquad
 \mathcal C=\int w W^3\chi^2/r .
\]
皆附同一内截断。写 $o_*(\mathcal I+\mathcal C)$ 指绝对值可估为任意预设 $\epsilon(\mathcal I+\mathcal C)+C_\epsilon e^{-c_*\lambda}$，先取 $r_0$ 小后取 $\lambda$ 大。$O_*(\mathcal I+\mathcal C)$ 同理但有常系数。截断约定同 8.4，$c_*>0$ 可在有限次估计后减小。所有带 $\lambda$ 的多项式乘外环指数均可计入。$U$ 的平均界来自 (46)，故 $\mathcal I$ 有限；若需先证明带标架的 $U$ 的加权可积性，$D$ 有界、$Z,H$ 与坐标差最多差 $CD$ 已足够。

### 9.2 量级和两种曲率表示

(45)(46) 保持。H5 仍适用；$\zeta$ 的分布平均迹按 (46) 同法取得，$\eta$ 用 $\sigma=d_x\log a$ 在分布中趋零，强迹则单独积分
$\partial_r(QY)=aQ(K+\operatorname{div}\eta-|\eta|^2)$
**先除以 $a$** 再测角截断。左边分部，端点用 $QY/(ar)$ 的弱迹，$\partial_r a$ 有界。右边按 (46) 取极限即可。两标架 (47) 不变，有
\[
 |d_x\chi|\le C(\sqrt U+D),\quad |\partial_r\Delta\beta|\le C(\sqrt U+D+|\chi|).
\]


设
\[
 \mathcal R=\sqrt U+D+O+|\chi|+|\Delta\beta|/r,\quad
 \mathcal D=\sqrt U+D+|\chi|,\quad K_\lambda=\Lambda/r .
\]
$O$ 在此只计两个角联络差。重复 (48)(49)，有
\[
 \begin{split}
 \int w W(\mathcal R^2+m^2+\pi^2)&=o_*(\mathcal I+\mathcal C),\\
 \int w K_\lambda (m^2+\pi^2)&=O_*(\mathcal I+\mathcal C),\\
 \int w W(|d_x\chi|^2+\lambda^2\chi^2)&=o_*(\mathcal I+\mathcal C). \tag{53}
 \end{split}
\]
解释权与系数。$W$ 过积分号的比至多 $1+\lambda(r^\alpha-s^\alpha)$，可由 (49) 指数差的一部分支付。沿线 $\int_s^{r_0} K_\lambda e^{-c\lambda(r^\alpha-s^\alpha)}dr\le C$，所以平方界若是 $T(|f|^2)$ 便给第二式。$\Delta\beta/r$ 用 Hardy。$e_l$ 的积分多 $|\chi|$，$e_n$ 的估计原样。帧联络式中只需 $|\sigma-\bar\sigma|\le C(\sqrt U+D)$，含 $\sigma$ 的乘积按完整 $B,P$ 沿线平方可积来估。迹式改用 $\pi$，有
\[
 m^2+\pi^2\le C(T_l+T_n)(A+\chi^2+|\Delta\beta/r|^2).
\]
故上述各式成立。最后一项用 $\lambda^2r/W^2\le r^{1-2\alpha}$。


以下分布式中散度相对于 $dx$。第一是
\[
 Q\,\partial_r t=\operatorname{div}_x V+f,\quad
 |V|\le C\mathcal R,\quad
 |f|\le C\{\mathcal R+r\sqrt A+r A+U+\sqrt U\,\mathcal R\}. \tag{54}
\]
由 $Lb=-K+|\zeta|^2+2\zeta\cdot\eta+XY-\operatorname{tr}(BP)$ 取差，$QK-\bar Q\bar K$ 是两个径向角联络之差的外微分。乘 $a$ 的误差为 $O((1+\sqrt U)O)$。其余项直接展开，包括 $L(\Delta\beta\cdot\bar\sigma)$。若改写成 $\partial_r(Qt)$，吸收光滑系数乘 $Qt$ 后，余项增加 $C r(|m|+|\chi|)$，因 $|t|\le Cr$，$|m|\le C\sqrt A$。

另有
\[
 \Delta[Q(K-\operatorname{div}_\gamma\zeta)]=\operatorname{div}_x G_1,\qquad
 \Delta[Q(K+\operatorname{div}_\gamma\eta)]=\operatorname{div}_x G_2,\quad
 \int w K_\lambda (|G_1|^2+|G_2|^2)=o_*(\mathcal I+\mathcal C). \tag{55}
\]
$\Delta$ 为相同坐标中实量减参照量。第一式由 (47) 的径向积分，或 H 稿 (16)。按差逐项估，积分内至多
$C\{(1+|B|)\mathcal D+\sqrt A\}$。


第二式为 (47) 沿 $n$ 积分的两条一形式之差再取外微分，初端为同一光滑一形式。差的积分内是
$C\{(1+|P|/s)\mathcal D+\sqrt A\}$
及两种流的位移、微分差。初端项也由流差控制。为说明 $K_\lambda$ 权，$T(\sqrt A)$ 平方至多 $r T(A)$，而 $T_l(|B|\mathcal D)^2+T_n(|P|\mathcal D/s)^2$ 由 (45) 至多 $C(T_l+T_n)(\mathcal D^2)$；代入 (53) 的换序估计即可。对 8.4 中的 $D_x V_{\rm flow}$ 重复 (50) 以 $wK_\lambda$ 为权。角分部多出的 $\lambda V_{\rm flow}$ 用
\[
 \int w K_\lambda\lambda^2 (Tf)^2
 \le C r_0^{1-2\alpha}\int w W f^2,\qquad
 \|W Tf/r\|_{wW}\le C\|f\|_{wW}.
\]
后式来自 Hardy 和 $\lambda r^{\alpha-1}e^{-\lambda(r^\alpha-s^\alpha)/4}$ 的 Schur 界，前式随即。固定 $s$ 的 $\Delta\gamma(s,F)$ 项平方范数至多 $Cs\int w(A+\mathcal D^2)$，因 $K_\lambda$ 的带权积分有界。故流的微分差包括 $s=0$ 亦有 $o_*$ 的平方范数。这样证完 (55)。这里对参照光滑项在两个不同映射上取值之差只需一阶 Lipschitz。


### 9.3 lapse 的低阶差

证明
\[
 \mathcal C=o_*(\mathcal I+\mathcal C). \tag{56}
\]
将 (54) 写成 $\partial_r(Qt)$ 的式子后，自零积分，用光滑参照积分因子。再用密度输运
\[
 (\partial_v+\operatorname{div}_x(\beta\,\cdot)-\kappa r\partial_r)(Q\chi)
       =Q t+QY\chi .
\]
从零向内反拉至深度 $r$，测试 $w W^3\chi/r$，即得左端等价于 $\mathcal C$。$QY\chi$ 项只有一次积分，$|Y|\le Cr$，由 (49) 的加权 Hardy 版，在 $\mathcal C$ 范数内算子范数 $O(r_0)$。具体在沿流的 $L^2(dr/r)$ 上有核 $1_{s<r}s$，$W$ 比值照旧吸收，换元雅可比有界。

其余项是从深度 $s$ 至 $r$ 的反拉及 $s$ 以内的普通径向积分，合成核对深度 $y<s<r$ 为 $ds\,dy/s$。$V$ 项角分部只需反流的一阶微分，不需反流雅可比的导数，因为输运的是密度。测试函数的角导数可用
$C w W^3(\mathcal D+\lambda|\chi|)/r$
控制。对线性项的算子估计是
\[
 \left\|\frac{W^2}{r}\int_0^r\frac{ds}s\int_0^s |f(y,F_{r,s})|dy\right\|_{wW}
     \le C\|f\|_{wW} . \tag{57}
\]
这是两次 $WT/r$ 的界，中层的 $W(r)/W(s)$ 比值由指数差吸收，角及 $v$ 映射有界换元。由 (53) 和 (57)，$V$ 及 $f$ 的线性部分贡献均为 $o_*$。


对二次部分用 $|\chi(r)|\le Cr$。换序、换元后在深度 $y$ 所付的因子除去 $w(y)$ 后至多
\[
 C\!\int_y^{r_0}\! e^{-c\lambda(r^\alpha-y^\alpha)} W(r)^3\log(r/y)\,dr
 \le C y W(y)+C r_0(1+\log(r_0/y)).
\]
在 $r<2y$ 用 $\log(r/y)\le(r-y)/y$，其余处吸收 $W^3$。对 $y A,U,\sqrt U\,\mathcal R$ 均够用，对数由 $y$ 或 $K_\lambda^{1/2}$ 支付。故 (56) 成立。

### 9.4 含混合导数的两项

下文可由 (56) 将误差写为 $o_*(\mathcal I)$。令 $\mu,\rho,J_i$ 如前，改取
$J=J_1-J_2/(\kappa ar)$。
现在 (51) 左侧先组合再估计。除 8.5 已有的可吸收项外，散度乘 $w\,d{\rm vol}_g$ 在积分中只需另计三类：
\[
 \begin{split}
 &\int wQ\,m\,\partial_r t,\qquad
 \int wQ\,\pi\,\partial_r t,\\
 &\int w Q\,t\, (\bar S:M) . \tag{58}
 \end{split}
\]
此处及以下各类允许乘固定光滑系数；$\bar S$ 表任意光滑参照二张量以 $n$ 标架搬入后的值，可含恒等张量。


核对这张表。在 8.5 中 $Y=O(r), X=O(1)$，$D_L$ 比较参照 $P$ 时增加 $O(|\chi|)$，$D_L$ 比较 $\zeta$ 同样。$D_n S$ 与 $n(m)$ 的系数 $b-\bar b$ 多 $t$，与 $M$ 形成第三项。$Lb-\bar L\bar b=a^{-1}\partial_r t+O(\mathcal R)$ 仅在两个迹式中，故第一、二项出现。$p/(ar)$ 换成 $\pi$ 的差是光滑函数乘 $e^{-\chi}-1$，乘 $\partial_r t$ 可用 (54) 分部得 $o_*$，因为其角导小于 $C(\mathcal D+|\chi|)$。对平滑系数换成 $a$ 的乘法亦可，导数多 $O(1+\sqrt U)$，$\chi=O(r)$。在第三项将 $a$ 的因子换成 $\bar a$ 时误差为 $O(|M||\chi|)$。

其余三次项须留意 $\sigma$ 不再有界。$D_L Z$ 的 $B\sigma$ 中 $M\sigma$ 在角散度的 $2M(Z,\sigma)$ 中精确抵消，余下的 $m Z\cdot\sigma$ 用 $|m|\le C$ 及参照差控制。$J_2$ 的角通量因 $1/a$ 权恰消掉时空和角散度之差。$D_n H$ 的 $-Y(\zeta-\eta)$ 中与参照相减的误差至多 $C(|p|+r(\sqrt U+D))$。迹式中 $\zeta,\eta$ 有不同的二次项，与所列 $2|Z|^2$ 或 $2|H|^2$ 相比，多出的 $\lesssim U+D^2$ 仅乘 $m,p/r$，两者有界。新权求导中 $n\log a=b+\kappa$ 抵消 $b$ 项，$|\partial_r\log a|$ 只添 $O(rA)$。


**第三类。** 写 $t=n\chi$，沿 $n$ 分部。$n\log w=O(\Lambda)$，$D_n[\bar S]_n$ 有界，故除 $D_n M$ 外的项只需 $\int wW |\chi|\sqrt A$。$D_n M$ 的差方程中的角散度、角对称梯度项分部以后由
\[
 C\int w(\mathcal D+\lambda|\chi|+|\chi|(1+O+\sqrt U))\sqrt U
\]
控制，这里的 $O$ 为 9.2 的角联络差。$\chi\partial_r t$ 仍用 (54)（只有迹部分，参照迹是光滑标量）。线性、二次代数项由 (53)(56) 直接控制，包括 $|\chi|rA$。若出现纯 $\chi t$ 乘参照收缩，参照收缩在相同标架是光滑标量，$2\chi t=n(\chi^2)$ 再分部。故第三类是 $o_*(\mathcal I)$。对相反方向还要用
\[
 \int wQ\,u\, [\bar S]_l:N=o_*(\mathcal I) \tag{59}
\]
（此处 $\bar S$ 表任意光滑参照张量）。用 $u=\partial_r\chi$ 分部，权导数只给 $\Lambda|\chi||N|/r$，$D_L N$ 同上，含 $\partial_r t$ 的项仍乘 $\chi$。证法也允许 (59) 多乘光滑的 $a,\bar a$ 的函数，因 $\partial_r a$ 有界。这里“光滑”描述的是乘子关于自变量的依赖。


**第一类。** 先沿 $r$ 分部。$\partial_r m=-a|M|^2-2a[\bar B]_n:M-(a-\bar a)|\bar B|^2$，$\partial_r Q=aXQ$。用 $|t|\le Cr$、第三类及 $\chi t$ 的处理。只剩权导数所给
$\int wK_\lambda Q m t$。把 $t=n\chi$ 沿 $n$ 分部。打在权上的项由
\[
 C\int w W K_\lambda |\chi|\,|m|
 \le C\mathcal C^{1/2}\left(\int w K_\lambda m^2\right)^{1/2}=o_*(\mathcal I).
\]
用交叉聚焦式和 (55)，
\[
 Q n(m)=\operatorname{div} G_1-Q\bar X t+
 O\big(|m|+r\sqrt A+\mathcal D+U\big).
\]
角分部后需 $\int w K_\lambda(\mathcal D+\lambda|\chi|)|G_1|$。其中 $\sqrt U$ 项用 (55)，$D$ 项同样，因 $\int w K_\lambda D^2=o_*(\mathcal I)$，证明和 (55) 的流微分差完全相同。$\bar X\chi t$ 用 $n(\chi^2)$ 及 (56)，$U$ 项用 $|\chi|\le Cr$，其余由 (53)。$\lambda|\chi|$ 的项需保留以下角权尺度。


**增强的角权。** 开始时取 $\alpha<1/4$ 即可。要估计
$\int w K_\lambda\lambda|\chi|(|G_1|+|G_2|+D)$，由 (56) 和 Cauchy 只需
\[
 \int w H_\lambda (|G_1|^2+|G_2|^2+D^2)=O_*(\mathcal I),\qquad
 H_\lambda=\lambda^2\Lambda^2/(r W^3). \tag{60}
\]
使用下列三点重做 (55) 的换序估计。
1. $\int_s^{r_0} H_\lambda(r)e^{-c(\Lambda(r)-\Lambda(s))}dr\le C\lambda^2/W(s)^2$，代 $\Lambda(r)$ 即得。因此 $T_l(|B|\mathcal D)^2,T_n(|P|\mathcal D/r)^2$ 的代价至多 $C\int w(\lambda/W)^2\mathcal D^2$。$U,\chi^2$ 部分分别由 $(\lambda/W)^2\le C K_\lambda$ 及 (56) 支付。$D^2$ 部分可用 $(\lambda/W)^2\le C K_\lambda$ 及上面的 $D$ 估计。
2. $H_\lambda (r/W)^2\le C r^{1-2\alpha}$，$\lambda^2 H_\lambda (r/W)^2\le C r^{1-4\alpha}W$。由带权 Hardy，$Tf$ 及 $\lambda Tf$ 在 (60) 的权下均由 $\int w W f^2$ 控制。这处理初末映射位移及角分部的权导数。


3. 固定 $s$ 的 $(\Delta\gamma)(s,F)$ 项在这一权下的平方积分至多 $C s\lambda^2/W(s)^2$ 乘 $\int w(A+\mathcal D^2)$，前因子有界。重用 (50) 及等温坐标分部，因新权只依赖深度，$D_xV_{\rm flow}$ 的相同范数于是有界，积分余项如前吸收。由此完成 (60)。

**第二类。** 用
\[
 \partial_r t=(n-\kappa)u+\partial_r\beta\cdot d_x\chi .
\]
最后一项配 $\pi$ 可控，因 $|\pi|\le C$，$|\partial_r\beta|\le C(1+\sqrt U)$，线性部分对 $\pi$ 用 (53)。用 $Q$ 密度沿 $n$ 分部，$\operatorname{div}_{Q} n=Y-\kappa$，故恰好消去 $-\kappa u$。这里第二类的乘子由 $J_2$ 的迹项产生，实际只有常数倍（一般光滑乘子若有非零纯 $v$ 导数，下述消去不会直接发生；(58) 关于任意乘子的约定对第二类须限于其 $n$ 导数为 $O(r)+O(|\Delta\beta|)$ 的情形）。余下是 $u$ 乘 $Y\pi+n\pi$ 及权导数项。

$Y\pi u$ 可先用 $u=\partial_r\chi$ 分部。更直接可将 $Y$ 分为平滑 $\bar Y$ 及 $p$，后者乘有界 $u$ 及 $\pi$ 直接可估。$n\pi$ 由 Raychaudhuri 式。精确地
\[
 n\pi=-|P|^2/(ar)+|\bar P|^2/(\bar a r)
       -\Delta\beta\cdot d_x(\bar Y/(\bar a r)).
\]


$|N|^2/r$ 乘有界 $u$ 直接可估，线性交叉项正是 (59)。$\bar Y\pi$ 同样写成光滑系数乘 $p$ 及 $O(r\chi)$，其中 $u\chi$ 的标量乘子是 $\chi$ 的光滑函数，取关于 $\chi$ 的二阶消失原函数后沿 $r$ 分部即可。$\Delta\beta$ 项配 $u$，沿 $r$ 分部后用 $\partial_r\Delta\beta$ 和 $\Delta\beta/r$ 的估计。

权导数 $(n\log w)u\pi$ 的系数为 $\kappa\alpha\Lambda-\lambda\beta\cdot d_x(c_0|x-x_*|)$。$\Delta\beta$ 部分用有界 $u$ 及 $\lambda r\le C W$；其余系数 $A_1$ 满足 $|A_1|\le C\Lambda,\ |\partial_r A_1|\le C K_\lambda$。作角分部时可在一开始把空间权中的距离换成光滑的平方距离，故还有 $|d_x A_1|\le C\Lambda$。沿 $r$ 分部后，需控制
\[
 \int w Q\,A_1\chi\,\partial_r\pi,\quad
 \int w Q\,O(W K_\lambda)|\chi\pi|.
\]
后者同第一类的 $m$ 项。对前者用
$\partial_r(QY)=aQ(K+\operatorname{div}_\gamma\eta-|\eta|^2)$ 及 (55)。得
\[
 Q\,\partial_r\pi
  =r^{-1}\{\operatorname{div}_x G_2+
   O(|\pi|+\mathcal D+U+r\sqrt A)\}
      -Q\,u\,\bar Y/(\bar a r).
\]


这里 $u\pi$ 可并入 $O(|\pi|)$，因 $u$ 有界。角分部同第一类，使用 (55)(60)。最后的 $\chi u$ 用 $\partial_r(\chi^2)/2$，当中 $\partial_r Q$ 只给有界系数。所有深度分部的下端项皆趋零，由 $\chi,t=O(r)$、$N$ 在 $dr/r^2$ 平方可积、$u,m,\pi$ 有界及 (46) 取公共子列。$n$ 分部还有端通量因子 $r$。上端和角截断仍为指数小量。

综上 (58) 的实际三项为 $o_*(\mathcal I)$。和 8.5 相同，主项给
\[
 \int w\{c W A+c(\Lambda/r) U
       -C W(m^2+\pi^2+\chi^2)\},
\]
这里 $1/a$ 权还产生 $O(rA)$。由 (53)(56) 及误差估计吸收得到 $\mathcal I\le C e^{-c_*\lambda}$，令 $\lambda\to\infty$ 得结论。$\square$

**依赖。** 两个角曲率密度沿相反方向的输运是 R1-H §10 的关键输入。在我写 9.4 的过程中，H 席给出另一组合积分法，可直接消去 (58) 的某些项，可能容许进一步降低 lapse 正则性；上面的推导保留 (52)，未据此删除条件。需注意 (60) 的角权，不可只用 (55)。
