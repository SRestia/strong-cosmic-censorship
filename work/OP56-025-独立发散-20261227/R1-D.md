# R1-D　真空中的零层间距与坐标退化

UTC 2026-12-27 13:03:13 接席，研究时限以 13:31:45 为准。原题取 [Dafermos–Luk 猜想 3](https://arxiv.org/pdf/1710.01722#page=21) 及本项目 [X 和 Baire 量词](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)。本稿只在物理侧用真空。没有假定所有连续且联络局部平方可积的图都能改成高斯零图。

## 1　两图都满足门槛仍可能压掉一整族端点

先给**非真空**检验，说明下面使用内侧方程的理由。在 $U<0$ 的整个半空间取
\[
   \widetilde g=-2dU\,dV+2F\,dU^2+|dy|^2,\qquad
   F=a\frac VU\,\chi\left(\frac V{(-U)^a}\right)\zeta(U).
\]
$a>1$，$\chi$ 光滑紧支且在 $[-2,2]$ 为一，$\zeta$ 光滑紧支于零的充分小邻域且近零为一。延拓面 $U=0$ 以及外侧取 $F=0$。令 $s=-U$，则 $|F|\lesssim s^{a-1}$，$|\partial_V F|\lesssim s^{-1}$，$|\partial_U F|\lesssim s^{a-2}$，支撑宽度 $O(s^a)$。故确为 $C^0\cap W^{1,2}_{\rm loc}$。取 $U+V$ 增大为未来，缩小支撑便有窄于某个固定平直宽锥的因果锥；$U$ 沿未来因果曲线非减，任一内区因果菱形都夹在两个负的 $U$ 水平之间且坐标有界。内区闭菱形紧，得到整体双曲性。

在 $|v|<1$ 及足够小的 $s$，取
\[
      u=-s^{a+1}/(a+1),\qquad V=s^a v.
\]
拉回恰为 $-2du\,dv+|dy|^2$。沿此开片可粘一张有 $u=0$ 的平直延拓图，交集取其完整 $u<0$ 部。趋 $u=0$ 时在原流形内无极限，故粘合 Hausdorff。两张真实延拓图间，整个 $u=0,\,|v|<1$ 的三维正测片在前图压至 $U=V=0$ 的二维集。快度因子至少 $c\,s^{-a}$，沿原图横穿 $u=0$ 的任意一致类时直线都非平方可积。这里压缩段本身平直，阻断真空的是 $\chi$ 过渡带中的 $\partial_V^2F$。这也解释了为什么只在被压缩的细管内读真空还不够。此例不属于原题的反例。

## 2　仿射零图中任意无时序层的对数厚度

令内侧真空图为
\[
   g=2\,dr\,dv+H\,dv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^B dv),
   \qquad 0<r<r_*,\quad H(0)=b(0)=0.                         \tag{1}
\]
取 $v$ 递增的定向。图在内部光滑，至 $r=0$ 连续非退化且 $W^{1,2}$。令 $\mu=\sqrt{\det q},\ m=\log\mu,\ \ell=m_r$，
\[
 L=\partial_v-b^A\partial_A-\tfrac12H\partial_r,\quad
 \theta=Lm-\partial_A b^A,\quad W=H_r-2\theta-\partial_A b^A.
\]
所有 $\partial_A b^A$ 是坐标散度。按 [主攻 R7-L (3)–(4)](../OP56-025-GPT标准轮-20261227/R7-L.md) 的内区恒等式，$U=q^{-1}\partial_rq/2$，$B$ 表示 $L$ 的屏幕二基形，$\omega=q\,b_r/2$，有
\[
   \partial_rW=\partial_A m\,\partial_r b^A-4|\omega|^2
                          +2\operatorname{tr}(UB).
\]
这里只用了 $\operatorname{Ric}_{rL}=0$。因此在任一较小的固定盒中
\[
 E(v,y)=1+\sup_{0<r<r_0}|W(r,v,y)|
                +\int_0^{r_0}|\partial g(r,v,y)|^2\,dr\in L^1_{v,y},
 \qquad |b(r)|^2\le CrE.                                      \tag{2}
\]
最后的常数允许取决于连续度量与逆的界。对 $\sup$ 项，从任意固定内层沿 $r$ 积分即可。这里不要求无膨胀或无剪切。

**命题 1。** 设 $0<R(v,y)<r_0$ 局部 Lipschitz，图 $r=R$ 的诱导形式几乎处处非负。令
\[
     T(v,y)=\int_0^R\mu\,dr,\qquad P(v,y)=\int_0^R\mu b\,dr .
\]
则有
\[
    \partial_v\log T-\tfrac12\partial_A(P^A/T)
            \ \ge\ c\,|d_yR|^2/R-C E,\qquad
           |P/T|\le C\sqrt{R E}.                           \tag{3}
\]
可取欧氏角范数。若图是无时序边界，切平面非负由可微点处禁止严格类时弦得到。结论不需要图为零图，也不要求存在生成元。

证明。诱导形式的 Schur 补给
\[
 R_v\ge b(R)\cdot d_yR+\tfrac12|d_yR|^2_{q(R)}-H(R)/2.
\]
恒等式
\[
 \partial_r(\mu H/2)=\partial_v\mu
          -\mu b\cdot d_y m-\tfrac12\mu\,\partial_A b^A+\tfrac12\mu W
\]
积分后，变动上限项的系数恰为一半：
\[
 \partial_v T-\tfrac12\partial_A P^A
 \ge \tfrac12\mu(R)(|d_yR|^2_{q(R)}+b(R)\cdot d_yR)
                  +\tfrac12\int_0^R\mu(b\cdot d_y m-W)\,dr .
\]
(2) 和 Cauchy 不等式将右端下界估为 $c|d_yR|^2-CRE$。又 $T\asymp R$，
$|d_yT|\le C(|d_yR|+\sqrt{RE})$，$|P|\le C R\sqrt{RE}$。除以 $T$ 后把散度移到比上，乘积项代价至多 $\epsilon |d_yR|^2/R+C_\epsilon E$，吸收即可。全程可以先截去 $r=0$ 附近一条带再取极限；或在 (2) 成立的直线上用绝对连续性，变动上限在物理光滑开区，故各式按弱导数成立。证毕。

**推论 2。** 取固定 $v_1$ 和角内紧盘 $D$。若 $0<R<r_0$ 在 $v_1\le v<v_2$ 成立且 $v_2$ 位于允许取 (2) 的闭盒内，则
\[
 \sup_{v_1\le v<v_2}\int_D\log(r_0/R(v,y))\,dy
       +\int_{v_1}^{v_2}\int_D |d_yR|^2/R\,dy\,dv<\infty.       \tag{4}
\]
在稍大角盘用非负紧支测试积分 (3) 即得，通量由 (2) 有限。尤其若 $R(v,y)\to0$ 在一块正面积角集上成立，Fatou 给矛盾。初层对数积分有共同上界时 (4) 对一族图一致。若把 $R$ 换成连续非负 Lipschitz 函数且不等式在 $R>0$ 上成立，在 $\log(T+\delta)$ 上重复证明，右端改 $c|d_yR|^2/(R+\delta)-CE$，$T=P=0$ 集上梯度几乎处处为零。故在初层对数可积的条件下同样不能向前形成正面积零集。

## 3　不需要仿射规

取坐标 $(t,x)$，$x$ 三维，$t$ 向过去增大，$\partial_t$ 一致类时。先设零顶图已压平为 $t=0$，内区 $0<t<t_*$ 光滑真空，至顶图 $C^0\cap W^{1,2}$。以下推导也给下一节的未压平版本。令
\[
 r=t,\quad a=g^{tt},\quad b^i=g^{ti},\quad \mu=\sqrt{|\det g|},
 \quad m=\log\mu,\quad Z^i=\mu_0 b^i_0,
\]
下标 $0$ 取顶迹。$a_0=0$，$g^{ij}$ 一致正定。所有系数在较小闭盒有统一界，$E(x)=1+\int_0^{r_*}|\partial g|^2dr\in L^1$。定义
\[
 Q=\mu\big(\tfrac12 a_r+a m_r+b^i\partial_i m\big),\qquad
 J^i=\mu g^{t\beta}\Gamma^i_{t\beta}.
\]
则
\[
 \partial_r Q=\partial_i J^i+O(|\partial g|^2).                 \tag{5}
\]
事实上 $\operatorname{Ric}_{t\beta}=\partial_\alpha\Gamma^\alpha_{t\beta}
   -\partial_t\partial_\beta m+O(|\partial g|^2)$，乘以 $\mu g^{t\beta}$，用 $g^{t\beta}\Gamma^t_{t\beta}=-a_r/2$ 即得。

取一个固定内层 $r_*>0$，$F(r,x)=\int_{r_*}^r J(s,x)\,ds$，横线表示 $[0,R(x)]$ 均值。$0<R<r_*$ 局部 Lipschitz，$r=R$ 无时序。于是
\[
 a_R-2 b_R\cdot dR+g_R^{ij}R_iR_j\le0,\qquad
 \bar Q=\operatorname{div}\bar F+O(E+\sqrt{E/R}\,|dR|).        \tag{6}
\]
第二式按分布理解。从 (5) 先积至 $r=\lambda R(x)$，$\lambda\in(0,1]$，则 $\partial_i F^i$ 在变上限下多出 $-\lambda J^i(\lambda R)R_i$，再按 $\lambda$ 平均给上述代价。$\bar F$ 被 $C\sqrt E$ 控制。逐 $x$ 的竖线绝对连续性给
\[
 \bar Q=\mu_0\,\frac{a_R}{2R}+Z\cdot d\bar m+
                  O(E+\sqrt{E/R}\,|dR|).
\]
这里 $a(0)=0$，每个替换系数的代价均用 $|g_r-g_0|\le C\sqrt{rE}$。$d\bar m$ 的上限误差同 (6)。把第一式的 $b_R$ 换成 $b_0$ 亦只付同样的误差。因此
\[
 Z\cdot d(\log R+\bar m)
       \ \ge\ \operatorname{div}\bar F+c|dR|^2/R-C E.         \tag{7}
\]
本节不要求无源。特别在 $\operatorname{div}Z=0$ 时，(7) 可用固定非负测试积分，把左侧改为 $-\int (\log R)Z\cdot d\phi$，损失只需 $C\|d\phi\|_1$。不需要任何候选零流的参数化。

## 4　Lipschitz 无源零图上全部保留

下面 $t$ 仍向过去，真实物理侧 $t>f(x)$。仅令 $f$ Lipschitz，顶图几乎处处零，令 $p_i=f_i,\ n=dt-p_i dx^i,\ r=t-f(x)$。不在变换后坐标中假设 $W^{1,2}$。$g,\mu,m,\Gamma$ 全为原光滑图卡中的系数，代入 $(f(x)+r,x)$ 取值。$g^{ij}$ 仍为原坐标逆的空间块，$a=g^{\alpha\beta}n_\alpha n_\beta,\ b^i=g^{i\beta}n_\beta,\ Z^i=\mu_0 b^i_0$。$\partial g$ 指原图全导数。假设
\[
                  \operatorname{div}_x Z=0.                 \tag{8}
\]
这就是 [主攻 R7-L §1](../OP56-025-GPT标准轮-20261227/R7-L.md) 的无源式，需另证其适用范围。

**定理 3。** 任意 $0<R(x)<r_*$ 的局部 Lipschitz 函数，使 $t=f(x)+R(x)$ 的切形式几乎处处非负，则对任一内紧非负光滑测试 $\phi$ 有
\[
   -\int \log R\, Z\cdot d\phi\,dx
       \ \ge\ c\int \phi\,|dR|^2/R\,dx-C_\phi.             \tag{9}
\]
常数不依赖 $R$、其下界或二阶导数。只要求 $r_*$ 内有固定略大的图盒。因 $\partial_t$ 一致类时，空间块 $g^{ij}$ 一致正定，锥不等式 (6) 的第一式仍成立，故 $R$ 的 Lipschitz 界可以统一。

**第一步，顶斜率具有半阶正则。** 竖线平移压平是双 Lipschitz，原图度量各分量的复合仍属 $W^{1,2}$，故沿顶图有 $H^{1/2}$ 迹。于是 $A^{ij}=\mu_0g^{ij}_0,\ D^i=\mu_0g^{it}_0$ 在 $H^{1/2}\cap L^\infty$，(8) 变为 $\operatorname{div}(A\,df)=\operatorname{div}D$。平移 $h$ 两式相减，以 $\eta^2(f(x+h)-f(x))$ 测试，$\eta$ 为内紧截断，椭圆性和 $df$ 有界给
\[
  \|\eta(p(\cdot+h)-p)\|_2^2
     \le C\big(\|\delta_h A\|_2^2+\|\delta_h D\|_2^2+|h|^2\big).
\]
按 $|h|^{-4}dh$ 在小球积分即得 $p\in H^{1/2}_{\rm loc}$。

**第二步，未压平的 Ricci 式。** 令 $D_i$ 为 $r$ 固定的 $x^i$ 导数，在物理系数上就是 $\partial_i+p_i\partial_t$。令
\[
 Q=\mu(\tfrac12a_r+a m_r+b^iD_i m),\quad
 J^i=\mu n^\beta\Gamma^i_{t\beta},\quad n^\beta=g^{\beta\alpha}n_\alpha.
\]
则 (5) 改为
\[
  \partial_r Q=D_i J^i
            -\tfrac12 f_{ij}\,\mu\,\partial_r g^{ij}+O(|\partial g|^2).
                                                                  \tag{10}
\]
确实将 $\partial_i\Gamma^i_{t\beta}$ 写成 $D_i\Gamma^i_{t\beta}-p_i\partial_r\Gamma^i_{t\beta}$，与 $t$ 方向合并的系数成为 $n_\alpha\Gamma^\alpha_{t\beta}$。再用 $n_\alpha n^\beta\Gamma^\alpha_{t\beta}=-a_r/2$。将 $\mu n^\beta D_i\Gamma^i_{t\beta}$ 写为散度时，唯一含二阶图导数的项为
\[
    \mu f_{ij}\,g^{j\beta}\Gamma^i_{t\beta}
                     =-\tfrac12\mu f_{ij}\partial_r g^{ij}.
\]
此处对称性关键。沿每个固定正内层，$f_{ij}$ 仅与原光滑系数在 Lipschitz 图上的复合相乘，可由分部定义。也可固定正内层以上的小闭盒，将 $f$ 光滑化并在原图上取值，普通等式逐项传回分布。没有出现 $f_{ij}p_k$。

**第三步，变上限下的新项。** 固定 $\lambda>0$ 令 $l(x)=\lambda R(x)$，$A=g^{ij}$ 的某一分量。在 $r=l(x)$ 使用从 $r_*$ 积起的 (10)，新项配对为常数倍的
\[
 \left\langle\partial_i p_j,\ \phi(x)
              \int_{r_*}^{l(x)}\mu(r,x)\partial_r A(r,x)\,dr\right\rangle .
                                                                  \tag{11}
\]
其绝对值一致有界。对 $i$ 分部，落到 $\phi$ 上只需 $\int|\partial g|$。对余下部分，用 $D_i\partial_r A=\partial_r D_i A$，沿 $r$ 分部。内部只剩有界的 $p_j\phi$ 乘
\[
       \int_{r_*}^{l(x)}(D_i\mu\,\partial_r A-\partial_r\mu\,D_iA)\,dr ,
\]
由 $W^{1,2}$ 控制。上端与变上限项合为 $\mu(l,x)\partial_i[A(l(x),x)]$，下端同理，此处导数取完全复合。对任一这种图有统一的 $H^{1/2}$ 迹界，因为 $l$ 的 Lipschitz 界统一，原系数可先作固定盒上的 $W^{1,2}$ 延拓。故两端用
\[
 \|\phi p_j\mu(l)\|_{H^{1/2}}\,
          \|\partial_i[A(l)]\|_{H^{-1/2}}\le C_\phi
\]
即得，所用乘积在 $H^{1/2}\cap L^\infty$ 中。每个固定 $\lambda>0$ 及正 $R$ 在测试支撑上有真实内区余量，以上链式法则逐项成立。这样估计不依赖该余量。

按 $\lambda$ 从零到一平均，$D_i J^i$ 积分的变上限误差仍由 (6) 控制。其余各项如 §3，$p$ 在 $r$ 上恒定，所以系数替换的代价完全不变。得到 (7) 对 $\phi$ 的积分式，右侧多损失 (11) 的统一常数。$R$ 在测试支撑上有正下界，$\bar m$ 局部 $W^{1,2}$，可直接在 (8) 中以 $\phi(\log R+\bar m)$ 测试，最后用 $\bar m$ 的一致有界性即得 (9)。证毕。

## 5　用真实 Cauchy 层截断，沿顶图保留过去集

令 $s=-t$ 向未来增加。$Z$ 在顶图中提升为 $(p\cdot Z,Z)=\mu_0 n^\sharp$，因 $a_0=0$。取原坐标充分小，使 $dt$ 亦一致类时，故 $Z\cdot d(-f)\ge c>0$。下文的图是整体双曲物理时空的未来下图开片，顶点在物理时空外，每根竖线趋未来顶端。对顶点 $q=(f(x),x)$ 记
\[
   P(q)=\bigcup_{t>f(x)} I^-_M((t,x)),
\]
只取竖线在图中的部分。过去用真实 $M$ 中的全部类时曲线，允许离开图卡。仅从延拓度量的连续性，不能将沿顶图的因果关系直接换成这种过去集的包含。

**定理 4。** 在定理 3 的假设下，对顶图三维几乎每个 $q$，存在一条沿顶图向过去的零因果曲线 $\gamma$，终点为 $q$，达到固定较早的局部 $s$ 截面，沿途每点都有
\[
                         P(\gamma(u))\subseteq P(q).        \tag{12}
\]
这里 $q$ 限在较小的上部开盒，早截面取得足够近，使所有过去因果锥在所用时段留有空间余量。曲线是延拓度量的因果曲线。没有声称任意两中间点的过去也按包含排列，或 $\gamma$ 唯一。

**第一步，首达图。** 对每个真实内点 $z$，令 $A_z=\{x:z\in P(f(x),x)\}$。它是开集。取一个固定内层水平面 $t=t_b>\sup f$，使 $t_b-f<r_*$。令 $R_z$ 是从顶到 $I^+_M(z)$ 在该竖线上首达点的厚度，准确说取 $f(x)<t<t_b$ 中 $(t,x)\in I^+_M(z)$ 的 $t-f(x)$ 上确界，空集取零。则 $\{R_z>0\}=A_z$。在 $A_z$ 上 $f+R_z$ 是物理时空中无时序边界与 $t_b$ 的较小者，满足共同的局部 Lipschitz 界及切平面不等式。若趋补集时厚度仍有正下界，先在该竖线向未来严格推进一点，按内区锥界与类时关系的传递性，极限竖线上也有实际到达，矛盾。故补零后连续。沿直线段分开正区与其余区，用 $f$ 自身的 Lipschitz 界得全图 Lipschitz。有限个这类 $R_z$ 的最大或最小值仍有相同性质。

取真实 $M$ 的光滑 Cauchy 时间函数，取趋未来无穷的水平面。对任意内紧底盘，充分晚的各面在全部竖线上有且仅有一个交点，记厚度为 $\rho_j>0$。这是因为竖线向未来不可延长，且固定底层时间读数有上界。交点连续，$\rho_j\downarrow0$，在该盘一致，且 $f+\rho_j$ 严格类空。令 $R$ 为上段的任一有限组合，则
\[
                     R_j=\max(R,\rho_j)
\]
满足定理 3，常数不依赖 $j$。本步很重要。若直接在 (9) 中把 $\log R$ 改为 $\log(R+\delta)$，一般图上会碰到未知通量迹乘以 $\delta\,dR/(R+\delta)^2$，不能从 $L^2$ 直接控制。

**第二步，传播判据。** (9) 对非负紧支 Lipschitz 测试仍成立，常数可用支撑和 Lipschitz 范数控制，见 (11) 的乘积估计或先平滑再取极限。对这类 $\phi$，若 $Z\cdot d\phi$ 的正部只在 $R\ge c_\phi>0$ 处出现，则
\[
   \int (Z\cdot d\phi)_-\,\log(r_*/R)\,dx<\infty.             \tag{13}
\]
在 (9) 中用 $R_j$，利用 (8) 把左侧写为 $\int\log(r_*/R_j)Z\cdot d\phi$，再单调收敛即可。因而不能在 $K=\{R=0\}$ 的密度点附近令 $Z\cdot d\phi$ 一致严格负。

**第三步，从判据取得真正的过去曲线。** 固定 $K$ 的密度点 $q$，以下将 $K$ 视为顶图上的闭集，先限制在略大的闭盒。若无沿 $K$ 从 $s=s_0$ 到 $q$ 的未来因果曲线，取一族收紧至原锥的光滑略宽锥。所有锥以 $ds=1$ 归一，允许的空间速度落在固定有界凸体内，时间段和终端小球选到所有过去曲线都留有空间余量。按极限曲线紧性，可固定一个光滑较宽锥、一个终端小邻域 $O$ 及一个小 $\delta>0$，使从 $s_0$ 到 $O$ 的任何较宽锥曲线都不能全留在 $K$ 的 $\delta$ 邻域。否则一列等速时间标记的曲线有一致收敛子列，极限在 $K$，且由锥闭凸及连续性是原锥因果曲线。

取光滑 $a\ge0$，在 $K$ 的 $\delta/3$ 邻域为零，在距 $K$ 至少 $2\delta/3$ 时为一。统一速度界保证这些曲线都有 $\int a\,ds\ge c_0>0$。取 $0\le\psi\in C^\infty_c(O)$，近 $q$ 为一；取光滑 $0\le\eta\le1$，$\eta(0)=1$，在 $[c_0/2,\infty)$ 为零。在略大时段 $[s_0,s_1]$ 定义
\[
 \Phi(X)=
   \sup_{\gamma(s_X)=X}
     \int_{s_X}^{s_1}\psi(\gamma(u))
         \eta\left(\int_{s_X}^{u}a(\gamma(w))\,dw\right)\,du,        \tag{14}
\]
上确界取较宽锥曲线。可在盒外把控制系统延成有界光滑系数。实际能到达奖励区的曲线均有上述余量。光滑 Lorentz 锥的速度椭球可由平移加可逆线性变换作用于单位球参数化，沿同一可测单位球控制比较，常微分方程的 Gronwall 估计给共同 Lipschitz 界。起始时间偏移时在短段延长或截取控制，位置及成本只改 $O(|\Delta s|)$，故 $\Phi$ Lipschitz。由成本余量、支撑和速度界，$\Phi$ 在底、侧、上端附近均消失，因而是内紧测试。

若 $X$ 在 $K$ 邻域内，沿任一原未来因果单位时间方向先走短直段，该段在较宽锥内且 $a=0$。后接任一竞争曲线，故 $\Phi$ 的向前增量不超过这段上 $-\int\psi\,ds$。限制到顶图为 $\phi(x)=\Phi(f(x),x)$。在 $f,\phi$ 的可微点，沿归一后的 $\mu_0 n^\sharp$ 直行与沿图走的差为 $o(\Delta s)$，由 Lipschitz 性得到
\[
           Z\cdot d\phi\le -(Z\cdot d(-f))\,\psi(f(x),x)
\]
于 $K$ 的邻域。因此正部只可能在一个与 $K$ 分开的紧集上，那里 $R$ 有正下界。近 $q$ 上式右端严格为负，与 (13) 冲突。这就证明从每个此类密度点有沿 $K$ 达早截面的过去因果曲线。顶图无时序，曲线以 $s$ 参数化，其切向量几乎处处非零且因果，若为严格类时则会有严格类时短弦，故为零向。

**第四步，全部过去标号。** 在 $M$ 取可数稠密点集。对该集任一有限子集，令 $R$ 是对应 $R_z$ 的最大值。按密度定理，一次排除零测集后，$q$ 在每个包含自身的这种 $K$ 中都是密度点。对不属于 $P(q)$ 的标号逐个增加，第三步的曲线族位于嵌套闭集上，取极限曲线保留全部标号。若某中间点的过去含 $z$ 而 $z\notin P(q)$，在 $z$ 与中间点某个实际竖线内点间取一个稠密标号，仍不在 $P(q)$，矛盾。若没有任何缺失标号，用 $R=0$ 即可。证毕。

## 6　允许负的奇异膨胀，去掉无源要求

以下仍要求顶图几乎处处零。用单侧的
\[
          \operatorname{div}Z\le C_0\,dx,\qquad
          M=C_0\,dx-\operatorname{div}Z\ge0                 \tag{15}
\]
取代 (8)，$C_0\ge0$ 为局部常数。$M$ 可有奇异部。这时 $p=df$ 未必有半阶导数，不能照搬 (11) 的端点配对。

**定理 5。** 仍有定理 4。更精确地对定理 3 中严格正的 $R$，写 $h=\log(r_*/R)$，$\phi=\eta^2$，$\eta$ 为内紧 Lipschitz 函数。则
\[
 \int h (Z\cdot d\phi+C_0\phi)\,dx\ \ge\
    c\int\phi\,|dR|^2/R\,dx+\tfrac12\int\phi h\,dM-C_\eta.   \tag{16}
\]

### 6.1　带图高度的半阶估计

沿用 §4 的 $A^{ij}=\mu_0g^{ij}_0,D^i=\mu_0g^{it}_0$。则 $\operatorname{div}(A p)=\operatorname{div}D+M-C_0\,dx$。令 $p_\sigma$ 为半径 $\sigma$ 的标准光滑卷积，$\sigma_0$ 小于支撑至盒边的余量的一半，$w_\sigma=\min(1,\sigma/R)$。记
\[
            \mathcal B_R=\int\phi h\,dM+\int\phi |dR|^2/R\,dx .
\]
在内紧盘上有
\[
 \int_0^{\sigma_0}\!\!\int\phi w_\sigma
     \left(|\partial_{x,\sigma}p_\sigma|^2+
                     |p-p_\sigma|^2/\sigma^2\right)\,dx\,d\sigma
             \ \le\ C_\eta+C\mathcal B_R .                    \tag{17}
\]
证明。令 $\delta_z u=u(\cdot+z)-u$，$|z|<\sigma$。把两份散度式相减，以 $\phi w_\sigma\delta_z f$ 测试。$R$ 固定时该测试 Lipschitz，可在测度式中使用。由 $|\delta_z f|\le C\sigma$、$p$ 有界、$A$ 一致正定，Cauchy 吸收得
\[
\begin{split}
 \int \phi w_\sigma|\delta_z p|^2
 \le{}& C\int_{\rm supp\,\phi} \phi w_\sigma
                         (|\delta_z A|^2+|\delta_zD|^2)\\
   &+C\sigma^2\int\left(|d\eta|^2w_\sigma+
                             \phi |dw_\sigma|^2/w_\sigma\right)dx
     +C\sigma\int\phi w_\sigma\,d(M+\tau_z M),
\end{split}
\]
其中 $\tau_z$ 表示同样平移。对 $z$ 作球平均再积 $d\sigma/\sigma^2$。第一项由系数迹的 $H^{1/2}$ 界控制。权导数在 $\sigma<R$ 上，积分为 $|dR|^2/(2R)$ 或更小。由 $R$ 的统一 Lipschitz 性，对 $|z|\le\sigma$ 有 $w_\sigma(x-z)\le C w_\sigma(x)$，而 $\phi(x-z)\le\phi(x)+C_\eta\sigma$。又 $\int_0^{\sigma_0} w_\sigma d\sigma/\sigma\le C+h$。所以测度项由 $C_\eta+C\int\phi h\,dM$ 控制。用卷积导核的零均值即得 (17)。若 $r_*>\sigma_0$，下文把 $p_\sigma$ 在较大尺度光滑固定，(17) 可延至 $r_*$，常数只多固定量。

### 6.2　允许吸收的变动上端项

在 (11) 对 $i$ 分部并交换 $r$ 导数之后，唯一欠缺的是对下式按 $\lambda$ 积分：
\[
   \int \phi p_j\,\mu(l,x)\,\partial_i[G(l(x),x)]\,dx,
       \qquad l=\lambda R,\quad G=g^{ij}.
\]
把 $p$ 换成 $p_l$。误差绝对值在 $0<\lambda<1$ 上积分，由 Cauchy 至多为
\[
 C\left(\int\!\!\int_0^{R(x)}
               \phi\,|p-p_\sigma|^2\,d\sigma\,dx/R^2\right)^{1/2}
      \left(\int\!\!\int_0^{R(x)}\phi|\partial g|^2\,d\sigma\,dx\right)^{1/2}
       \le C_\eta(1+\mathcal B_R)^{1/2}.                       \tag{18}
\]
使用 $1/R^2\le w_\sigma/\sigma^2$ 于 $\sigma<R$ 及 (17)，复合导数中 $dl$ 统一有界。对替换后的主项令 $U(\sigma,x)=\phi p_{j,\sigma}\mu(\sigma,x)$。在 $l(x)<\sigma<r_*$ 上用二维微分形式 $dU\wedge dG$ 的 $\sigma i$ 分量作分部。上、下端正好是 $U\,\partial_i[G(l(x),x)]$ 与固定层相应积分之差。内部代价至多
\[
 C_\eta\int (1+|\partial g|^2)\,d\sigma\,dx
      + C\int_{\sigma>l(x)}\phi\,|\partial_{x,\sigma}p_\sigma|
                                            |\partial g|\,d\sigma\,dx.
\]
按 $\lambda$ 平均时，指示函数恰给 $w_\sigma$，所以后一项同样是 $O_\eta((1+\mathcal B_R)^{1/2})$。这一步只用正内层上的 Lipschitz 链式法则，并未压平后对 $p$ 的导数作普通函数估计。

### 6.3　合并

由 (18) 和相同的主项估计，(11) 的平均绝对值至多 $\epsilon\mathcal B_R+C_{\eta,\epsilon}$，其余一切如 §4。对 $\bar m$ 在 (15) 中分部代价仍有界，因其有界连续且局部 $W^{1,2}$，可在内紧支撑上一致且 $W^{1,2}$ 逼近。对 $h$ 项，
\[
 -\int\phi Z\cdot dh=\int h(Z\cdot d\phi+C_0\phi)\,dx-\int h\phi\,dM .
\]
取 $\epsilon$ 小即得 (16)。

将 §5 的 $\Phi$ 限制到图上后，改用 $\phi=e^{-Ds}\Phi^2$，$s=-f$，$D$ 固定足够大，使 $D Z\cdot ds>C_0$。则 $Z\cdot d\phi+C_0\phi$ 在 $K$ 邻域非正，且近 $q$ 严格负，因为 $\psi=1$ 于其邻域且 $\Phi(q)>0$。其正部仅在 $R$ 一致离零处出现。(16) 作用于 $\max(R,\rho_j)$ 即同样给矛盾。因此 (12) 成立。证毕。

## 7　每个固定类空横截的二维结论

(16) 立刻允许定理 4 中的几乎处处换成相对 $dx+M$，因为 (16) 右侧还保留对 $M$ 的对数积分。现在再处理三维测度和 $M$ 都不一定看得到的横截。

**定理 6。** 在 (15) 下，对每一个固定的 $s=s_*$，定理 4 的 (12) 在顶图与该层的交集上按 $\mathcal H^2$ 几乎处处成立。更一般地可取任一固定光滑类空截面，用它的时间参数代替 $s$。对该段内的过去曲线，使用较早截面的相同余量约定。下面证明的异常集还在每个此类截面上有零二维 Hausdorff 内容。

### 7.1　对跳变测试只损失对数平方根

令 $\eta$ 支于固定内紧集，$\|\eta\|_\infty+\|d\eta\|_{L^1}\le C$，$\|d\eta\|_\infty\le C/\epsilon$，$0<\epsilon<1/2$。则 (16) 的 $C_\eta$ 可以统一改为
\[
                           C\sqrt{1+|\log\epsilon|}.            \tag{19}
\]
要点是径向导数与切向导数一起分部，避免直接让 $\partial_i\phi$ 乘未知的内层累计通量。

写 $\Lambda=1+|\log\epsilon|$，$\Psi(r,x)$ 为 $\eta$ 半径 $r$ 的标准卷积，乘一固定光滑径向截断使其在固定内层前为零，支撑留足余量。则
\[
 \int\!\!\int
 \big( |\partial_{x,r}\Psi|^2+|\Psi-\eta|^2/r^2\big)\,dx\,dr\le C\Lambda .
                                                                    \tag{20}
\]
因为 $\int|\delta_z\eta|^2dx\le C|z|\min(1,|z|/\epsilon)$，按尺度积分即可。此后 $w=\min(1,r/R)$，$H=w\Psi^2$，$\phi=\eta^2$。由 (20)、共同的 $|dR|$ 界及 $|d_xw|\le C/r$，
\[
  \int\!\!\int |D_x H|^2\le C(\Lambda+\mathcal B_R),\qquad
  \int\!\!\int |\partial_r H-\phi\,\partial_r w|^2\le C\Lambda.       \tag{21}
\]
事实上 $\int\phi\,|d_x w|^2/w\,dr\le C\phi |dR|^2/R$，把 $\eta$ 换成 $\Psi$ 的误差用 (20)。

以尺度 $r$ 下的 $\Psi(r,\cdot)$ 代替 §6.1 中的固定 $\eta$，得到
\[
 \int\!\!\int H\big(|\partial_{x,r}p_r|^2+
                                   |p-p_r|^2/r^2\big)
                                      \le C(\Lambda+\mathcal B_R).  \tag{22}
\]
这里 $p_r$ 始终表示 $p$ 的卷积，不是导数。具体地，差商估计中截断导数代价用 (20)–(21)。测度项需估计 $\Psi(r,x-z)^2 w(r,x-z)$ 在 $|z|\le r$ 的值。对 $r<\epsilon$ 有 $\Psi(r,x-z)^2\le\phi(x)+Cr/\epsilon$（充分小 $\epsilon$ 下径向截断尚为一），$w(r,x-z)\le Cw(r,x)$。故该段按 $dr/r$ 积分至多 $C+C\phi(x) h(x)$。对 $r\ge\epsilon$ 直接付 $C\Lambda$，再积 $dM$。其余计算同 (17)。

以 $H$ 测 (10)，并利用 (21)。$Q,J\in L^2$，故
\[
 \left|\int\phi\bar Q\,dx\right|
 \le C(\Lambda+\mathcal B_R)^{1/2}
         +\tfrac12\left|\int\!\!\int H f_{ij}\,\mu\,\partial_r g^{ij}\right|.
                                                                    \tag{23}
\]
例如左端为 $\int\!\!\int\phi(\partial_r w)Q$，换为 $(\partial_r H)Q$ 后作径向分部。固定正 $R$ 时测试支撑内 $H=O_R(r)$，可从正内层趋零；由 $|\partial g|^2$ 可积可选截层使 $r\|\partial g(r,\cdot)\|_2\to0$。下同。

固定 $G=g^{ij}$。最后一项先对 $i$ 分部，再把 $D_i\partial_r G$ 的 $r$ 导数移走。含两个度量导数的项由体 $L^2$ 支付，含 $D_i H$ 的由 (21) 支付。剩下
\[
                       \int\!\!\int H_r\, p_j\mu\,D_i G .
\]
此处 $H_r=\partial_r H$。将 $p_j$ 换为 $(p_r)_j$，误差至多 $C(\Lambda+\mathcal B_R)^{1/2}$。确实含 $\partial_r\Psi$ 的部分由 (20)，另用 $(\partial_r w)^2\Psi^4\le CH/r^2$ 和 (22)。代换后令 $U=(p_r)_j\mu$，用
\[
 \int\!\!\int H_r U D_i G
   =\int\!\!\int \big[(D_iH)U\,\partial_rG+
                  H(D_iU\,\partial_rG-\partial_r U\,D_iG)\big]
\]
及 (21)–(22) 即得同样的界。由此 (23) 的右端至多 $C(\Lambda+\mathcal B_R)^{1/2}$。

从 $\bar Q$ 返回 (7) 的代数估计只涉及 $E$ 和可小常数吸收的 $\int\phi |dR|^2/R$，且 $d\phi$ 的 $L^1$ 一致有界。所以仅须吸收 $C\sqrt{\mathcal B_R}$，余下的代价为 (19)。这证明所需加强。

### 7.2　应用到固定层

固定 §5 的有限标号和 $K$。若 $q\in K\cap\{s=s_*\}$ 没有沿 $K$ 的过去曲线，(14) 给出固定测试，按 §6.3 记 $\phi_0=e^{-Ds}\Phi^2$ 在图上的限制。$\phi_0$ 在 $q$ 的一个邻域内有正下界，$Z\cdot d\phi_0+C_0\phi_0$ 的正部支撑远离 $K$。取从一降到零的非负光滑函数 $\chi$，过渡区在 $(-2,2)$，且 $-(\chi^2)'\ge c$ 于 $[-1,1]$。取
\[
       \phi_\epsilon=\phi_0\,\chi((s-s_*)/\epsilon)^2 .
\]
若 $s$ 在图上的薄带体积未必是 $O(\epsilon)$，须先核对 (19) 的总变差条件。令 $\beta(s)$ 是任意有界非减 Lipschitz 函数，$\zeta\ge0$ 为固定内紧光滑截断。由 (15)
\[
  \int\zeta\,\beta'(s)Z\cdot ds\,dx
       =-\int\beta(s)Z\cdot d\zeta\,dx-\int\zeta\beta(s)\,d(\operatorname{div}Z).
\]
右侧至多 $C_\zeta\|\beta\|_\infty$，左侧 $Z\cdot ds\ge c$。故用覆盖该薄带的单调截断便有体积 $O(\epsilon)$，于是 $\sqrt{\phi_\epsilon}$ 符合 (19)。以上 $s$ 是限制在图上的函数，水平值集的三维零测也由 $Z\cdot ds\ge c$ 和 Lipschitz 性得出。

将 (16)、(19) 用于 $R_j=\max(R,\rho_j)$，先使 $j$ 趋无穷。初始测试可能有正导数的区域上 $R$ 有正下界，而新增截断导数只取负号。因此在 $q$ 的一个固定小邻域 $U$ 内
\[
   \epsilon^{-1}
       \int_{U\cap\{|s-s_*|\le\epsilon\}}\log(r_*/R)\,dx
                                      \le C\sqrt{1+|\log\epsilon|}.    \tag{24}
\]
若较小内邻域里 $K\cap\{s=s_*\}$ 有正二维 Hausdorff 内容，按半径 $c\epsilon$ 取一组不交球，至少有 $c'\epsilon^{-2}$ 个。全在上述薄带内，且 $R\le C\epsilon$，由两函数的 Lipschitz 性即可。于是 (24) 左端至少 $c''|\log\epsilon|$，矛盾。按可数邻域覆盖坏点，再用 §5 第四步的可数性与极限曲线，即证定理 6。

## 8　正高度逼近下，接触角集的一维 Hausdorff 测度

本节衔接 [R1-L §4](R1-L.md) 的仿射图和正高度逼近，和 §§3–7 的一般图结论分开。回到 (1)，令 $\partial_v\mu_0=0$。假定 $R_j>0$ 一致 Lipschitz、一致趋于 $R_\infty\ge0$，并有该稿 (9) 的结论
\[
   \int_{I\times D}\!\int_0^1|\Omega_{\lambda R_j}
                                +d_y\log R_j|^2\,d\lambda\,dy\,dv\le C_{I,D}.
                                                               \tag{25}
\]
这里 $I\times D$ 为任意内紧柱。按法联络为 $\nabla_{E_A}N$ 的 $N$ 系数的约定，切口 $r=h(v,y)$ 上
\[
 E_A=\partial_A+h_A N,\quad N=\partial_r,\qquad
             (\Omega_h)_A=\omega_A(h)-U_A{}^B(h)h_B .
\]
确实 $\partial_B=E_B-h_BN$；也可令 $r'=r-h$，此时 $b'^A=b^A+q^{AB}h_B$ 对 $r'$ 求导给同一减号。下文直接以 (25) 为输入。

**定理 7。** 对几乎每个 $v$，在任一连通内角域内，或者 $R_\infty(v,\cdot)$ 全零，或者其零集的 $\mathcal H^1$ 为零。后一情形不需要先有扇形、内切盘或接触点密度估计。特别，零集不能含非平凡连续统。

**消去切口导数。** [主攻 R7-L (4)](../OP56-025-GPT标准轮-20261227/R7-L.md) 第二式给
\[
   \mathcal W_A=\omega_A+\tfrac12 q^{BC}\partial_B q_{CA}-\partial_A m,
   \qquad |\partial_r\mathcal W|\le C|\partial g|^2 .
\]
这是因为 $\operatorname{div}_q U$ 的二阶主项是 $\tfrac12 q^{BC}\partial_B\partial_r q_{CA}$，而 $\ell=m_r$。又 $\ell_r=-|U|^2$。故 $\sup_r(|\mathcal W|+|\ell|)$ 有固定局部 $L^1_{v,y}$ 控制。切口上改用完全角导数得
\[
 (\Omega_h)_A=\mathcal W_A(h)-\ell(h)h_A
             -\tfrac12 q_h^{BC}\partial_B(q_h)_{CA}+\partial_A m_h .    \tag{26}
\]
其中原有 $U\,d_yh$ 恰好消去。

**固定时间。** 在可数紧穷竭上由 (25) 和 Fatou，对几乎每个固定 $v$，各所需紧盘可各取 $j$ 的子列使 (25) 不积 $v$ 也有一致界。还可要求该 $v$ 的原 $g$ 在 $(r,y)$ 上为 $W^{1,2}$ 且 (26) 的前两项被固定 $L^1_y$ 函数控制。固定一个这样的 $v$。所有 $q_h$，$h=\lambda R_j$，在稍小盘上于 $H^{1/2}_y$ 一致相对紧。因为对环境 $q$ 作 $W^{1,2}$ 光滑逼近，所有这些图上的迹误差一致小，而每个固定光滑逼近在图上的限制有共同的 Lipschitz 界。复合 $q_h^{BC}$ 和 $m_h$ 同理，也可直接对环境逆分量及 $m$ 用同一证明。故 (25)–(26) 给
\[
      d_y\log R_j = L_j+\int_0^1 \sum B_{j,\lambda}
                                  \,\partial_i G_{j,\lambda}\,d\lambda ,
                                                               \tag{27}
\]
其中 $L_j$ 为固定 $L^1$ 函数控制的项与有界 $L^2$ 项之和，$B,G$ 是有限个 $H^{1/2}$ 强预紧且一致有界的系数。此处下标 $i$ 为角指标，有限和允许重排分量。所有式子只在角盘的内紧部分使用。

**一维测度检验。** 假如有一小盘 $D_+$ 上 $R_\infty$ 严格正，又有紧零集 $K$ 的一维 Hausdorff 测度正，可在同一稍大连通内紧角域中处理。按 Frostman 引理取 $K$ 上的概率测度 $\nu$，$\nu(B_\delta)\le C\delta$。令 $\nu_\epsilon$ 为半径 $\epsilon$ 的非负标准卷积，$\zeta\ge0$ 光滑支于 $D_+$ 且积分为一。可取内紧光滑向量场 $V_\epsilon$，使
\[
 \operatorname{div}V_\epsilon=\nu_\epsilon-\zeta,\quad
 \|V_\epsilon\|_\infty\le C\Lambda,\qquad
 \|V_\epsilon\|_{H^{1/2}}\le C\sqrt{\Lambda},\qquad
                     V_\epsilon/\Lambda\longrightarrow0\quad\text{a.e.},
 \qquad \Lambda=1+|\log\epsilon| .                               \tag{28}
\]
具体先在全平面取 $\nabla\Delta^{-1}(\nu_\epsilon-\zeta)$，卷积核为 $O(|y|^{-1})$。二进环与线性增长给 $L^\infty$ 界；又 $\int|y-z|^{-1}d\nu(z)$ 局部可积，卷积近旁同受常倍控制，故有几乎处处的结论。高频半阶范数平方受 $\int |\xi|^{-1}|\widehat{\nu_\epsilon}|^2d\xi$ 加常数控制；由一阶 Riesz 势公式即 $\iint C|y-z|^{-1}d\nu_\epsilon(y)d\nu_\epsilon(z)\le C\Lambda$。低频由零总质量控制。在含两块支撑的内紧邻域外截断，误差远离两支撑，光滑有一致各阶界且零均值，可在略大连通内域用固定紧支散度解修正，保持 (28)。

令 $V=V_\epsilon/\Lambda$。由 (28)，$V$ 一致有界，强趋零于 $H^{1/2}$。且 $BV$ 对 (27) 的所有 $B$ 一致强趋零于 $H^{1/2}$。乘积差商第一项用 $\|B\|_\infty\|V\|_{H^{1/2}}$，另一项是
\[
      \iint |V(y)|^2 |B(y)-B(z)|^2\,|y-z|^{-3}\,dy\,dz,
\]
它由支配收敛和 $B$ 的半阶强预紧一致趋零。故 (27) 与 $V$ 配对为 $o(1)$，一致于所取的 $j$ 子列，$L_j$ 项用 (28) 与支配收敛。另一方面取 $j$ 大到 $\|R_j-R_\infty\|_\infty\le\epsilon$，则在 $\nu_\epsilon$ 支撑上 $R_j\le C\epsilon$，在 $\zeta$ 支撑上 $R_j$ 一致离零。这给
\[
      \int d_y\log R_j\cdot V\,dy
         =-\Lambda^{-1}\int \log R_j\,(\nu_\epsilon-\zeta)\,dy
                        \ge 1-o(1),
\]
矛盾。对连通角域可用可数内盘链，或将角域取在单张连通角图内。证毕。

**推论 8。** 若还有 $\partial_vR_\infty\ge -C R_\infty$，则定理 7 在每个内时刻成立。在截面不全零的开时段内，任何连续接触轨道 $y(v)$ 都是固定角标。事实上 $e^{Cv}R_\infty$ 对每个角标非减，先沿几乎每根线用绝对连续性，再用连续性补齐。故较晚时刻的零集包含于任何稍早时刻的零集。若某时刻还有严格正点，在相邻稍早时刻该点仍为正，取满足定理 7 的一个早时刻即可。连续接触轨道的任一闭子区间像也在同一稍早时刻的零集中，连通性给常值。若微分不等式只在正集上几乎处处成立，Lipschitz 非负函数在零集的导数几乎处处为零，仍可这样使用。

## 9　可用范围与尚缺的一步

**从物理前沿核实 (15)。** 假定有一列实际首达前沿 $t=f_j(x)$，在同一内底盘上共同 Lipschitz，一致趋 $f$，几乎处处零，并且每层上以 $n_j=dt-df_j$ 取时向的通量
\[
 Z_j^i=\mu(f_j,x)g^{i\beta}(f_j,x)(n_j)_\beta,\qquad
                   \operatorname{div} Z_j\le C_0\,dx
\]
有相同的上界。则一阶导数弱星及系数一致收敛给 (15)。零向性若未预设，可将完整四维通量放在各层图上，按同样方法取极限。每层因零向性完整通量切于图，其散度正是底散度推前。极限散度仍是测度，故极限通量必须切于图。具体以 $(t-f(x))\psi$ 测试，用一致 Lipschitz 光滑逼近 $f$ 并在梯度几乎处处收敛的子列上通过，得到 $a_0=0$。同一论证允许各层只在实际命中部分有通量，只须其余部位的底盘测度趋零、补全图有共同 Lipschitz 界，且实际通量的散度上界在整个盘上成立。可对照 [主攻 R7-G §1](../OP56-025-GPT标准轮-20261227/R7-G.md) 的极限过程。若只命中固定正测子集，不能据此取得整个开图上的假设。

**所有点的上极限版。** 固定图和逐点过去映射 $P$，在所有 $q$ 都可将 (12) 右端改为
\[
       P^{\rm up}(q)=\{z:q\in\overline{A_z}\},
\]
闭包在底盘上理解。确实取满足 (12) 的 $q_i\to q$ 并取极限曲线。若中间点的过去含 $z$，由 $A_z$ 开，充分晚的曲线在相应参数上也有此性质，故 $q_i\in A_z$。在避开可数稠密内点 $z$ 的 $\partial A_z$ 后，原版 (12) 亦成立，因违反包含可用严格晚一点的稠密标号检测。§§5–7 的测度结论处理的是不能仅从剩余集推出的部分。

**局限。** 上述单向包含没有给出两幅弱延拓图之间的拓扑唯一性。特别，不能据此把 §1 中被压缩的端点自动视为同一过去。§8 排除的是正高度一致逼近、满足 (25) 的非平凡角零连续统，仍容许孤立点，亦不能把仅在脱开区内有符号的切口直接当成 (25)。尚未证明任意真实弱出口都给出几乎处处零且满足 (15) 的开图，或这些图在原 $X$ 内对泛型初值不可能出现。没有得到原题的证明或在 $X$ 中非贫乏的反例。

13:30:52 UTC 终读。已向本组负责人说明 §§4–8 的条件、一般图截断的纠正和切口法联络的符号。以上按独立推导记录，未判定各局部结论的文献优先权。
