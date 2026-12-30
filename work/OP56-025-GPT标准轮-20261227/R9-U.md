# U 第九轮　弱出口上的类时终相能否合流

UTC 2026-12-27 11:08:32 重启扩编后接单，按 [R9 全局审视](R9-全局审视.md) 末段、席位说明及 [R1 题面](R1-全局审视.md) 的原 X、两时间方向。本稿的论证在任意候选弱出口的局部图卡内进行。只在物理光滑侧使用真空。

## 1　结论和所需上游

取未来端，按 [R9-E §§1–3](R9-E.md) 记号。类时相用单位质量。该稿 (5)–(8) 给出了两个不同的精确测度公式。前者计算内点和边点的对，后者计算真实穿行测地线的终点及终速。这些公式本身尚容许许多真实相投到同一终相，在测度分解时每条占一定条件概率。以下消去这个可能性。

**定理 1（候选）。** 在 R9-E §§1–3 的近端窗中，把真实穿行类时轨道按其末段识别。相对于穿面 Liouville 测度，取有有限真实终速并趋向可微边点的部分，映射
\[
                      b\longmapsto (p_b,U_b)
\]
在一个满测度集上单射。即在该稿 (6) 的终点终速条件下，几乎所有条件概率都是单原子。在可数小窗上相容。没有断言每一个终相，也没有断言给定终相的一切零测例外轨道都相同。

下面证明比单射更直接的形变估计。其核心是利用单位类时协向量的单调性，可以**在两个不同的动量上任取不同非负乘数**。先由四维散度消掉无界动量的误差，再转回三维平均曲率方程。最后只估比较两条任意耦合的真实线所需的差商，因而不需要近轴无割开集。

固定几乎每个 p，用常线性变换令 \(p=0,\ g(p)=\eta\)，光滑侧在下方。选取紧类时锥中的一组套壳，按比例 r 缩放后写成
\[
       -2\le t\le -1,\qquad |x|\le k|t|,\qquad k<1 .
\]
所需稍大内窗始终仍有严格类时余量。缩放后的度量仍记 g，\(\partial\) 为缩放后微分。取 q 沿图内竖线趋 p，将该图内的 \(d(y,q)\) 单调取极限，再除 r 作为时距 u。令 \(u_0=(t^2-|x|^2)^{1/2}\)。有
\[
  \|g-\eta\|_\infty=o(1),\qquad
  \|g-\eta\|_{W^{1,2}}\lesssim \sqrt r,\qquad
                 \|u-u_0\|_\infty\lesssim r^{2/5}.                 \tag{1}
\]
第二区用 R9-E (1) 和球均值倍减。第三项直接取 [R3-E §8.4 的 (53)–(54)](R3-E.md) 及 R9-E §1 厚层迭代。具体地，先用该迭代保证从 y 到内点 q 的极大线各倍减壳弦在统一严格类时锥内，直到 q 距 p 为常倍壳宽。距 p 为 l 的壳有光滑内余量 \(cl\)，作有限分盒，在同一个倾斜方向（y 至 p 的平直单位弦）上相加 (54)，误差 \(O(l^{7/5})\)。余下短段直接用光速上界和有界度量计 \(O(|q-p|)\)。下界沿直线分壳用 (53)，在距 p 为足够大常倍 \(|q-p|\) 时转接 q。先令 q 趋 p，再除 r，得 (1)。同一证明适用于任取可比较的类时逼近。以下只要末项为某个正幂。

对每一固定壳，u 在稍大锥中局部 Lipschitz、半凸，几乎处处满足 \(g^{-1}(du,du)=-1\)。事实上把比较段首小段取成固定比例，端点对保持严格类时余量，光滑内紧几何给所有首速的逐壳上界，因初段中有一点速度受长度下界控制，再用紧区测地线方程。取统一短正规段作下支撑，如 [R3-F 引理 3](R3-F.md)。同样的下支撑适用于逼近 q，故在可微点梯度收敛。光滑内区紧性给每一条实现极大化的真实末段在 u 可微点的速度恰为 \(W=\nabla^g u\)。以下所有归一小量都不依赖这些逐壳的 Lipschitz 常数。

## 2　有动量截断的真空散度

用 \(P=du,\ W=g^{-1}P,\ J=\sqrt{|\det g|}\)。在固定坐标中取非负光滑动量截断 \(\theta(g,P)\)，支于有界坐标动量，并在所需的任意固定紧动量块及平直参考值附近恒为一。另可取 \(\theta=1/w\)，其中 \(w=-g(W,N)\)，N 为水平片未来单位法向。均有
\[
 \partial_\alpha (J\theta W^\alpha)
            \ \ge\ -3J\theta/u - C|\partial g| .                 \tag{2}
\]
证明先用内点 q，按从 q 向过去的类时极坐标积分。割前由 Raychaudhuri 得 \(\operatorname{div}_g W\ge-3/u\)，因 W 朝未来。沿 W 微分截断只花 \(C|\partial g|\)。对 \(1/w\) 则 \(|Ww|\le C|\partial g|w^2\)。割端积分符号为正，因沿过去径向的分量为负。逐壳逼近极限用上述梯度收敛和 \(J\theta W\) 有界。无需在割集上给截断系数选择迹。

记 \(P_0=du_0\)，先说明
\[
 \int\frac{|P-P_0|^2}{1+|P|}\lesssim r^{2/5},\qquad
                         \int|P-P_0|\lesssim r^{1/5}.           \tag{3}
\]
一切无说明的估计在内紧壳，可按需稍放大再乘固定截断。未来性给 \(|P|\le C(-u_t)\)，从而 \(\int|P|\le C\) 且
\(\int |g-\eta|\,|P|\lesssim\int\sup_t|g-\eta|\,dx\lesssim\sqrt r\)。
平直有界快度的参考系中，单位双曲面与切平面的差给
\[
 c\,|P-P_0|^2/(1+|P|)\le
    -\eta^{-1}(P_0,P-P_0)+C|g-\eta|(1+|P|).
\]
可将 P 散布到平直质量壳，即保持空间分量只改时间分量，改变量有最后一项的界。对第一项分部用 (1)，再用 Cauchy 即证。

以下 \(\varepsilon=r^{1/5}\)。若 \(Z=J\theta W,\ Z_0=J_0\theta_0 W_0\) 为任一上述选择与其平直参考，(2)–(3) 推出
\[
   \|Z-Z_0\|_1+\|\partial_\alpha(Z-Z_0)^\alpha\|_{\mathcal M}
                                             \lesssim\varepsilon . \tag{4}
\]
参考截断沿平直 W₀ 常数，故参考散度恰为 \(-3J_0\theta_0/u_0\)。差的散度负部由 (2) 控制，总量用稍大固定截断。这里 \(\mathcal M\) 表示总变差。

## 3　消去大快度，得到临界平移估计

\(\delta_\ell\) 表同一 t 的空间平移差，\(s=|\ell|\)。固定大常数 M，记 \(G=\{|P|\le M\}\)。截断 \(\theta\) 在 G 及参考的固定邻域为一，外取紧支。对任意固定大常数 L，
\[
 \int_{G\ \cap\ \{|\delta_\ell u|<Ls\}}
       \min\{|\delta_\ell P|^2,|\delta_\ell P|\}
                       \lesssim_{L,M} s(\varepsilon+s).           \tag{5}
\]
关键是两单位未来协向量在**同一**度量下满足
\[
 (P'-P)\cdot(a' W'-a W)
          =(a+a')(-g(W,W')-1)\ge0
\]
对任意 \(a,a'\ge0\) 成立。即使其一支根本不取流量，仍能约束两支之差。对相邻两点实际取 \(a=J\theta,\ a'=J'\theta'\)，有
\[
 \delta_\ell P\cdot\delta_\ell Z\ \ge\
       c_M {\bf1}_G\min\{|\delta_\ell P|^2,|\delta_\ell P|\}
                                  - C_M|\delta_\ell g|^2.          \tag{6}
\]
两动量都在任意给定固定紧范围时，用第一个度量使
\(g^{-1}[\delta P,\delta P]\ge c|\delta P|^2-C|\delta g|^2\)，
\(|g^{-1}[P'+P,\delta P]|\le C|\delta g|\)。
第一式可把新时间分量改回旧壳上同一空间动量的值，再用有界快度。将左端写成
\[
 \tfrac{a'+a}{2} g^{-1}[\delta P,\delta P]
  +\tfrac{a'-a}{2}g^{-1}[P'+P,\delta P]
  +O(a'|\delta P|\,|\delta g|).
\]
非负光滑截断有
\(|a'-a|\le C\sqrt{a'+a}(|\delta P|+|\delta g|)\)，由一维 Taylor 或选择平方截断即知。配方得 (6)。一端足够大、另一端截断非零时，大端截断为零，较小端的未来单位向量与另一未来协向量负配对至少为大端欧氏范数的常数倍，直接成立。两端截断都为零时亦成立。

令 \(T_b(z)=\max(-b,\min(b,z))\)。将 \(T_{Ls}(\delta_\ell u)\) 乘固定非负内截断，测试 \(\partial_\alpha\delta_\ell Z^\alpha\)。由 (4) 和平直项的光滑性，散度总变差和流本身的 \(L^1\) 都是 \(O(\varepsilon+s)\)。左边分部后主项正是 (6) 限制到 \(\{|\delta_\ell u|<Ls\}\)。层等号处梯度几乎处处为零。测试可行，因逐壳局部 Lipschitz、流有界，光滑逼近收敛。用 \(\int|\delta_\ell g|^2\lesssim r s^2\)，即得 (5)。

下一步不需任何无界快度点处的高阶导。设
\(U=u-u_0,\ q=D_x U\)，选光滑有界向量函数 \(z=\mathcal T(q)\)，在所有 \(X=(t,x)\in G\) 的 q 值及其固定 1 邻域内等于 q。每个 \(X\in G\) 在空间半径 \(a\ll1\) 上另取
\[
 U_{X,a}(y)=T_{L a}(u(t,y)-u(t,x))-u_0(t,y).
\]
对固定 C 及充分大 L（依 C、M），有
\[
 \int_G \fint_{|y-x|<Ca}
  \big\{\min(1,|P(t,y)-P(t,x)|^2)
                       +|z(t,y)-D_y U_{X,a}(y)|\big\}\,dy\,dX
                    \lesssim a(\varepsilon+a).                    \tag{7}
\]
为证此式，先给 (5) 用半径 \(Ca\) 和截断 \(La\)，适用于所有 \(|\ell|\le Ca\)，右端统一为 \(O(a(\varepsilon+a))\)，直接重作同一测试即可。若 \(|\delta_\ell u|\ge La\)，沿线 \(x+\rho\ell,\ 0\le\rho\le1\) 至首次 \(|\delta_{\rho\ell}u|=La\)。因 X 处 \(|P|\le M\)，用绝对连续性，取 \(L>C(M+2)\) 可得
\[
  1\lesssim\int_0^1
    {\bf1}_{\{|\delta_{\rho\ell}u|<La\}}
       \min\{|\delta_{\rho\ell}P|^2,|\delta_{\rho\ell}P|\}\,d\rho .
\]
事实上去掉差至多 1 的部分，余下差的一次积分仍有固定正下界。故对每个位移，超过截断的 X 集的测度也为 \(O(a(\varepsilon+a))\)。超出时 (7) 两项均有界。未超出时 \(D_y U_{X,a}=q(t,y)\)，与 z 之差仅在动量差大于 1 时出现，受该差的一次幂控制。平均即证。这里只在靠近 X 的测试中使用截断势，无需每个空间点有统一快度。

## 4　恢复空间椭圆算子

在水平片写 \(h=(g_{ij})_{1\le i,j\le3}\)。有
\[
 \frac{W}{w}=N+
   \left(0,\frac{h^{-1}D_xu}{\sqrt{1+h^{-1}[D_xu,D_xu]}}\right).
\]
令
\[
 F(g,p)=J\frac{h^{-1}p}{\sqrt{1+h^{-1}[p,p]}},\qquad
 V=F(g,D_xu)-F(\eta,D_xu_0).
\]
由 (4) 的 \(1/w\) 选择和 \(JN-J_0N_0\) 的 \(W^{1,2}\) 界，
\[
       \|z\|_1+\|V\|_1+\|\mu\|_{\mathcal M}\lesssim\varepsilon,
           \qquad \mu=\operatorname{div}_x V.                       \tag{8}
\]
只对空间取散度，故可写 \(\mu=dt\,\mu_t\) 且 \(\int\|\mu_t\|_{\mathcal M}dt\lesssim\varepsilon\)。直接按可数稠密空间测试的上确界或先卷积再用 Fatou 即可。

对 X 属于 G，冻结
\(A_X=F_p(g(X),D_xu(X))\)，正定且椭圆常数仅依 M 和固定窗。记
\[
  R_X(y)=V(t,y)-V(X)-A_X(z(t,y)-z(X)).
\]
在 (7) 左边再加入 \(|R_X(y)|\)，仍成立。若 \(|\delta P|\ge1\)，用 F 和 z 的有界性。否则 Taylor 展开给
\[
 |R_X(y)|\lesssim |\delta P|^2+|\delta g|+
          a\big(|P(X)-P_0(X)|+|g(X)-\eta|\big)+a^2 .
\]
其中第三项来自扣掉平直参考以后冻结矩阵差乘 \(D_xu_0\) 的增量。用 (3)、(7)、\(\|\delta g\|_1\lesssim a\sqrt r\) 即可。

## 5　同时控制任意耦合的对数伸缩

以下 a 取小于固定 \(a_0\) 的倍减尺度。置
\[
 B_a(X)=a^{-3}|\mu_t|(B_{Ca}(x))
  +a^{-4}\int_{B_{Ca}(x)}
       (|R_X|+|z-D_y U_{X,a}|)\,dy .
\]
C 为所需的固定放大倍数。由 (7)–(8)
\[
                     \int_G B_a\lesssim\varepsilon+a .             \tag{9}
\]
取 \(a_0\) 为小固定数，各球内含于原来稍大窗。下文用
\[
 B_{\rm out}(X)=C_{a_0}\left(
     |z(X)|+|V(X)|+\int_{\text{较大空间窗}}(|z|+|V|)\,dy
                      +|\mu_t|(\text{较大空间窗})\right)
\]
作为最外层项，在 G 上的积分是 \(O(\varepsilon)\)。

**引理 2。** 取光滑向量测试 H，支于固定球内，积分零，固定有限阶光滑范数有界。若 \(d\le a_0\) 为倍减尺度，则几乎每个 \(X\in G\) 有
\[
 \left|\int d^{-3} H((y-x)/d)\cdot z(t,y)\,dy\right|
     \lesssim d\left(B_{\rm out}(X)+\sum_{d\le a\le a_0} B_a(X)\right).       \tag{10}
\]
常数与 H 的具体选择无关，因此允许依赖 X 和另一个测点选择 H。

证明。记测试为 \(H_d\)，取 \(A=A_X\)，\(\mathcal L=A_{ij}\partial_i\partial_j\)，基本解 \(\mathcal L\mathcal G_A=\delta_0\)。定义
\[
 f=\mathcal G_A*\operatorname{div} H_d,\qquad
 K_{ij}=(A_{jk}\partial_k\mathcal G_A)*(H_d)_i
                    -(A_{ik}\partial_k\mathcal G_A)*(H_d)_j .
\]
则 \((H_d)_i=(A D f)_i+\partial_j K_{ij}\)，且 K 反对称。在距 x 为 a 的环及最内层 \(a=d\)，有
\[
       |f|+|K|+a(|Df|+|DK|)\lesssim d/a^3 .
\]
最内层直接缩放，远处用 H 的零均值。用空间截断把势限定于 \(a_0\) 内，再在 d 至 \(a_0\) 间作光滑环分解。截断额外项配 z 的误差是 \(O(d B_{\rm out})\)。每个环势记为 \(f_a,K_a\)。在第一项
\(\int Df_a\cdot A z\) 中，将 \(Az\) 换成 \(V-R_X\) 只差常数向量，故用散度测度与 R 界得 \(O(d B_a)\)。在 \(\int (\partial_j K_{a,ij}) z_i\) 中，可由反对称性精确减去 \(D_y U_{X,a}\)，同样为 \(O(d B_a)\)。相加得证。这里截断的是反对称势本身，故各环可以减去不同的局部势，不引入边界跳跃。

**命题 3。** 令 \(\Pi\) 为同一 t 的任意点对 \(X=(t,x),Y=(t,y)\) 的非负耦合测度，两个边缘均支于同一个较小窗的 G 且均有相对 \(dt\,dx\) 的密度上界 C。令
\[
                 b(t,x)=W^{sp}/W^0-x/t .
\]
平直参考速度为 \(x/t\)。对 \(0<\delta<1/4\)，
\[
 \int\frac{|b(X)-b(Y)|}{\delta+|x-y|}\,d\Pi
           \lesssim 1+\varepsilon(1+|\log\delta|).              \tag{11}
\]
其中常数项在下文必须再换成随 r 可和的量，有加强式
\[
 \boxed{\qquad
 \int\frac{|b(X)-b(Y)|}{\delta+|x-y|}\,d\Pi
          \lesssim \sqrt\varepsilon+\varepsilon|\log\delta| .
       \qquad}                                                 \tag{12}
\]

证明。固定单位质量光滑核，用 \(z_d\) 记空间卷积，取 d 为倍减半径。对 \(|x-y|\le d\)，
\(z_d(X)-z_d(Y)\) 及 \(z_d(X)-z_{d/2}(X)\) 每个分量均是 (10) 的测试。若以 \(l=|x-y|\vee\delta\) 为尺度，取 \(d\asymp l\) 且 \(d\ge l\)。两端用 \(d,d/2,\ldots\) 逐级相加至 Lebesgue 点，先对每个 \(B_a\) 所配的测试尺度求和，得到
\[
 \frac{|z(X)-z(Y)|}{\delta+|x-y|}
 \lesssim B_{\rm out}(X)+\sum_{a\le a_0}
                     \min(1,a/\delta) B_a(X)+(X\to Y).           \tag{13}
\]
若 l 大于固定 \(a_0/2\)，可直接用外层项。因 \(X,Y\in G\)，所以 z 恰为 q。对 b 由其光滑代数表示（由空间动量及质量壳确定速度）得到
\[
 |b(X)-b(Y)|\lesssim |z(X)-z(Y)|+|g(X)-g(Y)|
        +|x-y|\big(|z(Y)|+|g(Y)-\eta|\big).
\]
度量差在除以距离后用空间 Hardy–Littlewood 极大函数的逐点 Sobolev 不等式和 \(L^2\) 有界性，积分至多 \(C\sqrt r\)。也可沿两端的球均值逐级求和直接证明该逐点不等式。用 (9) 得 (11)。

要得 (12)，在 \(a_* \asymp\sqrt\varepsilon\) 截去所有较粗**测试尺度**，而非把 (13) 右侧直接减项。对 \(l\ge a_*/4\) 直接用 \((|z(X)|+|z(Y)|)/a_*\)。对 \(l<a_*/4\)，细测试在 \(a\le a_*\) 仍用 (9)。更粗的环，用 (10) 中的核估计，主势 \(Df\) 项不替换为 V，直接以 z 计，反对称势项也直接以 z 计。因此 (13) 中每个 \(a>a_*\) 的 \(B_a\) 可换成
\(Ca^{-4}\int_{B_{Ca}(x)}|z|\,dy\)，边缘积分为 \(O(\varepsilon/a)\)。这批和为 \(O(\sqrt\varepsilon)\)。细环上 \(\sum_{a\le a_*}\min(1,a/\delta)(\varepsilon+a)\lesssim \sqrt\varepsilon+\varepsilon|\log\delta|\)。即得 (12)。

## 6　终相条件概率不能分裂

固定一个足够早的局部横截面 S。用 [R9-E (6)–(8)](R9-E.md) 的测度 \(d\lambda_S\) 和记号，将其按 \((p,U)\) 分解为
\[
          G_p F_p(U)\,dx_p\,d\nu_p(U)\,d\Lambda_{p,U}(b)
\]
（在截面覆盖这些末段的窗上）。固定几乎每个 p，将 \(d\nu_p(U)d\Lambda_{p,U}(b)\) 记为 \(dm_p(b)\)。另一等式 (7) 的直接后果是
\[
 \int dm_p(b)\int \phi(y_b(s))\,s^3 j_b(s)\,ds
                         =\int\phi(y)\,dV_g(y)                   \tag{14}
\]
对 p 下方的近顶严格类时窗内非负测试成立。这里 s 是**从真端点向过去**量的固有时，\(j_b\) 是该稿定义的归一极限面积因子。用可数锥窗、可数稠密测试可同时断言。只要左边对右边的上界就足够。

取终速 U 在固定紧集，条件下独立抽取 \(b_1,b_2\)。两支都取真实有限终速、无割末段、\(\Gamma\) 沿线平方可积、\(j_b(s)\to1\) 的满测度部分。按可数条件分片，使这两支在足够晚的全部壳内同时有 \(j_b\ge1/2\)、\(s\asymp |t|\)、有界坐标快度及统一严格类时锥余量。此处和以下 t 先指未缩放的时间。限制到各片后的两个边缘仍被 \(dm_p\) 控制。由 (14)，每个壳上用 \(dt/r\) 积分并按 r 同时缩放时间和位置，任一边缘密度一致有界。确实 \(ds\asymp dt,\ s^3\asymp r^3\)，而物理四体积除以 \(r^4\) 即为缩放体积。特别对几乎所有这些时间线点 u 可微，速度就是 W。缩放后落在 (12) 的 G 内。全程不需要积分线在较早处可以单值反解为终相。

令 \(\rho=-t,\ \lambda=-\log\rho,\ z_i(\lambda)=x_i(t)/\rho\)。则 \(z_i'=b(t,x_i(t))\)，此式中 b 指 (11) 的相对速度，缩放不改变它。记 \(d(\lambda)=|z_1-z_2|\)，则
\[
   \left|\frac d{d\lambda}\log(\delta+d(\lambda))\right|
                      \le\frac{|b_1-b_2|}{\delta+d(\lambda)}.
\]
同终点终速且各自沿线 \(\Gamma\in L^2(dt)\)，测地线方程和 Cauchy 得
\[
                          d(\lambda)=o(e^{-\lambda/2}).          \tag{15}
\]
取 \(\lambda_n=n\log2,\ \lambda_N=N\log2,\ \delta=e^{-\lambda_N/3}\)。用两次条件抽样的上述片测度 \(d\pi\)。逐壳用 (12)，得
\[
 \int \log\frac{1+d(\lambda_n)/\delta}{1+d(\lambda_N)/\delta}\,d\pi
        \le C\sum_{j=n}^{N-1}(2^{-j/10}+N2^{-j/5}).              \tag{16}
\]
将两边除 N，固定 n 令 \(N\to\infty\)，用 (15) 和有界支配即得
\[
               \pi\{d(\lambda_n)>0\}\lesssim 2^{-n/5}.         \tag{17}
\]
在可微时刻 d 为零则两速度相同，光滑内侧唯一性给同一物理轨道。为避免预定时刻不在可微集，可将 \(\lambda_n\) 换成所在壳内任一共同正则时间，或先按该壳作起时平均。(16) 使用的是整个壳积分上界，部分壳也适用。于是令 n 趋于无穷，该片上两次独立抽样几乎必为同一轨道。片可数穷竭，故几乎每个条件概率为单原子，证毕。

还可将 (16) 先固定很晚的起始壳，再送 \(\delta\downarrow0\)。这里不能直接在 (12) 中删去对数项，决定因素是先固定 n，再让观察时长 N 趋于无穷，最后令起始壳 n 趋于无穷。

## 7　交接点

定理 1 主证明在 §§1–6。未把模零单射升级至所有轨道或弱图的点态唯一延拓。下一直接推论为任意有界无碰撞探针在固定紧类时动量的强迹。沿 \(f-r\) 下降图的局部相量，用有界快度好轨的末段横截单射与 (6) 的覆盖，再对终相上由初相确定的有界函数作连续逼近，余集只需小测度。不控制大动量尾，不能消去 R9-F §2 的高能量发散。未把相量结论转为一般真空场的非线性不稳定性，故未解决原题。
