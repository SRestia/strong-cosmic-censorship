# R06-C　真帽的平面波极限与 lapse

续[定边极限](R06-C-真空盒固定边的CMC极限.md)。依然固定光滑真空盒，\(s=\tau^{-1}\)，\(r,z,u,J,\theta,a,W\) 及 \(S_\tau\) 如该稿。结论在每一严格割前紧管得到，允许任意无规则第一割，不对晚端另加光滑性。以下法、片、lapse 均为真实物理的量。

## 1　真空盒内的 CMC 族

对 \(\tau>0\) 上述盘唯一。任意两张若有先后正差，则真空最大时距比较且过往盘收缩严格正，沿正长度段给严格增大，末端不能有同样平均收缩。交点处的严格比较保证较大 \(\tau\) 是较高的盘。定边光滑性见前稿引用，线性化法变分为 \(-\Delta_{h_\tau}+|k|^2\)，在零边值可逆，故族随 \(\tau\) 光滑。可以先对较小的有限参数区间使用此论证。定义
\[
     l=-g(M,\partial_\tau S_\tau),\qquad N=\tau^2 l,\qquad
         \bar h=\tau^2 h_\tau,\qquad B=sk^\sharp .
\]
法速不依赖盘的重参数化，因而
\[
        (-\Delta_{\bar h}+|B|^2)N=1,\qquad
                  N|_S=0,\qquad 0<N\le3\quad\text{内域}.         \tag{1}
\]
上界用 \(\operatorname{tr}B=1\)。所有有限参数段的法流固定边圈，给初标微分同胚。理由是边界 l 为零且盘族光滑，时间有限段在闭盘上解光滑切向重标 ODE。

## 2　一个可用到起边的角度估计

取光滑真空域和光滑单位未来类时轴 T，令 \(\Lambda=-g(T,M)\)。在 T 正定架中若 T 的一、二阶协导数受控，三维 CMC 片上有
\[
      \Delta_h\log\Lambda
          \ \ge\ c|\nabla^h\log\Lambda|^2-C(\Lambda^2+\tau^2).    \tag{2}
\]
为核实，置 \(v=T/\Lambda-M\)。用正交架 \(e_i\) 在一点作片协导平行，\(\nabla_{e_i}M=-k_i{}^j e_j\)。由真空 Codazzi 及平均曲率常数，M 的沿片粗 Laplace 为 \(|k|^2 M\)。于是
\[
     |\nabla\log\Lambda-k(v,\cdot)|\le C\Lambda,\qquad
     \frac{\Delta_h\Lambda}{\Lambda}\ge
                |k|^2-C(\Lambda^2+\tau\Lambda+\Lambda |k|).
\]
这里 T 架下 \(e_i,M\) 的模为 \(O(\Lambda)\)，二阶 T 项最多含三个这种向量。将无迹部分沿 v 分解，任三维无迹对称阵 \(K\) 有 \(|Kv|^2\le (2/3)|K|^2\) 对 \(|v|\le1\) 成立。故 \(|\nabla\log\Lambda|^2\le (3/4)|k|^2+C(\Lambda^2+\tau^2)\)；吸收交叉项即得 (2)。

**全盘上界。** 在前稿的固定光滑盒，对任一固定光滑 T 有
\[
                          \sup_{S_\tau}\Lambda\le C_g\tau
                         \qquad(\tau\ge1).                       \tag{3}
\]
边圈由前稿 §5 的上比较面支持，\(f_\tau\le f_{\tau^{-2}}\)，两者边值相同。由该稿 (5) 的下比较面 \(f_\tau\) 又在另一张严格类空的近零面之上，两张帽在侧边可都取 \(u=0\)。具体在每个中心附近使 \(C_0=0\)。故 \(w_{\tau,r}(0,z)\) 介于 \(c\tau^{-2}\) 和 \(C\tau^{-2}\) 之间，有限覆盖即可。另一方向导数在边为零，故有边界角上界。内点取 \(T=-\nabla t/|\nabla t|\)，最大化 \(\log\Lambda+A t\)。在内极大 \( |\nabla^h\log\Lambda|^2=A^2|\nabla^h t|^2\ge c_1 A^2(\Lambda^2-1)\)，且 \(|\Delta_h t|\le C(\Lambda^2+\tau\Lambda)\)。在 (2) 取固定充分大的 A 得 (3)，换固定 T 只差常数。

**局部紧性。** 同一论证给光滑收敛背景中，收缩有界的光滑类空图一致收敛到一张光滑严格类空图时，在内紧盘有统一角上界。若含共同光滑边界，边界本身已有统一角界且边值光滑受控，则到边也成立。给简证。在极限接点取真坐标近直，使极限片水平相切，\((t,x)\) 以接点为零。小固定 R 时近似片在 \(|x|\le R\) 上位于 \(|t|\le R/100\)。令
\[
                   \zeta=R^2/2+4Rt-|x|^2 .
\]
在图上的正部紧支到侧筒以前，\(d\zeta\) 一致类时，T 架的大小约 R。若 \(\Lambda\) 超过固定大常数，则 \(|\nabla^h\zeta|^2\ge cR^2\Lambda^2\)。且 \(|\Delta_h\zeta|\le C\Lambda^2\)（R 取小，\(\tau\) 有界）。在 \(\zeta^p\Lambda\) 的内极大处用 (2)，有
\[
    0\ge (cp^2-p)\frac{|\nabla^h\zeta|^2}{\zeta^2}
                        -C(\Lambda^2+\tau^2)-Cp\Lambda^2/\zeta .
\]
固定充分大的 p 即排除高角极大。若极大在真实盘边，则用已给边界角。由此在中心附近一致椭圆，标准类空图的椭圆正则性及光滑边界估计给全阶局部收敛。所有估计只在光滑坐标有效，未引用真实弱顶上的二阶导数界。

## 3　沿单条实射线的光学缩放

固定 \(z_0\)，分别缩放横向和光时
\[
             u=s^2 U,\quad z=z_0+s Z,\qquad
                  g_s=s^{-2}g \text{ 在新坐标中读取}.
\]
在每个 \(0\le r<c(z_0)\) 的紧子区间，\(U,Z\) 有界集上，
\[
    g_s\longrightarrow g_*=-2dU\,dr+
                      \gamma_{AB}(r,z_0)dZ^A dZ^B,\qquad
    S_{1/s}\longrightarrow \{U=-W(r,z_0)\}                      \tag{4}
\]
均为 \(C^\infty_{\rm loc}\)，包括 \(r=0\) 的起边。这是以真实光学参数作的平面波极限，片在缩放后收缩为 1。背景收敛用 \(g_{rr}=g_{rA}=0,\ g_{ru}(0,r,z)=-1\) 与光滑性；盘先由前稿得图函数一致收敛。极限图因 \(W'=1/(2a^2)>0\) 严格类空，改用 \(U+r\) 作时间、\(r-U,Z\) 作空间得到同样的局部一致图收敛。理由是沿原 \(r\) 的正向，盘投影到 \(r-U\) 严格递增（投影核为类时），极限映射有严格正导数。起边用 §2 已证两侧斜率界保证缩放后边界角有界。光学坐标中的边圈在新坐标仍为 \(U=r=0\)，为固定的光滑边。于是局部紧性适用。若 \(z_0\) 随 s 趋向某个严格割前参数，同理成立。

令 \(\mathcal X=\frac12\gamma^{-1}\partial_r\gamma\) 为真实屏形。极限单位法及单位纵向为
\[
      M_*=a\partial_r+\frac1{2a}\partial_U,\qquad
      e_*=a\partial_r-\frac1{2a}\partial_U ,
\]
归一诱导度量及收缩算子在纵横正交分解下为
\[
         h_*=a^{-2}dr^2+\gamma,\qquad
         B_*=\begin{pmatrix}-a'&0\\0&-a\mathcal X\end{pmatrix},
                  \quad -a'=1+a\theta .                         \tag{5}
\]
于是回原坐标 \(sM\to aL\)。特别片标量曲率的真空归一极限为
\[
          \lim_{\tau\to\infty}\frac{R(h_\tau)}{\tau^2}
                =2a\theta+a^2(\theta^2+|\mathcal X|^2).          \tag{6}
\]
该式在每个严格割前点给出符号，不要求管末能连续选割迹。

## 4　全参数的 lapse 极限

在 (4) 同一缩放中有 \(C^\infty_{\rm loc}\) 收敛
\[
                    N\ \longrightarrow\ N_*(r)
                        =2a(r) W(r)
                        =a(r)\int_0^r a(v)^{-2}dv .              \tag{7}
\]
为简洁省略 \(z_0\)。由 (1)、(4) 可取子列，极限在 \(0\le r<c,\ Z\in\mathbb R^2\) 满足
\[
       (-\Delta_{h_*}+|B_*|^2)n=1,\qquad n|_{r=0}=0,\qquad
                            0\le n\le3 .
\]
这是有界解中唯一的。确实 \(J(r)\sim C(c-r)^m\)，其中 \(m=0,1,2\) 是端点的屏 Jacobi 亏秩。亏秩时，Jacobi 核经导数单射到末像的正交补，由 Wronskian 对称性和 ODE 唯一性知是同构；故恰为 m 阶。于是 \(a\sim(c-r)/(m+1)\)，\(h_*\) 在该端完整。取 \(\sigma=\int_0^r a^{-1}dv\)，有 \(\sigma\to\infty,\ |\nabla\sigma|=1,\ \Delta\sigma=a\theta\) 有界。后一句用 \(J=(c-r)^m(C+O(c-r))\) 的光滑展开。对小固定 \(\epsilon>0\)，\(e^{\epsilon\sigma}\) 是 \(-\Delta_{h_*}+|B_*|^2\) 的正上障碍，因 \(|B_*|^2\ge1/3\)。在任一有限 \(\sigma\) 截带上无穷横向的比较可另加任意小倍 \(C_{\rm 带}+|Z|^2\)，取 C 足够大，先作紧域比较再消去。对有界解之差在末口 \(R\) 用 \(C e^{\epsilon(\sigma-R)}\) 比较，令 R 趋无穷即得唯一。

检验 (7)，有 \(aN_*'=a'N_*+1\)，\(\theta'=-|\mathcal X|^2\) 由真空，且 \(-a'-a\theta=1\)。因而 \(-\Delta_{h_*}N_*+|B_*|^2N_*=1\)。它满足边值，且在 \(r\uparrow c\) 趋向 \(m+1\)，故有界，给所需全参数极限。此法不对一个仅知零阶收敛的公式直接取 \(\tau\) 导数。

## 5　全盘的实际应力

对任一光滑测试二张量 Q，
\[
     \lim_{\tau\to\infty}\frac1\tau\int_{S_\tau} Q(M,M)dV_{h_\tau}
      =\int_S\!\int_0^{c(z)} a(r,z)Q(L,L)J(r,z)\,dr\,dA_S(z) .   \tag{8}
\]
没有额外割口测度。确实 \(dV_{h_\tau}=\sqrt{|\det g|}dx/[-g(M,\partial_t)]\)，用 (3) 得一致有界的图底密度。帽上割点的底测度为零，多支点由 Lipschitz 可微性，焦点用 Sard。逐点用 (4)、(5) 及光学余面积
\(\sqrt{|\det g|}dx=-g(L,\partial_t)J\,dr\,dA_S\) 即证。

**注意。** 真盘的应力极限不等于归一面积的极限。后者在平滑两支相遇处有对数级的集中，另稿计算。这里的 \(S_\tau\) 不是单个真实逃逸顶的一族全球 Cauchy 面，把其光滑盒结论传到一般弱顶仍须处理双参数。
