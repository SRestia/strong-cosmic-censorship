# R7 A　任意可测零支上的有号退后与陡峭钟

**阅读顺序。** 先看 §9 定理 9 的 (45)、(48) 和 §10 的 (50)–(52)。这些结果只在有正质量的可测零支或有界占据弧族上产生实际约束，不要求物理钟到顶有能量界。关键上游是 [主攻 R15-J (20)–(26)](../OP56-025-GPT标准轮-20261227/R15-J.md) 的比较面，所用形式也见 [该席续稿 (33)](../OP56-025-GPT标准轮-20261227/R15-J-续.md)。本稿 §§2–6 给另一条单窗传递，§7 实际时距以每条路径在同一尺度上固定一个物理内点，§§8–9 再作长窗分部。与主攻组的独立重合见 §9.3 末段。

UTC 2026-12-27，R7。原题、全阶小 o 加权光滑 X 和双向量词见 [R1 题面](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)。本稿不对延拓侧加方程。以下是局部分析，尚未得到一般出口所需的钟，更未得原题泛型结论。

## 1　结论及依赖

用 [R6-A §2](R6-A.md) 和 [主攻 R14-L 续 §9](../OP56-025-GPT标准轮-20261227/R14-L-续.md) 的原光滑图。内侧是 $t<f(z)$，$f$ 为 Lipschitz，内侧光滑真空，至顶 $g\in C^0\cap W^{1,2}$ 连续非退化，$dt,\partial_t$ 一致类时，$\partial_t$ 未来向。记
\[
 w=f(z)-t,\quad J=\sqrt{|\det g|},\quad G=Jg^{-1},\quad
 p=Df,\quad \nu=p\,dz-dt,\quad
 X=(G(0)\nu)^{\rm sp},\quad C(w)=G(w)[\nu,\nu],\quad C_0=C(0)\le0 .
\]
原分量均只与新自变量复合。设
\[
             0\le m\le1,\qquad m C_0=0,\qquad
             \operatorname{div}(mX)\in\mathcal M_{\rm loc}.       \tag{1}
\]
$X$ 的符号与主攻 J 一致。

**局部结论。** 设 $T$ 在物理内局部 Lipschitz，向未来递增且 $-g^{-1}(dT,dT)\ge1$。若 $h\in W^{1,2}_{\rm loc}$ 且 $mX\cdot Dh\le0$ 几乎处处，则
\[
 m\,dz\left\{z:\lim_{w\downarrow0}T(f(z)-w,z)=h(z),\
               \int_0^{w_0}|T_t(f(z)-w,z)|^2dw<\infty\right\}=0 . \tag{2}
\]
其中 $w_0$ 可在每个内盘取小。尤其 $h$ 可以是常数。在原题应用中 [主攻 R14-J 命题 1](../OP56-025-GPT标准轮-20261227/R14-J.md) 的初影无界、年龄无界两种实际可见示性均满足 (1)，并不预设它们非零。

这里使用**主攻组正在独立推进的上游比较面** [R15-J §§2、4.1–4.2](../OP56-025-GPT标准轮-20261227/R15-J.md) 的 (20)–(26)，下文完整列出所用输入。取稿时该组已写至 (27)。未把比较面本身计作本席结果。以下从其比较面到 (2) 的做法，是在 [R8-F (52)](../OP56-025-GPT标准轮-20261227/R8-F.md) 之后只移动屏幕通量的下端。每个真实深度 $u$ 都使用退后量 $f-f_b+\xi D$，在 $\xi$ 上用**总质量一、首矩零**的有号权。这样未带生成方向导数的通量只剩 $f-f_b$ 乘定深读数，而非高度 $D$ 乘读数。随 $u$ 而变的方向原函数可在调和和发散的尺度集上用 [R6-L §5.4](R6-L.md) 的两次分部。无需 [R6-A (15)、(27)](R6-A.md) 或 [R6-L (17)、(28)](R6-L.md) 的斜率、距离附加条件。

## 2　逐盒尺度与输入

以下均在预留了固定内余量的底盘做。令 $\lambda=2^{-n}$，$r=\lambda e^y$，$|y|\le L$。空间尺度 $d=2^{-j}$ 从足够小的固定 $d_0$ 至 $\lambda$。对每个输出点 $x$，平移后将原时空坐标同时除以 $d$，分量取复合，长度与导数在此盒中按放大单位计算。读数 $r$ 在盒中记成 $s=r/d$。放大后仍记输入点为 $z$，体一阶量为 $g_1=|\partial g|$，含缩放因子 $d$。积分在固定放大球及其所需的稍大球内。$D_z$ 总在相应图深度不变时取。对 $x$ 的导数也按放大单位，若说固定输入点，是固定其原坐标，绝不让输入点跟随输出中心平移。

### 2.1　数据与成本

由 R15-J 上列公式，给每尺度取光滑参数，包含矩阵 $G_*$、斜率 $p_*$ 和
\[
 n_* = p_*\,dz-dt,\quad G_*[n_*,n_*]=0,\qquad
 V=g_*^{-1}n_*,\quad Y=(G_* n_*)^{\rm sp}=J_* V^{\rm sp} .
\]
这些零平面关系只在下述好盒要求。另有误差 $\alpha=\alpha_d(x)$ 和 Lipschitz 高度 $D=D_d(x)$。$\alpha$ 取该稿未截顶的 (20) 的平方根至固定常数倍。以下 $D$ 作为标量时总指该高度，导数带下标或作用对象。好盒取 $D$ 小于固定工作上界，坏盒可用平滑截断，后文说明。好盒上
\[
\begin{split}
 &\|p-p_*\|_2+\|G(0)-G_*\|_2+
       \|g_1\|_{L^2(0<w<C)}\lesssim\alpha,\qquad
   |\partial_x(G_*,p_*)|\lesssim\alpha,\qquad \alpha\lesssim D,\\
 &|\partial_x D|\lesssim D,\qquad |Y\cdot\partial_x D|\lesssim D^2 .
\end{split}                                                       \tag{3}
\]
$C$ 是预先固定的大常数。若用到 $0<w<C+s$，将 $\alpha$ 放大为 $A=\alpha+\|g_1\|_{L^2(0<w<C+e^L\lambda/d)}$。仍用 $\alpha$ 估计顶资料和图误差。在所有盒置
\[
 \beta=\|G(0)-G_*\|_2+\int_0^{C+e^L\lambda/d}\|g_1(w)\|_2dw .
\]
坏盒只用第二项，此时可令第一项中的 $G_*$ 始终是 $G(0)$ 的光滑平均。按原底 $dx$ 积分，有
\[
\begin{split}
 &\sum_{d\ge\lambda}\frac1d \int m(A^2+|X-Y|^2)\,dx\lesssim_L n,
       \qquad \sum_{d\ge\lambda}\frac1d \int \beta^2\,dx\lesssim_L1,\\
 &\sum_{d\ge\lambda}\frac1d \int mD^3\,dx\lesssim n^2 .              \tag{4}
\end{split}
\]
第一行用 (20)–(22)、[R6-A (4)](R6-A.md)、普通半阶迹及深度分带的 Cauchy 几何卷积。$\beta$ 不能改用从零起的平方能量尾。第二行是 R15-J 引理 5，取 $Y$ 流的双侧上包络。参数在好域外作有界延拓，需要在坏盒处比较的核参数可在更大的好域内光滑插值到固定参数，导数保持有界。任何在过渡区的误差 $O_L(A^2+\beta)$ 都按坏盒支付，因为 $D\gtrsim1$ 时
\[
 \sum_d d^{-1}\int_{\{D\gtrsim1\}}m\beta
        \lesssim \left(\sum_d d^{-1}\int mD^3\right)^{1/2}
                 \left(\sum_d d^{-1}\int\beta^2\right)^{1/2}
        \lesssim_L n.                                               \tag{5}
\]

### 2.2　采用的比较面

按 R15-J (24)–(26) 取 $f_b=f_{b,x,d}(z)$。令 $b=f-f_b$，$\delta=D_z f_b-p_*$，$n_b=df_b-dt$。在放大单位、好盒内，
\[
\begin{split}
 & |b|\le D/2,\qquad \|b\|_2+\|D_z b\|_2\lesssim\alpha,\qquad
           \|\delta\|_\infty\lesssim1,\quad
           \|\delta\|_{H^{1/2}}\lesssim\alpha,\\
 & \|G(0)[n_b,n_b]\|_2\lesssim\alpha\sqrt D,\\
 & |\partial_x(b+\xi D)|\lesssim D,\qquad
         |Y\cdot\partial_x(b+\xi D)|\lesssim D^2
                         \quad (1\le\xi\le2).                      \tag{6}
\end{split}
\]
第一式将该稿高度的大常数固定得足够大即可。特别，最后一行的输出点变化适用于同一个 $f_b$ 的全部 $\xi$，且 $\delta$ 不含 $D_z D$。该稿构造用 $f_b=\psi*f-(q^h)_D$，$q^h$ 由真空双散度和常系数椭圆基本解构造。这里若只给 $G(0)$ 的普通半阶迹、直接取切平面，未必有第二行的增益，不能删去这条输入。

### 2.3　移动的薄层

置 $s_0=\lambda/d$，取
\[
 M_d(x)=D\,\fint_{B_C(x)}
  \left(\int_0^{C D}g_1(w,z)\,dw+
     \sum_{k\ge0}2^{-k}\int_0^{C 2^k D}g_1(w,z)\,dw\right)dz ,       \tag{7}
\]
$B_C$ 仍为放大球，超出所需柱体的 $g_1$ 可置零。若 $s=e^y s_0$，任取 $u\in[0,s]$ 后所用区间 $[u,u+C D]$，则
\[
 \sup_{|y|\le L} D\fint_{B_C}\fint_0^s\int_u^{u+C D}g_1(w,z)\,dw\,du\,dz
                \lesssim M_d(x),\qquad
        \sum_d d^{-1}\int m M_d\,dx\lesssim n .                    \tag{8}
\]
第一式在 $s>D$ 时按 $2^kD\asymp s$，每个 w 在 u 平均中的份额至多 $CD/s$。第二式用 R15-J (27)，将其高度换成 $2^k D$，系数为 $2^{-2k}$，平方根成本为 $2^{3k/2}$ 倍，故可求和。该式也可直接作对偶。原单位下，设 $P_i$ 为半径 $C d_i$ 的球均，以任意高度 $H_i$ 定义 $v_i=d_i^{-1}P_i(m H_i\mathbf1_{\{w<C d_i H_i\}})$。当 $i\le j$ 时，用后一项的 w 长度、空间 Hölder 得
\[
 \langle v_i,v_j\rangle\lesssim(d_j/d_i)^{2/3}
       \left(\int mH_i^3/d_i\right)^{1/3}
       \left(\int mH_j^3/d_j\right)^{2/3}.
\]
几何求和后以体 $L^2$ 配对即得。

## 3　只移动屏幕通量

固定好盒。令 $T_0=-\partial_t$，$E_i=\partial_i+p_{*,i}\partial_t$。下标 $i,j$ 在本节指与常向量 $E_i,E_j$ 缩并，不随 z 动。真空通量取
\[
 Q^\gamma_{ab}=\Gamma^\gamma_{ab}-\delta^\gamma_b\partial_a\log J,
 \quad H_{ab}=\nu_\gamma Q^\gamma_{ab},\quad S^\ell_{ab}=Q^\ell_{ab},
 \quad\partial_w H_{ab}+D_\ell S^\ell_{ab}=O(g_1^2).
\]
$\ell$ 是原空间坐标，$D_\ell$ 在原图固定深度 w 下求导。下面用 $P=(H,S)$ 对 $2J_* T_0^a V^b$ 缩并，$V,\ J_*$ 均固定。对屏幕通量，用 [R8-F (48)、(67)](../OP56-025-GPT标准轮-20261227/R8-F.md) 的常基修正
\[
 U^w_{ij}=H_{ij}-L^\ell_{ij}(g,p_*)D_\ell g,\qquad
 U^\ell_{ij}=S^\ell_{ij}+L^\ell_{ij}(g,p_*)\partial_w g .
\]
此处 $L^\ell$ 对原分量导数作线性运算。确切地，令 $W=g^{-1}n_*$，$W^\ell$ 为其原空间分量，则
\[
 L^\ell_{ij}(g,p_*)D_\ell g
    =\tfrac12\big(W^\mu D_i g_{\mu j}
        +W^\mu D_j g_{\mu i}-W^\ell D_\ell g_{ij}\big).
\]
常下标从不求导。修正的混合导数交换，所以 $\operatorname{div}_{w,z}U=O(g_1^2)$，没有斜率导数。对张量下标只需作固定有界线性组合。记 $A_s h=s^{-1}\int_0^s h(u)\,du$。

本节证明对每个固定、光滑紧支盒核 $K(x-z)$，其有限阶导数有统一界，均有
\[
 (K*A_s U^w_{ij})(x)
 =-V^{\ell}\partial_{\ell}^{\rm ker}
       \int K(x-z)\int\rho(\xi)
                    \fint_0^s\!\big(g_{ij}(u+b+\xi D,z)-g_{ij}(u,z)\big)
                             du\,d\xi\,dz
       +O_L(A^2+M_d(x)).                                         \tag{9}
\]
$\partial^{\rm ker}$ **只打在核的平移变量上**，参数、基和比较面都固定。所有 $O_L$ 在 $|y|\le L$ 一致。取 $\rho\in C_c^\infty(1,2)$，实值，有
\[
                \int\rho=1,\qquad\int \xi\rho(\xi)d\xi=0 .       \tag{10}
\]
例如取 $(1,2)$ 内不同重心的两枚概率光滑帽的线性组合。这里无需 $\rho\ge0$。

### 3.1　新端面

写 $\Phi_\xi=b+\xi D$。从任意 $u>0$ 到 $u+\Phi_\xi$ 的通量等式为
\[
 U^w(u)=U'{}^w(u+\Phi_\xi)
          +D_\ell\int_u^{u+\Phi_\xi}U^\ell(w)\,dw
          -\int_u^{u+\Phi_\xi}\operatorname{div}U(w)\,dw ,          \tag{11}
\]
其中 $U'{}^w=U^w-D_\ell\Phi_\xi U^\ell$。这就是在 $t=f_b-\xi D-u$ 上以 $n_b$ 作法向、仍用常 $p_*$ 修正得到的径向分量，修正内 $D_\ell$ 改成了在新图上的切导 $D'_\ell$。式 (11) 对 Lipschitz 图由原坐标分部或先在内正带逼近得到。最后一项与核配对至多 $C_L A^2$。

断言
\[
 \fint_0^s\int_1^2
           \left|\int K(x-z) U'{}^w_{ij}(u+\Phi_\xi,z)\,dz\right|
                     d\xi\,du\ \lesssim_L A^2 .                   \tag{12}
\]
先核对代数。$n_b(E_i)=\delta_i$，任一常方向 $E_i$ 对原分量的导数等于 $D'_i+\delta_i\partial_w$。把 $W'=g^{-1}n_b$ 代入 Christoffel 公式，得
\[
\begin{split}
 n_{b,\gamma}Q^\gamma_{ij}
   ={}&\tfrac12(W'{}^\mu D'_i g_{\mu j}+W'{}^\mu D'_j g_{\mu i}
              -W'{}^\ell D'_\ell g_{ij})-\delta_j D'_i\log J\\
      &+\tfrac12(\delta_i W'{}^\mu\partial_w g_{\mu j}
           +\delta_j W'{}^\mu\partial_w g_{\mu i}
           -g^{-1}[n_b,n_b]\partial_w g_{ij})
              -\delta_i\delta_j\partial_w\log J .
\end{split}
\]
令 $H'_{T_0 i}=n_{b,\gamma}Q^\gamma_{T_0 i}$，其主法导项为 $\tfrac12 W'{}^\mu\partial_w g_{\mu i}$，其余法导系数为 $O(|\delta|+|g^{-1}[n_b,n_b]|)$。因此减去修正后的 $U'{}^w$ 等于
\[
 \delta_i H'_{T_0 j}+\delta_j H'_{T_0 i}
        +\sum c^{k,\ell,ab}\delta_k D'_\ell g_{ab}
        +O\!\left((|\delta|^2+|G[n_b,n_b]|
                              +|\delta|\,|g-g_*|)g_1\right) .      \tag{13}
\]
$c$ 为冻结常系数。这里所有修正系数差先在当前 g 处比较 $W'-W$，其正好线性依赖 $\delta$，然后才将线性项的 g 换为 $g_*$。

前两项按**真实法向通量**估计。对每个 $u,\xi$，取迹为 $K\delta_i$、在新图下方固定单位厚度内紧支于侧和底的测试，其 $W^{1,2}$ 范数 $\lesssim\alpha$、$L^\infty$ 范数 $\lesssim1$。由 (6) 可以取切向普通正核按深度平滑再乘帽。以该测试对 $Q_{T_0 j}$ 分部，代价 $\lesssim A\alpha+A^2$，没有对 $H'$ 预设点态界。第三项用新图上 $g-g_*$ 的 $H^{1/2}$ 迹范数 $\lesssim_L A$ 与 $\delta$ 的半阶对偶。此迹估计由新图下固定厚度柱的 $W^{1,2}$ 界给出，零阶项由原顶差及竖线积分控制，比较面 Lipschitz 常数一致。

对余项，$u+\Phi_\xi$ 的平均密度至多 $C/(D+s)$，支于 $(0,C(D+s))$。故 $g_1$ 在 $dz\,d\xi\,du/s$ 下的二次模至多 $C A/\sqrt{D+s}$。$|\delta|^2$、$|\delta||g(0)-g_*|$ 在 z 的二次模均至多 $C\alpha^{3/2}$，用 $H^{1/2}\subset L^3$、一致有界及普通迹。$G(0)[n_b,n_b]$ 用 (6) 第二行。原顶到该层的度量差有二次模 $O(\sqrt{D+s}\,A)$。因 $\alpha\lesssim D$，逐项 Cauchy 即得 (12)。尤其 (12) 不要求 $s$ 小于 D。

### 3.2　体通量及首矩抵消

在积分段内，$U^\ell$ 中的零阶系数可在 $(g_*,p_*)$ 冻结，实际切导与固定标架切导差 $O(|p-p_*|g_1)$。所有这类误差在核的一次导数下总计 $\lesssim_L A^2$，由 (3) 和体 Cauchy。冻结时
\[
 U^\ell_{ij,\rm lin}
     =-V^\ell\partial_w g_{ij}
          +\delta_i^\ell H_{T_0 j,\rm lin}
          +\delta_j^\ell H_{T_0 i,\rm lin}
          +\text{常系数切导}.                                    \tag{14}
\]
这里 $\delta_i^\ell$ 是 Kronecker 符号。实际 $S^\ell_{ij}$ 给 $-\tfrac12 V^\ell\partial_w g_{ij}$，修正给另一半及 $\tfrac12\delta_i^\ell V^\mu\partial_w g_{\mu j}$ 和交换项，后者正可用 $H_{T_0 j,\rm lin}$ 加切导代入。将两个 H 换回真实 $H_{T_0 j},H_{T_0 i}$ 仍只付体误差 $O_L(A^2)$。首项径向积分就是 (9) 主项。

对 (14) 余下任一标量 $Z$，有分解
\[
 Z(w,z)=Z_1(z)+D_\ell B^\ell_w(z)+E_w(z),\qquad
 \|Z_1\|_2+\|\sup_w|B_w|\|_2\lesssim_L\beta,\quad
 \|\sup_w|E_w|\|_1\lesssim_L A^2,\qquad
 |B_w-B_u|\lesssim\int_u^w g_1(v,z)dv\quad (w\ge u).             \tag{15}
\]
若 $Z=H_{T_0 j}$，即把真实散度传到深度 $[1,2]$ 的平均，$B_w$ 为 $S_{T_0 j}$ 的有号径向原函数，$E_w$ 为体源项。若是 $D_\ell g$，用 $B_w=g(w)-g_*$ 即可。接下来在 $[u,u+\Phi_\xi]$ 积分，再以 (10) 合成。有
\[
\begin{split}
 \int\rho(\xi)\int_u^{u+\Phi_\xi} Z_1\,dw\,d\xi&=b Z_1,\\
 \int\rho(\xi)\int_u^{u+\Phi_\xi} B_w\,dw\,d\xi&=b B_u+R,\qquad
 |R|\lesssim D\int_u^{u+C D}g_1(w,z)dw .
\end{split}
\]
对 $D_\ell B_w$ 的变上限分部还出
$-D_\ell b\int\rho(\xi)B^\ell_{u+\Phi_\xi}d\xi$，因为 D 只依赖 x。与核的一次或二次导配对，$b,D_z b$ 由 (6) 所付都是 $O_L(\alpha\beta)$，$E_w$ 直接付 $O_L(A^2)$，R 在 u 上作均值后由 (8) 控制。这证明 (9)。若只取正权，这里会多出 $D\beta$，(4) 对这种积没有所需的求和界。

## 4　紧支核与实际读数

### 4.1　核的选择

在好盒的常标架取 $R=T_0-g_*(T_0,T_0)V/2$ 及两个正交单位屏幕向量 $e_A$。令
\[
 B_d=V^{\rm sp}(V^{\rm sp})^t+\sum_A e_A^{\rm sp}(e_A^{\rm sp})^t .
\]
这不依赖屏幕基，光滑、一致正定，$B_d[\zeta,\zeta]$ 即 R8-F (50)–(52) 的分母。其余算子可在紧参数域取有限个光滑标架片及单位分解。$B_d$ 可直接由未作零投影的平滑参数 $(G_d,p_d)$ 经固定光滑映射得到，在近零域先投影，其外与固定正定阵插值。由 R15-J (20) 的正核及平滑参数方差，回原单位有
\[
   d|\partial_x B_d|\lesssim\alpha_d,\qquad
        |B_d-B_{2d}|\lesssim \alpha_{2d}.                          \tag{16}
\]
第二式用两个相邻尺度核密度受较大尺度常数倍支配。坏盒允许先按 (5) 付费。

取径向概率帽 $\kappa(h)=c\exp[-1/(1-|h|^2)]\mathbf1_{\{|h|<1\}}$。记
\[
 \kappa_{B,d}(h)=d^{-3}(\det B)^{-1/2}\kappa(B^{-1/2}h/d),\quad
 \Delta_{B,d}=\kappa_{B,d}-\kappa_{B,2d},\qquad
     \bar a(x)=\int\kappa_{B_\lambda(x),\lambda}(x-z)a(z)\,dz.
\]
对固定 B，$\Delta_{B,d}=B:D^2 K_{B,d}$，$K_{B,d}$ 为径向 Newton 势线性变换，因右端总质量为零而紧支。放大单位中各固定次空间、参数导数均一致有界。R8-F (50)、(52) 的乘子与 $\Delta_{B,d}$ 的合成全部是**紧支光滑核**。具体在清去 $B:D^2$ 后，(50) 的动量项为一次符号乘动量散度，所剩多项式含沿 V 的因子，除去后是一次符号乘一阶输入；(52) 的屏幕项是二次符号乘 $\operatorname{div}_z U$，所剩除去 V 后是二次符号乘一阶输入。纯切向项直接留一个切导在输入上，无需再除以欧氏频率。$T_0$ 代替 R 在 (52) 中多出的动量项亦按 [R8-F §13.2](../OP56-025-GPT标准轮-20261227/R8-F.md) 同样处理。故放大单位下只用 $K_{B,1}$ 有限阶导核。下面卷积先对固定参数作，再代入输出点参数。

### 4.2　从原读数到方向导数

令
\[
 F(r,z)=\frac{C(r,z)-C_0(z)}{r}.
\]
按 [R14-L 续 (39)](../OP56-025-GPT标准轮-20261227/R14-L-续.md)，$\bar F$ 可以先换成 $-2J(x)V(x)^b\,\overline{A_r H_{T_0 b}}$，此处 $J(x),V(x)$ 用真实顶数据，$A_r$ 在原长度单位。误差在 $L^1(m\,dx;L^\infty_y)$ 为 $O_L(1)$。确实代数误差为
\[
 (|G(w,z)-G(0,x)|+|p(z)-p(x)|+|C_0(z)|)\,g_1(w,z)
\]
的深度平均和空间卷积，此式中 $g_1$ 用原单位。$|C_0|^2\lesssim |C_0|$，故由 [R6-A (4)](R6-A.md)、普通迹及竖向 Cauchy 得证。此步只冻结一个向量，未把 $\nu$ 从真实 $H$ 的上标缩并中取走。

将最细核写成 $\Delta_{B_d,d}$ 之和、一个固定粗核及相邻 $B_d$ 变动的差核。对任何放大单位下固定有界光滑盒核，有
\[
                   |K*A_s H_{T_0 b}|\lesssim_L\beta+A^2 .          \tag{17}
\]
这是 (15) 直接与核配对，不用 (6)，对坏盒也成立。故固定粗核只付常数；由 (16)、(4) 和 Cauchy，相邻参数变动与把真实输出向量换成该尺度 $2J_*V^b$ 的代价合计 $\lesssim_L n$。这里乘 $A^2$ 的参数差只取一致有界，乘 $\beta$ 的向量差用尺度上 $m$ 加权平方误差，其 $d^{-1}$ 和为 $O_L(n)$，同 (4) 的 $X-Y$，时间分量用相同的平滑方差。坏盒按 (5)、(17) 支付。可将各带余下的方向原函数乘 $\zeta_0(D)$，它在好盒小高度部分为一、工作上界以前已为零，截掉部分均按坏盒处理。以下只写好盒。

回到该盒放大单位，令 $I_a Z=\int_0^a(1-w/a)Z(w)dw$，$\Delta=\Delta_{B_d,1}$。恒有
\[
 A_s P^w=A_1 P^w+D_\ell (I_1-I_s)P^\ell
                        -(I_1-I_s)\operatorname{div}P .            \tag{18}
\]
这是两次实际正层间的平均，$I_1-I_s$ 在零点消失，无需任何通量迹。对 U 同样。对 $\Delta$ 这一带，将 (18) 第一项冻结后用 R8-F (50)，第二项冻结后用 (52)。再把动量和 U 换回**真实原图通量**。以下四类误差各至多 $C_L A^2$。

1. $A_1$ 的平均或 $I_1-I_s$ 的径向积分下，用 $(g_*,p_*)$ 与真实 $(g(w,z),p(z))$ 互换。核和一阶导核一致有界，实际切导和常基切导的差为 $O(|p-p_*|g_1)$。其余系数差同理，体 Cauchy 即得。
2. 实际动量项用 R8-F (68)，投影向量取常值 $E_i$，故动量散度由 $g_1^2$ 控制。用的是正层平均或有界径向权，未取切向一阶量的迹。
3. $P,U$ 的体源按 $g_1^2$ 积分。
4. 在 $D_\ell(I_1-I_s)U^\ell$ 中用 (18) 的 U 版本换成 $A_s U^w-A_1 U^w$ 和体源。$A_1 U^w$ 在冻结时径向量为零，故仍按第一条支付。只有 $A_s U^w$ 不能直接冻结。

所余 $A_s U^w$ 乘 $\Delta\mathcal M_0$，其中 $\mathcal M_0$ 是 (52) 中的屏幕乘子。对它正好可以用 (9)。这样 $-\Delta A_s P^w$ 到 $O_L(A^2+M_d)$ 等于 $Y\cdot\partial^{\rm ker} q_d$，其中 $q_d$ 是下列三项的和，未写由有限片产生的求和号，
\[
\begin{split}
 &-\Delta\mathcal L_{-1} A_1 H_{\rm lin},\\
 &-\Delta\mathcal L_0 (I_1-I_s)H_{\rm lin},\\
 &+J_*^{-1}(\Delta\mathcal M_0)^{ij}
    \left[\int \rho(\xi)\fint_0^s
        (g_{ij}(u+b+\xi D,z)-g_{ij}(u,z))du\,d\xi\right] .          \tag{19}
\end{split}
\]
此处 $H_{\rm lin}$ 指 R8-F (50)、(52) 的线性一阶输入，即原分量在 $(w,z)$ 中的一阶导数，常基变换放在参数端。第三行记法表示对中括号作空间核积分，$b$ 依赖输入 z 和输出 x。正号来自 (9) 的负号及目标 $-\Delta A_s P^w$，而 $J_*^{-1}$ 来自 $V^{\rm sp}=Y/J_*$。

### 4.3　从核导数到全导数

将 $q_d$ 乘前述 $\zeta_0(D)$，沿用原记号。空间梯度在本段先按放大单位取。令
\[
 B_{\rm int}(x)=\fint_{B_C(x)}\int_0^{C+e^L\lambda/d}g_1(w,z)\,dw\,dz .
\]
从 (19) 直接有
\[
 \sup_y (|q_d|+|\partial_x q_d|)\lesssim_L B_{\rm int}\lesssim_L\beta,
       \qquad \sup_y|q_d|\lesssim_L1 .                            \tag{20}
\]
第一式的全导数需注意比较面。穿过 $\rho$ 的平均时
\[
 D\int_1^2g_1(u+b+\xi D,z)\,d\xi
                      \le\int_u^{u+C D}g_1(w,z)\,dw .
\]
配 (6) 的 $O(D)$ 普通导数即得。其余参数导数一致有界。第二式在前两行把法导对 w 分部、切导移到核上，最后一行只用度量有界。

将 $Y\cdot\partial^{\rm ker}$ 改成 $X(x)\cdot\partial_x$。先在 Y 下打到 $(G_*,p_*)$，只付 $C_L\alpha\beta$。打到比较面，由 $|Y\cdot\partial_x(b+\xi D)|\lesssim D^2$，代价至多 $C M_d(x)$，多出的一次 D 正好留给 (8)。打到 $\zeta_0$ 的代价限在 (5) 的过渡区。最后换 X 时按 (20) 付 $C_L|X-Y|\beta$。全部换回原尺度后乘 $d^{-1}$，按 (4)、(5)、(8) 求和即得
\[
 \int m(x)\sup_{|y|\le L}
 \left|\bar F(\lambda e^y,x)
            - X(x)\cdot D_x\sum_{d\ge\lambda}q_d(y,x)\right|dx
                               \lesssim_L n .                     \tag{21}
\]
式中 $D_x$ 已是原长度的全导数。固定 n 时涉及的比较面和高度只须 Lipschitz。对 $y$ 用正深均值，对 $x$ 的导数始终由核、参数和离顶严格正距的比较面承担。上述公式可先在正下限操作再取极限。

## 5　主原函数及其读数变化

令
\[
   G_n(x)=\sum_d q_d(0,x),\qquad
   R_n(y,x)=\sum_d(q_d(y,x)-q_d(0,x)).
\]
这里 0 是 $y=0$，即实际正深度 $\lambda$。下列估计均在原长度单位。

### 5.1　主项的截止不依赖 L

令 $g_1(w,z)$ 恢复成原坐标一阶模，$a_d=d^{-1/2}\int_0^{C d}\|g_1(w)\|_2dw$，常数 C 对 $y=0$ 固定。则 $\sum_d a_d^2\lesssim1$。由 (20) 的空间局部平均界，若 $Q$ 为边长 d 的二进方块，$\pi(Q)\le d^2$，则
\[
 \sum_{\ell(Q)=d}\pi(Q)\sup_Q |q_d(0,\cdot)|^2\lesssim a_d^2,\quad
          \|D_x q_d(0,\cdot)\|_2\lesssim d^{-1/2}a_d.
\]
第一式只需把球均放大到含 Q 的定倍球再用 Jensen，不需对 Lipschitz 高度作第二次微分。故 [R14-G 引理 5](../OP56-025-GPT标准轮-20261227/R14-G.md) 的有限树覆盖原样适用。任给漏失体积 $\eta>0$ 和固定内支光滑 $0\le\chi_0\le1$，有 Lipschitz $0\le\chi_n\le\chi_0$，在除 $\eta$ 体积以外等于 $\chi_0$，且
\[
 |G_n|\le K_\eta\quad(\chi_n>0),\qquad
 \int |D\chi_n|+\lambda\int|D\chi_n|^2\lesssim_\eta n,\qquad
                 \sqrt\lambda\|DG_n\|_2\lesssim1 .                 \tag{22}
\]
该覆盖可取每组 $k\le j<2k$ 的最细方块为见证，$k$ 取二幂，阈值 $k^{-1}+\sqrt{k/n}$。所选祖先方块边长下界是 $\lambda$，正是第二项所需。$K_\eta$ 与 L 无关，先定它再取固定 $L>K_\eta+5$。

### 5.2　变化部分不必对每个 n 有相同的平方界

令
\[
       c_n=\lambda^{-1/2}\int_0^{w_0}
                  \min(1,\lambda/w)\|g_1(w,\cdot)\|_2dw .
\]
按深度 $2^{-k}$ 分带后，$c_n$ 由各带 $L^2$ 模与 $2^{-|n-k|/2}$ 的卷积支配，故 $\sum c_n^2<\infty$。有
\[
 \|R_n\|_\infty\lesssim_L n,\qquad
 \left\|\sup_y(|R_n|+|\partial_y R_n|)\right\|_2
                              \lesssim_L n\sqrt\lambda\,c_n .      \tag{23}
\]
第一式直接用 (20)。在 (19) 唯有 $I_s$ 和第三行随 y 变动。前者的差和 y 导均只用原深 $0<w<e^L\lambda$ 内的一阶量。第三行中未退后端的均值和 y 导也用同一区间。对退后端令 $a=d(b+\xi D)$，此处 b、D 仍按放大单位记。原深度均值 $r^{-1}\int_0^r g(u+a,z)du$ 随 y 的导数是末值减均值，与 $y=0$ 的差及该导数均被 $C_L\int_0^{e^L\lambda} g_1(w+a,z)dw$ 控制。按 $\xi$ 作绝对平均，任一原深度 $v$ 的权至多
\[
 C_L\min(1,\lambda/(dD))\mathbf1_{0<v<CdD+e^L\lambda}
                      \le C'_L\min(1,\lambda/v).
\]
故每带在空间求卷积前可用一个共同非负函数，二次模至多 $C_L\sqrt\lambda c_n$。各带核用定倍球均即可，三角不等式得证。取
\[
 \mathcal N=\{n:\sqrt n\,c_n\le1\},\quad
 \sum_{n\notin\mathcal N}1/n<\infty,\qquad
 \left\|\sup_y(|R_n|+|\partial_yR_n|)\right\|_2
                       \lesssim_L\sqrt{n\lambda}\quad(n\in\mathcal N).
                                                                    \tag{24}
\]
这个选列只在比较面随读数取正深平均后使用，不必将所有带的移动面用同一组参数表示。

## 6　椭球读数与钟

采用 [R14-L 续引理 7](../OP56-025-GPT标准轮-20261227/R14-L-续.md) 及 [R6-A §6](R6-A.md) 的输出点比较。为避免和盒中 s 混淆，以 $a=\varepsilon\sqrt{\lambda/n}$ 记时钟半宽，$0<\varepsilon<1$ 固定。取光滑 $h_n$ 在稍大内盘上 $\|h_n-h\|_{W^{1,2}}\le\lambda$。取光滑有界非减 $b_0$，其导数紧支且在 $[-1,1]$ 等于一。令
\[
 \Phi_x(y,z)= b_0((T(f(z)-r,z)-h_n(x))/a),\qquad
 A_x=a^{-1}b'_0((T(f(z)-r,z)-h_n(x))/a),
\]
$e=-\partial_r T>0$，$p_T=D_z T$ 在固定 r 求导。用 §4 的椭球均值，写 $\bar\Phi(y,x)=\overline{\Phi_x}$。对 $0\le\theta\le C$ 支在 $|y|<L$、$|\theta_y|\lesssim\sqrt\theta$，置
\[
 I=\int m(x)\int\theta\,\overline{A_x(1+|p_T|^2)/e}\,dy\,dx .
\]
则
\[
\begin{split}
 cI&\le\iint m\theta
       (2X\cdot D_x\bar\Phi+\bar F\,\partial_y\bar\Phi)
                 +C_L\big(n+\sqrt{n I}+\lambda/a\big),\\
 \left\|\sqrt{m\lambda}\int\sqrt\theta\,|D_x\bar\Phi|dy\right\|_2
       &\lesssim_L 1+\sqrt I+\sqrt\lambda/a,\qquad
            \int |\partial_y\bar\Phi|dy\lesssim1 .                  \tag{25}
\end{split}
\]
说明椭球与比较函数的改动，防止误用固定核估计。固定输出点 x 时应用该稿 (37)–(40)，变换 $z=x+\lambda B_\lambda(x)^{1/2}v$ 后，椭球有一致 Poincaré 界，且
$|\partial_z\kappa_{B,\lambda}|^2/\kappa_{B,\lambda}\lesssim\lambda^{-5}$。对值在 $L^1_y$ 中的 Poincaré，可用两点连线积分。$\kappa$ 对数凹，故
$\kappa(v)\kappa(v')\le C\kappa(tv+(1-t)v')$，分 $0\le t\le1/2$ 和另一半对系数较大的一端换元，Jensen 即得。特别 $W=\Phi_x-\bar\Phi$ 满足
\[
 \int m\,\overline{\left(\int\sqrt\theta\,|W|dy\right)^2}dx
                                                 \lesssim_L\lambda I .
\]
这里 $h_n$ 在输入点求导时完全固定，$D_z\Phi_x=A_x p_T$。如此得到 (36) 中导数先写成 $\overline{D_z\Phi_x}$ 的版本，(35) 用 R6-A (4) 即足。将其换成全导数时
\[
 D_x\bar\Phi=\overline{D_z\Phi_x}-Dh_n\,\overline{A_x}
                + (\partial_x B_\lambda)\int \partial_B\kappa_{B,\lambda}
                                                   \,W\,dz .
\]
比较项以 $a^{-1}\int m(X\cdot Dh_n)_+\lesssim\lambda/a$ 支付。末项以 $\int |\partial_B\kappa|^2/\kappa\lesssim1$、上列 W 的式子及 $\|\sqrt m\,\partial_x B_\lambda\|_2\lesssim\lambda^{-1/2}$ 支付 $C\sqrt I$，最后的单尺度界来自 (16) 和 R6-A (4)。估计 (25) 第二行时，末项只用 W 有界，比较项用 $\|Dh_n\|_2\lesssim1$，其余用 $\int\lambda A_x e\,dy\lesssim_L1$。逐线变差由单调性和正核直接得到。

取 $\theta=\chi_n^2\gamma(y-G_n/2)$，$\gamma$ 是非负光滑紧支平方，使其在 $\chi_n>0,\ 0\le y\le\log2$ 时取一，支撑在所取 L 的允许窗口内。由 (21)、(25) 以 $X\cdot D(G_n+R_n)$ 换 $\bar F$，只付 $C_L n$。$G_n$ 项沿 y 分部，$2X\cdot D\bar\Phi$ 沿 x 分部，用
$2X\cdot D\gamma+(X\cdot DG_n)\gamma'=0$，其余由 (1)、(22) 支付 $O_\eta(n)$。

对 $\iint\theta(mX\cdot D R_n)\bar\Phi_y$ 先在 x 分部。导数打到 $mX$ 时用 (23) 第一式、(25) 的逐线变差，即使散度奇异也只需 $O_L(n)$。打到 $\theta$ 时用 (22)、(24) 至多 $C_\eta n$。余下打到 $\bar\Phi_y$ 的项再沿 y 分部，成为
\[
      \iint m(\theta_y R_n+\theta\,\partial_y R_n)
                                     X\cdot D_x\bar\Phi .
\]
以 (24)、(25) 支付 $C_\eta\sqrt n(1+\sqrt I+\sqrt\lambda/a)$。所有分部均在固定 n 进行。正带上 $\bar\Phi_y$ 对 x 有连续代表，因为核及 $h_n$ 光滑，原钟及其导数只在固定输入点取值，正带内局部 Lipschitz。$R_n$ 等 Lipschitz 因子的测度分部可用一致及强一阶逼近。合并吸收后
\[
                       I\le C_\eta n/\varepsilon
                               \qquad(n\in\mathcal N).              \tag{26}
\]

若 (2) 失败，缩小到一批内紧底标号 E，$\int_E m>0$，$\chi_0=1$ 于 E，且竖向能量在 E 的普通底测度下总和有限。取 $\eta$ 足够小。椭球核虽依赖 x，仍是正的定倍球均上界，在 z 变量总质量为一。故任意固定 $L^1$ 函数的这种平均均在内盘强 $L^1$ 趋原函数，用连续逼近即可。特别配对测度 $m(x)\chi_n^2(x)\kappa_{B_\lambda(x),\lambda}(x-z)\,dx\,dz$ 落在 $z\in E,\ \chi_n(x)=1$ 上的质量有正下界，取 $\chi_0$ 在 E 的一个邻域恒一。其 z 边缘密度一致有界。$\|h_n-h\|_2\le\lambda$ 及
\[
 \iint \kappa_{B_\lambda(x),\lambda}(x-z)|h_n(x)-h_n(z)|^2\,dx\,dz
        \lesssim\lambda^2\|Dh_n\|_2^2=o(a^2)
\]
说明 $|h_n(x)-h(z)|>a/2$ 的配对质量趋零。在 $h(z)-T(f(z)-2\lambda,z)\le a/2$ 的保留配对上，$0\le y\le\log2$ 内有 $A_x=1/a$ 且 $\int e\,dy\lesssim a/\lambda$，故其在 I 的贡献至少为 $c\lambda/a^2=cn/\varepsilon^2$ 乘配对质量。由 (26) 取固定 $\varepsilon$ 足够小，每个大 $n\in\mathcal N$ 均有固定正底体积满足 $h(z)-T(f(z)-2\lambda,z)>a/2$。于是
\[
 \sum_n\lambda^{-1}\int_E |h(z)-T(f(z)-2\lambda,z)|^2\,dz
                 \gtrsim \varepsilon^2\sum_{n\in\mathcal N}1/n=\infty.
\]
但把竖线积分分深度二进带，Cauchy 后卷积核是 $2^{-|n-k|/2}$，上式受 E 上竖向平方能量总和控制。矛盾，证毕。∎

**截至此处的范围。** 已将方向原函数条件归至 R15-J 比较面 (20)–(26) 及已列原图真空恒等式。没有另设 $\operatorname{curl}(mp)$、$m$ 的分数光滑性、全盘类光或岔开支外的 $C_0/\operatorname{dist}$ 条件。仍不能把 (2) 用于任意出口而不先给出正质量可见支与符合符号、竖能的实际钟。对可见支上的真实年龄无穷也不能把年龄本身直接代入 h。

## 7　无需给钟的实际时距下界

本节直接用物理区的时距，去掉对时钟的存在性假设。对 $z$ 写 $q_a(z)=(f(z)-a,z)$，$P_z=\bigcup_{a>0}I^-_M(q_a(z))$，a 在图内取小即可。$M$ 为物理全局双曲发展，$d_M(q,P)=\sup_{p\in P}d_M(q,p)$ 可无穷。

取 [R14-J 定理 2](../OP56-025-GPT标准轮-20261227/R14-J.md) 的反推弧族，或更一般地取有限路径测度 $\Pi$，每条路径 $\gamma:\ell\mapsto x_\ell$ 在同一内紧盘，$0\le\ell\le l_0$。下列是所用条件，允许只对 $\Pi$ 几乎每条路径成立。
\[
\begin{gathered}
 \dot x_\ell=-X(x_\ell)/j_0(x_\ell),\quad C_0(x_\ell)=0,\quad
 0<c\le j_0(x_\ell)\le C\quad\text{几乎处处于弧时},\\
  m(x)\,dx=\int\!\int_0^{l_0}\delta_{x_\ell}\,
                 \frac{d\ell}{j_0(x_\ell)}\,d\Pi(\gamma),
                         \qquad \|m\|_\infty<\infty ,\\
                    P_{x_\ell}\subset P_{x_0}
                       \quad\text{在所有弧时}.                    \tag{27}
\end{gathered}
\]
路径 Lipschitz。真实可见弧取 $j_0=G^{ta}(0)\nu_a$，只需该稿的固定起时包含。$\Pi$ 可作常数缩放使 $m\le1$。轨迹分部直接给
$\int mX\cdot D\varphi=\int(\varphi(x_0)-\varphi(x_{l_0}))d\Pi$，所以满足 (1)。

**命题 7。** 在 (27) 下，对 $d\Pi\,d\ell$ 几乎处处有
\[
       \int_0^{a_0}
         \frac{d_M(q_a(x_\ell),P_{x_0})^2}{a^2}\,da=\infty .        \tag{28}
\]
特别在 $P_{x_\ell}=P_{x_0}$ 处，得到同一个真实过去下
\[
        \int_0^{a_0}D_{\rm ret}(a,x_\ell)^2\,\frac{da}{a^2}=\infty,
             \qquad D_{\rm ret}(a,x)=d_M(q_a(x),P_x).              \tag{29}
\]
同一论证给任意指定的固定较早弧时作反推起点。因而对 R14-J 的实际压缩弧，在几乎每条弧上，**凡有正长度子段几乎处处保持同一真实过去，该子段几乎每点都满足 (29)**。不同路径的过去可以全部互异。

### 7.1　弧上选一个内点，全部读数共用

先解释空间均值和 y 带的余量。沿用 §5 选定的 $G_n$、$K_\eta$、$L>K_\eta+5$。此后将最细空间尺度换成 $\lambda'=2^{-k}\lambda$，$k=k(L)$ 充分大而固定，保持读数 $r=\lambda e^y$ 不变。这样在核支撑 $|z-x|\le C\lambda'$，有统一严格类时夹逼
\[
 q_{K\lambda}(x)\ll q_r(z)\ll q_{\tfrac12 e^{-L}\lambda}(x),
                    \quad |y|\le L ,                              \tag{30}
\]
$K$ 为固定常数，只依 L 和盒锥界。用 $f$ 的 Lipschitz 界沿两条线段即可，两段沿未来竖向分量占优，并留在物理内。对 $0\le y\le\log2$ 第一处可取与 L 无关的 $K=4$。

此改动不产生窗口依赖的循环。保留原 $G_n$，所有新增的 $\lambda'\le d<\lambda$ 带按 (19) **全并入 $R_n$**。每个这样的带由 (20) 及同一估计的 y 导版本付 $O_L(\sqrt\lambda)$ 的 $L^2_x(L^\infty_y)$ 费用，因 $s$ 在只依 L 的有界范围且下界为正。新增带的 $L^\infty$ 界为 $O_L(1)$。带数固定，所以 (21)–(24) 不变至常数倍。§6 的 (25) 对此固定比例椭球同样成立，Poincaré 中 $\lambda'$ 可用 $\lambda$ 上控，核导数的 $\lambda/\lambda'$ 因子归入常数。$\mathcal N$ 保持原选择。$\chi_0$ 取在弧族所在内盘为一。

对固定路径和 n，集合
$\{q_{\frac12 e^{-L}\lambda}(x_\ell):0\le\ell\le l_0\}$ 是 $P_{x_0}$ 的紧子集。若 (27) 末式只给几乎处处弧时，先在好弧时取半深点，利用连续路径和严格竖向余量也得到相同结论。$P_{x_0}$ 是一列竖线点的递增开过去的并。由紧性可选一个严格正深度的物理点 $p_\gamma=q_{a(\gamma,n)}(x_0)$，使这些点全在 $I^-_M(p_\gamma)$。按可数二进候选深度取首个可用者是可测的，条件是连续曲线的紧像包含在一个开集内。于是
\[
                 T_\gamma(q)=-d_M(q,p_\gamma)                    \tag{31}
\]
在所需核和弧的邻域都是实值局部 Lipschitz、向未来递增、一致陡峭。这里用光滑整体双曲时空时距在严格类时对上的标准局部 Lipschitz 性及反三角，允许割迹。没有把 $p_\gamma$ 取在延拓侧，也未把 $D_{\rm ret}$ 本身微分。

### 7.2　沿弧作分部

用 (31) 的 $h=0$ 作 §6 的截断，$\Phi,\bar\Phi,A_x,I$ 都按当前弧定义。I 的积分先取 $d\ell/j_0$ 再取 $d\Pi$。每个局部不等式先固定时钟，常数没有使用它的 Lipschitz 上界。空间均值内部对 z 的锥式仍以普通 Lebesgue 积分使用。对外部 x 的微分只需中心核和光滑参数，$\bar\Phi_\gamma$ 在弧上沿 x 分部时，**固定的是整条路径的 p**，不是每个弧时重新选一个 p。故
\[
          (X\cdot D_x)\,d\ell/j_0=-\partial_\ell\,d\ell
\]
可用于全部主项。对仅 Lipschitz 的 $G_n,\chi_n,R_n$，(27) 的中式给几乎处处沿弧的链式法则，带 y 者另用 Fubini。原来 $\operatorname{div}(mX)$ 处换成两个实弧端的分部值，分别以 $C$ 和 $C_L n$ 乘 $\Pi$ 总质量支付，其余绝对值估计只须 (27) 的中式。若某项在弧族上尚无先验可积性，可先在路径空间限制到 (31) 及核邻域 Lipschitz 模有固定上界的子族，按相同的 $G_n,\chi_n,R_n$ 估计。端点总量不增，占据密度由原 m 支配，送子族递增至全测即可。也可按所选深度及与零时距的正余量穷尽。因此
\[
                      I\lesssim_\eta n\qquad(n\in\mathcal N) .     \tag{32}
\]
这里不含 $\varepsilon^{-1}$，因为比较值为零。

取 $a=\varepsilon\sqrt{\lambda/n}$。在
$d_M(q_{4\lambda}(x_\ell),P_{x_0})\le a$ 的弧时，所有 $0\le y\le\log2$ 的核内点 $q_r(z)$ 均满足
\[
       0\le d_M(q_r(z),p_\gamma)
              \le d_M(q_{4\lambda}(x_\ell),p_\gamma)
              \le d_M(q_{4\lambda}(x_\ell),P_{x_0})\le a .
\]
故在 $\chi_n(x_\ell)=1$ 时，每一这样的弧时给 I 的贡献至少 $c n/\varepsilon^2$。由 (32)，记 $d\mu=d\Pi\,d\ell/j_0$，得到
\[
 \mu\{ d_M(q_{4\lambda}(x_\ell),P_{x_0})
                     \le\varepsilon\sqrt{\lambda/n}\}
                        \le C\eta+C_\eta\varepsilon^2
                       \quad(n\in\mathcal N).                     \tag{33}
\]
若 (28) 的积分在某个正 $\mu$ 测集上有限，缩到它的积分总和有限的子集。先选 $\eta$ 再选 $\varepsilon$，使 (33) 右端小于该子集一半质量。每个大 $n\in\mathcal N$ 在子集上都得到 $\lambda^{-1}d_M(q_{4\lambda},P_{x_0})^2$ 的积分下界 $c/n$。但沿竖线时距单调，$[4\lambda,8\lambda]$ 上的积分控制这个二进值，与调和和发散矛盾。故 (28) 成立。∎

对 R14-J 真实弧，最后的子段断言可在**几乎每个**固定起时应用 (28) 再用 Fubini，无需从“几乎处处同过去”推出任一个预先指定的有理时也同过去。$P_x=P_z$ 只需查可数稠密物理点，所有比较均可测。若同过去仅在弧时的一个正测子集成立，也可对几乎每对有序弧时使用同一论证。

### 7.3　两项推论

1. 若上述同过去弧时有正测份额，且在那里 $\partial P_x$ 在物理内有一个严格负膨胀光滑零上支撑，则 [R4-F §6.1 推论 9](../OP56-025-GPT标准轮-20261227/R4-F.md) 的 (24) 失败。确实 (27) 中的有界密度把这些弧时推到正底测集，可用该稿可数源装置分片。因此在一个固定紧初相盒、有限仿射长度窗上有
\[
         \int_K\int_{\{0<s<L_*,\,\gamma_\zeta(s)\in V_0\}}
                    \omega(\gamma_\zeta,s)^2ds\,d\mu_0(\zeta)
                       =\infty .
\]
这比只在某列初相上无界强，不要求所有路径共用一个端点标签。仍须那项真实负上支撑条件。此五维初相积分发散自身不是原 X 的不稳定性证明。
2. 若在弧族所在浅盒内已有一个局部 Lipschitz 一致陡峭钟 $T$，则对几乎每条满足 (27) 的弧，任何一段上 $T_*(x_\ell)$ 几乎处处恒为有限值 c 时，该段几乎每个弧时的竖能必无穷。此处 c 甚至可随路径任意可测改变。证明只须将 (31) 换成 $T-c(\gamma)$ 并沿同一路径分部。在目标带的 (30) 同时以 $q_{4\lambda}(x)$ 及 $q_{\lambda/2}(x)$ 夹住 $q_r(z)$，故当 $c-T(q_{4\lambda}(x))\le a$ 时，$T(q_r(z))-c\in[-a,0]$。以此缺额替换 (33) 的时距，再用离散 Hardy。对未知的恒值子段只需取有理子区间并按弧筛选，比较值可由段上有界单调变换后的积分恢复。后一推论只用 (27) 前两行，既不要过去包含，也不要求终值在横向属于任意 Sobolev 空间。

## 8　长对数窗。无须预设过去包含

下证一个独立加强。给定任意满足 (27) 前两行的弧族，**不再假设末行**。则对 $\Pi$ 几乎每条弧、几乎每个起时 $u$，实际有
\[
              P_{x_v}\subset P_{x_u}\quad (v>u).                  \tag{34}
\]
特别 (28) 可对几乎每个起时使用。这里只要求弧族的占据测度有有界密度，不需连续唯一流、定时边缘有界、弧来自实前沿或同一过去有原子。本节与 §7 仍使用 R15-J 的比较面输入。

先证明底面传递。取 (1) 的紧支权 m，且
\[
              \sigma=\operatorname{div}(mX)\in L^1 .
\]
设物理内局部 Lipschitz $0\le U\le1$ 沿未来因果曲线非减，$h_U(x)=\lim_{w\downarrow0}U(q_w(x))$。则
\[
                         -\int \sigma h_U\,dx\ge0 .               \tag{35}
\]
不要求 U 有任何到顶平方能。这里 $m$ 支在底盘内部，所有卷积都取在有预留余量处。符号方向可在光滑 $h_U$ 时用 $\int m X\cdot Dh_U$ 核对。

### 8.1　小量及共同支配

首先 [R6-A 命题 2](R6-A.md) 的 (4) 在 $\sigma\ll dx$ 时右端可换成 $o(d)$。在其证明 (7) 以前先用原 $O(d)$ 结论。度量半阶迹在单带是 $o(\sqrt d)$，真实柱体的联络二次能在厚 $Cd$ 时趋零，故冻结、参数微分项和体源均为 $o(d)$。唯一剩项是 $v_d$ 与 $\operatorname{div}(\psi mX)$ 的配对。$v_d/d$ 一致有界且几乎处处趋零，因每个参数的导核积分为零、支在定倍球内，X 有 Lebesgue 点。由绝对连续性和控制收敛得 $o(d)$。相邻差从零尺度向上求和即证。因此 (4) 第一行首项为 $o(n)$，第二行是 $o(n^2)$。后者由 R15-J 引理 5 末尾的证明，$d^{-1}\int m b_d^2$ 有界于 $C(1+j)d^{-1}\int m\alpha_d^2=o(1+j)$，流分部还付每尺度常数。于是 (5)、(8) 均为 $o(n)$。

取 $\tau=-\log r$，$\lambda_k=2^{-k}$。在 $|\tau-k\log2|\le2$ 的短窗上用最细空间尺度 $d_k=2^{-k-k_0}$，固定 $k_0$ 足够大，使所用椭球及对参数求导的支集满足 (30)，其中 $q_{4r}(x)\ll q_r(z)\ll q_{r/4}(x)$。本节不需 §5 的树截止。用下标 k 表此核的平均，记
\[
 A_k(\tau,x)=\overline{U(q_r(z))}_k,\qquad
 H_k(\tau,x)=\sum_{d\ge d_k} q_d(\tau,x).
\]
$q_d$ 为 (19) 的同一表达式，$s=r/d$。所有平滑参数、高度、$\zeta_0$ 等都可按 d 选一次，不依 k、$\tau$ 或最终的长窗 N。由 (21) 及上段小量，
\[
 \overline F_k=X\cdot D_x H_k+E_k,\qquad
   \int m\sup_{\substack{k\le 3N+10\\|\tau-k\log2|\le2}}
                    |E_k(\tau,x)|\,dx=o(N).                      \tag{36}
\]
这里只对足够大 k 使用。说明上确界的顺序。§4.2 最细带将真实法导换成 $H_{T_0 b}$ 的误差，每 k 的 $m$ 加权一范数是 $o(1)$，由改进的单尺度估计、竖能尾和 Cauchy。因此其和是 $o(N)$。固定最粗核直接用 (17)，对所有读数有共同上界。其余每带的代价为
\[
 C d^{-1}\big(A_d^2+M_d+
       (\alpha_d+\alpha_{2d}+|X-Y|+\mathbf1_{\{D\gtrsim1\}})\beta_d\big)
\]
及时间分量的同类参数差项。相邻带差只用到稍大尺度参数。$A_d,\beta_d$ 统一取固定倍 d 所需的深度，因 $r/d$ 一致有界。$M_d$ 用 (7) 直接取全部起深均值的共同上界。故可以先把每个 d 的代价相加一次，再覆盖所有 $k\le3N+10$ 的部分和，并没有把同一带乘 N。由改进的 (4)、(5)、(8) 正得 (36)。

### 8.2　读数微分的平方求和

较 (23) 需要省去 $\sqrt k$。先有
\[
 \begin{split}
 &\sup_{k\le3N+10}\big(\|H_k\|_\infty+
                              \|\partial_\tau H_k\|_\infty\big)=o(N),\\
 &\left\|\sup_{\tau\ {\rm 在第}\ k\ {\rm 窗}}
        (|D_x H_k|+|D_x\partial_\tau H_k|)\right\|_2
                           \le C\lambda_k^{-1/2} b_k,
                        \qquad \sum_k b_k^2<\infty .               \tag{37}
 \end{split}
\]
第一行各带是 $o_{j\to\infty}(1)$，因为 (19) 法导按端差和均值、切导移到核后可以减去常度量，用一致连续性。对 $I_s$ 的 $\tau$ 导核同样有一致总变差，第三行的导数只是端值减均值。第二行按 (20) 把 $d^{-1}\int_0^{C d}\|g_1(w)\|_2dw$ 对 $d\ge d_k$ 求和即为几何卷积。对第三行取 $\tau$ 导再取 x 导时，$u=r$ 的上端仍有 $\xi$ 的完整平均，(20) 中 $D\int_1^2 g_1$ 的估计不变。

关键的另一式为
\[
 \left\|\sup_{\tau\ {\rm 在第}\ k\ {\rm 窗}}|\partial_\tau H_k|\right\|_2
                   \lesssim\sqrt{k\lambda_k}\,c_k ,                \tag{38}
\]
$c_k$ 如 §5.2，放大常数倍的深度不改结论。详证如下。

* 对任意共同输入 $v(z)$，(19) 中的零阶核族 $L_{d,\zeta}$（参数 $\zeta$ 在固定紧集）有
\[
      \sum_d\|\sup_\zeta |L_{d,\zeta}*v|\|_2^2\lesssim\|v\|_2^2 .
\]
每个核及参数导核均为二阶导紧支光滑核的尺度变换，Fourier 端由 $C\min(d|\xi|,(d|\xi|)^{-1})$ 控制。固定参数用 Plancherel，再在紧参数片作有限阶 Sobolev 嵌入即得。故 $I_s$ 的 $\tau$ 导以及 (19) 末行的未退后端，可先固定原深度 w，对共同输入 $g_1$ 的各个有号分量使用该式，求和时 Cauchy 损失 $\sqrt k$。再按 $0<w<C\lambda_k$ 积分即可。此处线性输入为同一原图 $(w,z)$ 下的导数，基变换留在参数内。
* 对退后端回到原长度，写 $a=dD$，$b'=d b$，$|b'|\le a/2$。微分 $r^{-1}\int_0^r g(u+b'+a\xi,z)du$ 后，以径向一阶量还原并平均 $\xi$，所得核至整体符号是
\[
 Z_{a,b'}(w)=\int\rho(\xi)\,
       \frac{w-b'-a\xi}{r}\mathbf1_{\{0<w-b'-a\xi<r\}}d\xi .
\]
它被 $C\min(1,\lambda_k/w)$ 控制。$Z_{a,0}$ **不依赖输入点 z**，虽依赖输出 x 和 d，仍可以在上一条的空间卷积外逐点取绝对上界，然后同样作平方求和。另一方面，对 $\rho$ 平移 $b'/a$ 给
\[
 |Z_{a,b'}-Z_{a,0}|\le C(|b'|/a)\min(1,\lambda_k/w).
\]
这一步用核支撑 $w\lesssim a+r$，以及平均区间在 $\xi$ 中长至多 $r/a$。R15-J (23)、(26) 的好盒比值给
\[
       \left(\fint_{B_{Cd}(x)} |b'/a|^2 dz\right)^{1/2}
                  \lesssim\alpha_d/D_d\lesssim (1+j)^{-1/2}.     \tag{39}
\]
因此误差用绝对核和空间 Cauchy 后，在 $L^2_x$ 下每带至多 $C(1+j)^{-1/2}\sqrt{\lambda_k}c_k$。将 $j\le k+k_0$ 相加亦只损失 $\sqrt k$。这证明 (38)。

取 $\psi_k(\tau)$ 为支在各短窗的非负光滑平方单位分解，导数一致满足 $|\psi_k'|\le C\sqrt{\psi_k}$。记
\[
             H=\sum_k\psi_k H_k,\qquad A=\sum_k\psi_k A_k.
\]
交叠窗上 $H_i-H_j$ 至多固定数个最细带，因 $r$ 共用、各带表达式相同。其上确界的二次模 $\lesssim\sqrt{\lambda_k}\,b'_k$，$\sum (b'_k)^2<\infty$，由 (20)。因 $\sum\psi'_k=0$，(38) 给
\[
   \sum_{k\le3N+5}\lambda_k^{-1}
      \left\|\sup_{\tau\ {\rm 在第}\ k\ {\rm 窗}}|H_\tau|\right\|_2^2
                   \lesssim \sum_{k\le3N+10}(k c_k^2+(b'_k)^2)
                   = o(N) .                                     \tag{40}
\]
$H,H_\tau$ 的 $L^\infty$ 上界均为 $o(N)$。另外
\[
    (A_k)_\tau\ge0,\qquad
    \sum_k\int_{\text{第 k 窗}} (A_k)_\tau\,d\tau
                  +\int |A_\tau|\,d\tau\lesssim1                 \tag{41}
\]
逐点成立。因为 $A_k$ 夹在 $U(q_{4r}(x))$ 和 $U(q_{r/4}(x))$ 之间，各窗增加量被同一竖线在固定放大窗内的增加量控制；$\sum\psi'_k A_k$ 先减同一竖线值亦然。

### 8.3　长窗分部

取非负光滑平方 $\chi$ 紧支于 $(1,2)$，$\int\chi=1$，置
\[
 \theta=\chi((\tau+H/2)/N),\qquad
 Q(\tau,x)=\int_0^{H(\tau,x)}\chi((\tau+v/2)/N)\,dv .
\]
因 (37)，支持及以下计算可限在 $\tau\in[N-o(N),2N+o(N)]$，对 $\psi_k$ 只需至 $3N+10$（$2/\log2<3$）。有 $|\partial_\tau(\theta\psi_k)|\lesssim\sqrt{\theta\psi_k}$。令 $e=U_t\ge0$，$P_U=D_z U(q_r(z))$ 在固定 r 求导。记
\[
       I=\sum_k I_k,\quad
       I_k=\iint m\,\theta\psi_k\,\overline{|P_U|^2/e}_k\,d\tau\,dx ,
\]
$e=0$ 时 $P_U=0$，约定商为零。以下各 $o(N)$ 仅含固定资料，$o(\sqrt N)\sqrt I$ 项均可用 Young 付小份额 I 再加 $o(N)$。

逐窗按 §6、R14-L 续 (36)–(40)，用因果锥式
$2B\cdot P_U-C e\ge c|P_U|^2/e$，$B=(G(r)\nu)^{\rm sp}$，得到
\[
 cI\le\sum_k\iint m\,\theta\psi_k
              (2X\cdot D A_k-\overline F_k(A_k)_\tau)+o(N).        \tag{42}
\]
逐窗误差确为小量的理由如下。$B-X$ 的费用由 Cauchy 首因子 $\sqrt{I_k}$，次因子平方为该窗内 $\iint m\overline{|B-X|^2e}_k=o(1)$。这里用每线 $\int\lambda_k e\,d\tau\lesssim1$ 和 §8.1 改进后的单尺度界。$C_0 e$ 的费用同样是 $o(1)$。椭球参数导数用 $\sqrt{\lambda_k}\|\sqrt m\,D_x B_{d_k}\|_2=o(1)$。该稿 (37)–(40) 协方差中，(39) 法向误差除以 $\lambda_k$ 后为 $o(1)$，(40) 的 $L^2$ 界右端各多一个趋零因子 $\|g_1\|_{L^2(w<C\lambda_k)}$，体源也改用此柱的平方能量。其余只用带宽固定以及 Poincaré，故逐窗误差为 $o(1)+o(1)\sqrt{I_k}$。这些计算不需要陡峭性中的常数一，因没有使用 $\int 1/e$。由 (36)、(41) 可以把 $\overline F_k$ 换成 $X\cdot D H_k$，所有带合计付 $o(N)$。

下面将 $(A_k)_\tau$ 换成 $A_\tau$。在差中把 $\tau$ 导移到 $\theta\psi_k X\cdot D H_k$，再用 $A_k-A=\sum_i\psi_i(A_k-A_i)$。重叠的两核之间有
\[
 \left\|\sqrt m\int\sqrt{\theta\psi_k\psi_i}
                          |A_k-A_i|\,d\tau\right\|_2
             \lesssim\sqrt{\lambda_k}(\sqrt{I_k}+\sqrt{I_i}).
\]
确实两椭球在共同内球上均有 $c\lambda_k^{-3}$ 的下界，各自减去同一内球均值，用 §6 的 $L^1_\tau$ 值 Poincaré 即可。结合 (37) 及 $\psi_i\le\sqrt{\psi_i}$，总费用 $O(\sqrt I)$。另外按 §6 第二行无比较项的估计和 $D_x B_{d_k}$ 的小量，有
\[
 \sum_{k}\lambda_k
 \left\|\sqrt m\int_{\text{第 k 窗}}\sqrt\theta\,|D A|d\tau
                                                     \right\|_2^2
                                    \lesssim I+o(N),              \tag{43}
\]
此处只对有效窗及相邻窗求和。因为 $D A=\sum\psi_i D A_i$，$\psi_i\le\sqrt{\psi_i}$，重叠数一致有界。

故 (42) 右端主项已是
\[
               \iint m(2\theta X\cdot D A-X\cdot DQ\,A_\tau).
\]
**先在 x 分部，后在 $\tau$ 分部**，所得恰为
\[
        \iint m(2\theta-Q_\tau)X\cdot DA
                      +\iint\sigma Q A_\tau ,\qquad
        2\theta-Q_\tau=2\chi(\tau/N)-\theta H_\tau .              \tag{44}
\]
固定 N 时所有操作在内正带，空间核对 x 光滑，$H$ 只须 Lipschitz 并有前述 $\tau$ 微分。第二项为 $o(N)$，由 $\|Q\|_\infty=o(N)$ 和 (41)。$H_\tau$ 项以 (40)、(43) 付 $o(\sqrt N)\sqrt I+o(N)$。于是吸收后
\[
        0\le -2\int\sigma(x)\int\chi(\tau/N) A(\tau,x)d\tau dx+o(N).
\]
由 (30) 的夹逼，$A(\tau,x)\to h_U(x)$ 逐点，除以 N 取极限证明 (35)。这里要求 $\sigma$ 绝对连续是为 §8.1 的斜率小量。

### 8.4　实际过去传递

对 (27) 前两行的弧族，另以任意非负有界可测路径权 $b(\gamma)$ 和内支光滑非负弧时权 $a(\ell)$ 作占据密度。其方向散度为
\[
       \int \phi\,d\sigma_{a,b}
         =-\iint b(\gamma)a'(\ell)\phi(x_\ell)\,d\ell\,d\Pi .
\]
这由 $\dot x_\ell=-X/j_0$ 分部，且总变差由原占据密度常数倍支配。故 (35) 适用，给出 $\int a'(\ell)h_U(x_\ell)d\ell\ge0$ 对几乎每条弧成立，用可数稠密测试即可。即有非增代表。取任一固定物理点 p 和一列光滑非减函数 $\beta_i$，在零附近为零、递增逼近正半轴示性，令 $U(q)=\beta_i(d_M(p,q))$。这些确是局部 Lipschitz 未来非减函数，其顶值极限给 $\mathbf1_{\{p\in P_x\}}$。用可数稠密物理点得到几乎所有有序弧时对的过去包含。若开过去集包含对稠密点成立，则对所有点成立，因每个其中的点尚有严格未来余量。对固定好 $u$，集合 $\{v:p\in P_{x_v}\}$ 开，故包含可延至所有 $v>u$。这证明 (34)。∎

**量词。** 这是占据密度控制下对几乎每条实际弧、几乎每个反推起时的传递。若只知道有个别顶零弧，未证它们可组成这类路径测度。R14-J 的实际弧已直接有过去包含，§8 允许选用其它路径测度。

## 9　缩小椭球消除端点例外，允许奇异散度

§8 的绝对连续假设也可以去掉。此处用两次极限，先保持空间半径与读数深度的比例固定，令长窗趋无穷；再让该比例趋零。要紧的是 (36) 中**每个体误差均含有一阶度量或度量迹差**。单独的粗斜率平方只在钟的锥式与中心核微分处需要小量。

**定理 9。** 在 (1) 下，任意有界、物理内局部 Lipschitz、沿未来因果曲线非减的 $U$，其逐线实际顶值 $h_U$ 满足
\[
       \operatorname{div}(h_U mX)\ \ge\
                    h_U\,\operatorname{div}(mX)                   \tag{45}
\]
按底盘分布。右边使用逐线极限的 Borel 代表，即使散度奇异也不另改值。无需 U 的任何到顶能量条件。特别对任一物理开未来集 $\mathcal F$，取
\[
 D_{\mathcal F}=\{x:q_a(x)\in\mathcal F\text{ 对某个 }a>0\},
\]
则 $\operatorname{div}(\mathbf1_{D_{\mathcal F}}mX)\ge
\mathbf1_{D_{\mathcal F}}\operatorname{div}(mX)$。

**证明。** 归一 $0\le U\le1$。先设 m 内支，$\sigma=\operatorname{div}(mX)$ 为有限签名测度。要证 (35)，重新选 §8.1 的 $d_k=\epsilon\lambda_k$，$\epsilon=2^{-k_0}$ 足够小而固定，所有短窗长度、$r/\lambda_k$ 的界、放大球常数及物理宽窄锥**不随 $\epsilon$ 改变**。工作时 k 从依 $\epsilon$ 的足够大指标开始。下标 $\epsilon$ 的小量只要求对固定 $\epsilon$ 随 N 趋零。

### 9.1　(36) 仍是 $o_\epsilon(N)$

在前述各带的放大单位下增记
\[
   a_{g,d}=\|G(0)-G_*\|_2+
              \|g_1\|_{L^2(0<w<C_\epsilon)},\qquad
  \sum_{j\le 3N+10+k_0} d^{-1}\int m\,a_{g,d}^2=o_\epsilon(N).    \tag{46}
\]
放大球固定，纵向长度 $C_\epsilon$ 可取常数倍 $\epsilon^{-1}$，原长度不超过预留柱体时使用。若个别固定粗带超过柱长，截至原柱长即可，或先取初始 $d_0$ 更小。第一项直接由半阶迹和正核平均，第二项每带以原柱中厚度 $C_\epsilon d$ 的体能量控制，趋零。仍有 $\sum d^{-1}\int mA_d^2=O_\epsilon(N)$。逐条核查原 $O_L(A^2)$ 可改为 $O_\epsilon(A a_{g,d})$。

* (11) 的源只用 $g_1^2$。(13) 的两个真实法向项按 $O(\alpha a_{g,d}+a_{g,d}^2)$ 支付，切向半阶对偶用 $g-g_*$ 的迹界 $O_\epsilon(a_{g,d})$。余项最后一个 $g_1$ 的平均二次模为 $O(a_{g,d}/\sqrt{D+s})$，其系数仍按 (12) 的证明估计为 $O_\epsilon(A\sqrt{D+s})$。
* (14) 冻结换位把一阶量 $g_1$ 留在体 Cauchy 的第二个因子。式 (15) 中 $E_w$ 只用 $g_1^2$，$b,D_z b$ 的费用是 $O_\epsilon(\alpha\beta)$。移动积分仍另计 $M_d$。
* (17)–(19) 的真实源及动量源只含 $g_1^2$，冻结系数总乘一阶量，$A_1 U^w$ 的误差亦同。(20) 以后参数差项已带 $\beta_d$，故由 (4) 至多 $O_\epsilon(\sqrt N)$。坏盒中 (5) 的 $\beta_d$ 代价仍是 $o_\epsilon(N)$，因为先去掉固定粗带，把 Cauchy 的第二因子换成收敛级数之尾，再令首个保留指标趋无穷。
* (8) 的 $M_d$ 总费用亦是 $o_\epsilon(N)$。在 (7) 先保留扩张指标 $k\le K$，限制到 $d\le d_*$ 后，(8) 的 $\|g_1\|_2$ 只用原厚度 $C2^K d_*$ 内的尾能，因为 $D$ 一致有界。把其余固定粗带除 N 后送零，再令 $d_*\to0$。$k>K$ 的总费用除 N 后至多 $C2^{-K/2}$，最后送 K 无穷。
* 回到最细读数，§4.2 第一段的误差每 k 仍为 $o_\epsilon(1)$。斜率、顶缺陷和参数差的二次模至多 $C\sqrt{\epsilon\lambda_k}$，原法导均值的二次模是 $o(\lambda_k^{-1/2})$，竖向度量差另用同一柱尾能。

因此 (36) 的共同上确界为 $o_\epsilon(N)$。这里 (39) 及 (37)–(41) 用的是比较面的 $\alpha/D$、普通度量迹和体 $L^2$，均不曾要求 $\sigma\ll dx$，同样成立。

### 9.2　只有锥式本身需按小比例计费

再做 (42)。每个短窗中改用 R6-A (4) 原来的 $O(d_k)$ 斜率界，得
\[
 \iint m\overline{|B-X|^2 e}_k
    \lesssim C\epsilon+o_\epsilon(1),\qquad
 \iint m\overline{|C_0| e}_k\lesssim C\epsilon .                 \tag{47}
\]
积分限在 该短窗。确实核半径 $O(\epsilon\lambda_k)$，核密度是该半径球均的固定倍数上界。先对每条输入竖线用 $\int e\,d\tau\lesssim1/\lambda_k$，再作核积分；$G(r)-G(0)$ 用竖向尾能。上式中主常数与 $\epsilon$ 无关。椭球参数项用
\[
 \|\sqrt m D_x B_{d_k}\|_2\lesssim d_k^{-1/2},\qquad
 \left(\int m\,\overline{\left(\int\sqrt{\theta\psi_k}
              |U-\overline U_k|d\tau\right)^2}_k\right)^{1/2}
                 \lesssim d_k\lambda_k^{-1/2}\sqrt{I_k}.
\]
后一式的 Poincaré 长度是实际半径 $d_k$。两者乘积为 $O(\sqrt{\epsilon I_k})$。核变动的所有协方差余项对每个固定 $\epsilon$ 仍是 $o_\epsilon(1)(1+\sqrt{I_k})$，因所损失的 $\lambda_k/d_k$ 为固定数，而 R14-L 续 (39)–(40) 所用联络能是趋零的柱尾。在 (43) 的粗平方估计内，参数微分只用一致有界的 W，故其右端此时可取 $C_\epsilon(I+N)$。按 (40) 仍只付 $o_\epsilon(\sqrt N)\sqrt I+o_\epsilon(N)$。其余各步同 §8.3，特别 $\iint Q A_\tau\,d\sigma\,d\tau$ 只用 (41) 的逐点界，付 $o_\epsilon(N)$。

式 (44) 末尾因此成为
\[
 0\le -2\int\!\left(\int\chi(\tau/N) A(\tau,x)d\tau\right)d\sigma(x)
                          +C\epsilon N+o_\epsilon(N).
\]
固定 $\epsilon$，由逐点竖线夹逼对 $|\sigma|$ 作有界收敛，得 $-\int h_U\,d\sigma\ge-C\epsilon$。送 $\epsilon\downarrow0$ 即得 (35)。将 m 换为 $\psi m$，$\psi$ 是任意非负光滑内支函数，必要时作常数缩放，得 (45)。对 $\mathcal F$ 取其中可数稠密源 $p_i$，以 $\beta_j(d_M(p_i,\cdot))$ 的有限最大值递增逼近其示性，$\beta_j$ 如 §8.4。每个未来集内点有足够近的严格过去点仍在该集，故逼近给出实际示性。逐线顶值也递增至 $\mathbf1_{D_{\mathcal F}}$，分布和测度两端均可有界收敛。∎

### 9.3　闭弧全体时刻与任意可测权

由 (45)，满足 (27) 前两行的任意弧族，对 $\Pi$ 几乎每条弧有
\[
           P_{x_v}\subset P_{x_u}\qquad
                         (0\le u\le v\le l_0),                   \tag{48}
\]
**同一条弧的所有端点同时成立**。证明先取一个 U。如选取任意可测的弧时子段 $[a(\gamma),b(\gamma)]$，及任意有界非负路径权，新的占据密度仍有界，散度正是末端减起端的赋权像测度。故 (35) 给出 $h_U(x_a)\ge h_U(x_b)$ 几乎处处。要同时处理所有时刻，注意 $h_U$ 下半连续。若有违反，用有理阈值 c、小于终值而大于前值，及一个在后方开高集内的有理时刻 t 来见证。若 t 以前路径遇到闭集 $\{h_U\le c\}$，就取在 $[0,t]$ 上首次遇到此闭集的弧时为 a，$b=t$。这对连续路径是可测选择；用路径权限制到违反集，便与刚才的端点不等式矛盾。再对 §8.4 的可数源和近似使用即得 (48)。不能据此断言任一特殊给定的零弧满足 (48)，也没有证明这个无能量的真迹连续。

任何 (1) 中的 $m\,dx$ 都可在内盘用这种弧族覆盖。取光滑紧支非负帽 $\psi=1$ 于内盘，考虑欧氏正常一维流 $\psi m X\,dx$。它无圈，因为 $Df\cdot X=G^{ta}(0)\nu_a\ge c>0$ 在 $m>0$ 上成立。任何无消去的子流若边界为零，则在 f 上积分为零（以光滑逼近，子流有有界密度），正性迫使其为零。用 Smirnov 的无圈正常一流分解定理 （S. K. Smirnov, *Decomposition of solenoidal vector charges into elementary solenoids, and the structure of normal one-dimensional flows*, Theorem C），得几乎处处切向为 $X/|X|$ 的可求长简单弧，弧长占据恰为 $\psi m|X|\,dx$。反向取弧长参数即为 (27) 的 $j_0=|X|$。长度不同可按有理参数子段限制，或把具有给定正长度下界的整弧线性重参数化至统一时间段；后一做法应同时把速度的常数因子放入每弧的时间换元。直接使用弧长、允许可变终时亦可，全部曲线长度有共同上界，因为 f 沿其以一致正速度变化，这一点按占据绝对连续性和链式法则核实。由此 (48)、(28) 对这份分解的弧成立。

**与主攻续稿的关系。** 完成 §8 后查见 [R15-J 续 §§5–12](../OP56-025-GPT标准轮-20261227/R15-J-续.md) 已独立打通一般可测权的单窗估计和平台有限能钟排除，且得到相应的真实紧初相发散。[R15-P 续 P15.7、(54)](../OP56-025-GPT标准轮-20261227/R15-P-续.md) 已在整浅盒有平方能量时证明逐路径的连续非减读数及测度分解。[R15-L 续](../OP56-025-GPT标准轮-20261227/R15-L-续.md) 又对带标记弧给严格增长量。故本稿的新增重点在 (45)、(48) 的**无能量实际过去传递**，以及 (28)、(29)、(33) 直接测真实终点集时距。单窗重合结论不另计。实际过去包含不等于沿弧恒定；一般弱出口也没有自动给出 (1) 的正质量权。

## 10　实际时距在任意弧邻域内的加强

### 10.1　所有尺度上的依测度发散

(38) 的证明在任意固定宽度的窗上成立，只改变常数。对 $\tau$ 积分即将 §5 的 (23) 加强为
\[
      \left\|\sup_y(|R_n|+|\partial_yR_n|)\right\|_2
             =o_L(\sqrt{n\lambda}),\qquad \|R_n\|_\infty=o_L(n).    \tag{49}
\]
确实 $c_n\to0$，$L^\infty$ 项由 (37) 即得。若如 §7 添入固定数目的小空间带，同样成立。因而不必再取子列。§5.1 的有限树估计也给
\[
                 \int |D\chi_n|+\lambda\int |D\chi_n|^2=o_\eta(n).
\]
这是因为该树证明最后的费用上界为常数乘
$\sum_{k\le n}\min(k^3,n)\sum_{k\le j<2k}a_{2^{-j}}^2$，k 取二幂，用 $\sum a_d^2<\infty$，除 n 后控制收敛。按 §9.1，(21) 的右端为 $o_L(n)$，任何固定空间比例都可取，未用到散度绝对连续。

因此 (32) 实际为 $I=o_\eta(n)$。在 §6 的第一行，(25) 直接使用 R6-A (4) 及 §9.2 的单窗核查，只付 $O_L(1+\sqrt I)$，分部中 (49) 的变化项至多 $o_\eta(n)+o_\eta(\sqrt n)\sqrt I$。§7 的路径端项用 (49) 第一行末式即可。于是对 (27) 的任何弧族，令 $\mu$ 如 (33)，有
\[
 \boxed{\displaystyle
       \frac{d_M(q_a(x_\ell),P_{x_0})}
            {\sqrt{a/(1+|\log a|)}}\
                    \longrightarrow+\infty
                    \quad\text{依 }\mu\text{ 测度}.}               \tag{50}
\]
证明为将 (33) 中的 $\varepsilon$ 改成任意固定正数 B，右端改为 $C\eta+o_{\eta,B}(1)$。取极限再令漏失体积 $\eta$ 趋零即可。分母中的固定 4 倍差及非二进 a 用竖线时距单调性处理。真实过去是否沿弧恒定都不影响 (50)。对 §6 本身，取时钟半宽 $B\sqrt{\lambda/n}$、固定 $B>0$ 时，$Dh_n$ 项由 (49) 付 $o_{\eta,B}(n)$，故在 $T_*=h$ 的任意正 m 质量集上，$h-T(q_a)$ 除以上述分母也依测度趋于无穷。

更一般地，对预先固定的正数列 $w_n$，若 $\sum w_n/n=\infty$，则
\[
       \sum_n 2^n w_n\,d_M(q_{2^{-n}}(x_\ell),P_{x_0})^2
                         =\infty\quad\mu\text{ 几乎处处}.          \tag{51}
\]
只要在任一候选正测有限积分子集上用 (50) 的下界即得。这是每个固定数列的几乎处处结论，不交换不可数全称量词。特别可以取 $w_n=1/\log(2+n)$。与 [R15-J 续 §13](../OP56-025-GPT标准轮-20261227/R15-J-续.md) 的同类加权结论相容，(50) 对不同路径使用不同的真实终点，只限同一条弧上固定一个目标。

### 10.2　可以强制近弧的物理路径

令 $\widehat\gamma(\ell)=(f(x_\ell),x_\ell)$，只假设 (27) 前两行。对 $u<v$，令 $\mathcal O$ 为 $\widehat\gamma([u,v])$ 的任意开邻域。记 $D_{\mathcal O}(a;v,u)$ 为完全在物理侧 $\mathcal O$ 内，从 $q_a(x_v)$ 到某个 $q_b(x_u)$ 的未来类时曲线长的上确界，$b>0$ 可趋零，无曲线时记零。则对几乎每条路径有如下两项。

* 对**全部** $u<v$ 和上述邻域，充分小的 a 均有 $D_{\mathcal O}(a;v,u)>0$。
* 对几乎每个 v，**全部** $u<v$ 和上述邻域，(51) 在 $d_M(q_{2^{-n}}(x_\ell),P_{x_0})$ 换成 $D_{\mathcal O}(2^{-n};v,u)$ 后成立。特别
\[
 \int_0^{a_0}
       \frac{D_{\mathcal O}(a;v,u)^2}
            {a^2\log(2+|\log a|)}\,da=\infty .                  \tag{52}
\]
这里开邻域上确界可先把 b 限在顶端竖线仍属于该开邻域的末区间，相应结果更强。积分只在充分小 a 使用。

**证明。** 在延拓图中取可数个有理小菱形 $\mathcal B$，由比实际锥宽的一致坐标平直锥给出，闭包在图中。它们构成顶上邻域基。每个 $M_{\mathcal B}=M\cap\mathcal B$ 只取所用图下物理片。它作为开子时空全局双曲。事实上强因果性继承，任意固定内端点间留在 $\mathcal B$ 的因果段均限于严格内紧的平直大锥闭菱形；同时在原 M 的因果菱形紧集内，因而在子时空中有共同紧容器。具体地，极限点在 M 内且延拓像仍在 $\mathcal B$，图下片在 $M\cap\mathcal B$ 中相对闭，不能从严格物理侧收敛到非物理的图顶。由紧容器中的极限曲线定理得因果菱形闭且紧。也可全程取菱形和平直帽都在单一开出口图内。

在每一 $\mathcal B$ 中取可数个更小有余量的顶盘。固定有理参数区间并将路径族限于其顶像在该盘内的部分，(27) 前两行保持。于是 (48) 和 (51) 在 $M_{\mathcal B}$ 内均可用，使用此开子时空的时距和竖线过去。取可数共同满测集。对 (48)，有理区间可包括整个固定参数区间的两个端点。给任意 $[u,v]$ 和 $\mathcal O$，把它分成有限个小段，各小段包含在一个已取有理参数区间内，其像在某更小顶盘内，所用 $\mathcal B\subset\mathcal O$。由 (48) 从 $q_a(x_v)$ 向下一段的较晚顶竖线逐段推进，每段都可将所到竖线点选得任意靠顶，得到第一项。

对第二项，在 v 附近挑一段，选有理 $s\in(u,v)$ 作为反推起时，并取以 s 开始、含 v 的有理区间，用同一小菱形。由 (51) 和 Fubini，可在几乎每条弧的几乎每个 v 同时对上述可数选择使用发散结论。到 $P_{x_s}^{M_{\mathcal B}}$ 的时距等于到 $x_s$ 竖线上愈来愈晚点的时距上确界，因任一严格过去点还可严格推进到该竖线。接上第一项从 s 到 u 的内侧曲线，故 $D_{\mathcal O}(a;v,u)$ 至少为这个小菱形时距。得到 (51) 版本。$D_{\mathcal O}$ 对小 a 非减，取 $w_n=1/\log(2+n)$ 即得 (52)。∎

特别可让邻域沿序列缩至给定整条顶弧，得到紧贴该弧的实际物理类时曲线。若要使路径参数也相合，在有限分段中再要求每个小菱形直径小于给定误差，对每段作保序重参数即可。这个结论不声称对所有起终点有一致的缩管速率，亦未将实曲线换成全域无割测地线。

## 11　首缺与复核范围

(45) 用到 R15-J **初稿** (20)–(26) 的比较面，未用其续稿 §7.4 缩小平滑半径后的改图。要点是 (39) 只需 $j^{-1/2}$ 的均方根增益，长窗中 (40) 已够。对 (49) 的常宽读数窗也用同一初稿面。凡涉及 $mX$ 的实际奇异散度，都在最后以逐点夹逼读入测度，没有把未知斜率迹逐点指定在奇异集上。

即便 (48) 给出整个真实过去的单向包含，也不能由此断言这些过去沿弧不变。最直接的反测是 Minkowski 的一块平零面，沿一根生成线其内区严格过去可严格扩大；该图不是原题的最大整体双曲发展出口。反向需要实际回返或别的全局输入。对于还没有 (1) 正质量支的一般弱图，单靠顶图无时序性也没有取得这种支。[R6-A 命题 1](R6-A.md) 说明局部真空图不能代替最大性。即使有 (29) 和 §7.3 的紧初相发散，在同一批初相上给出原 X 内可控的真空扰动仍是另一关。本稿未得原题的证明或非贫乏反例。
