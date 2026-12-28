# OP56-025 R7 · I 席。完整 X 上的有限实验供给

08:07:15 UTC 接单，负责人主攻安排为 08:09:11–09:09:11，自然时间滚动，间隔全计。目标按 R7-全局审视，优先在真实约束空间 X 的任意小开球内影响给定有限实验，另寻无需宽开带的有限扰动传递。G 席独立攻接收者。沿用 R1 原题与量词。


## 1. 用按剩余仿射长平方根收缩的角盘替代整根宽管

本轮的新方案。设单一入口的频率为 $\omega$，宏观尺度已固定。仍取
\[
 x=H(1-e^{-w}),\quad h=He^{-w},\quad 0\le w\le W,\quad
 y=y_*+R(w)Y,\qquad R(w)=r e^{-w/2}.                              \tag{1}
\]
$x$ 为从初球面向内的仿射参数，$y$ 为初始角标，$P=\omega^{o(1)}$ 吸收固定次幂，$H^{\pm},r^{\pm}\le P$，$e^W\le P\omega$（先用 $\log T=o(\log\omega)$ 的原物理单位）。角度量**仍指旧 $y$ 的矩阵分量**，只用 $Y$ 作复合，故不用 $R^2 G$ 的逆一致有界。考虑首达面在 $|Y|<4$ 的部分，沿每条所需射线直到所需高度都是严格割前。不同标签可选自己的 $r,H,W$。入口的 $w_*\le W$ 且向后续留 $x(W)-x_*\ge s^{1/2}/\omega^2$，入口初角动量有 $P$ 界。其余同 R4-I §§3、5、7.5。新的条件是在原面上
\[
 \begin{split}
  &G_0^{\pm}\text{ 的每个所需固定阶纯 }Y\text{ 导数}\le P,\qquad
  \chi_0=\tfrac12G_0^{-1}
       (\partial_w+\tfrac12 Y\partial_Y)G_0,\\
  &\varphi_N(w)=1+\|\chi_0(w)\|_{C^N_Y(|Y|<4)},\qquad
               \int_0^W\varphi_N^2dw\le P.                        \tag{2}
 \end{split}
\]
这是第一版；后面再查混合量。末端可允许角宽至 $P^{-1}\omega^{-1/2}$，$k$ 阶角导增长至 $P\omega^{k/2}$，第一版没有在**任何新解或原解开带**给先验常数。初球附近的短向资料来自 R4-I §3 的真实 AF 构造。第一版仍留出角帽和规则性假定，下面的工作不把“存在一条射线”等同于 (2)。

最直接的做法若在单位 $Y$ 域上估到相对信号精度，会因换元面积倍率 $e^{-w}$ 损失 $e^{W/2}$。这里的两个办法需要同时使用。

* 高阶只作粗界，允许任意足够大固定阶上都有同一个 $e^{W/2}$ 损失。然后用零阶约束沿固定的原角标积分，再以高阶和零阶之间的驯服型估计恢复低阶近无损失的点态界。最高阶可远高于初值邻域所取的短向幂 $d$。
* 不能对 R4-I (14) 的整串直接估这么高。先对该入口处的单一主项及旧解作高阶；更早的脉冲虽集中，但与单一主项之间的绝对信号差足够小，可以用固定较低阶、允许完整面积损失的稳定性最后补上。这样真正用的仍是**同一份完整约束初值**，并非针对不同接收者分别施加扰动。

### 1.1 变量

沿用 R5-I §2 的短仿射标定 $t$，原坐标下
\[
 g=-2q\,dw(dt+T_{\rm dr}\,dw)+G(dy-Bdw)^2,\qquad q=sh,\quad
              k=\partial_w+B\partial_y-T_{\rm dr}\partial_t .
\]
在本节以后用归一化变量
\[
 \delta=q/R^2=sH/r^2,\quad b=B/R,\quad a=R\,a_{\rm old},\quad
 K=R^2K_{\rm old},\quad \mathcal L=\partial_w+\tfrac12Y^i\partial_i,\qquad
       k=\mathcal L+b\partial_Y-T_{\rm dr}\partial_t,               \tag{3}
\]
其中 $\delta$ 为常数，$\delta/s$ 及其逆为 $P$。归一化 $K$ 正是将矩阵 $G(w,t,Y)$ 当角度量作的 Gauss 曲率。$\chi,\lambda$ 仍是两零向 $k,\partial_t$ 相应形算子在旧角基下的端同态，$\theta,\mu$ 是迹，$\sigma,\tau$ 是无迹部。各角微分用 $Y$ 与 $G$，所有分量均按这一约定。因 $Y$ 只用作在每层的同倍率变元，R5-I (4) 直接给
\[
 \begin{split}
 &G_t=2G\lambda,\quad b_t=-2\delta a^\sharp,\qquad
        a_t=\operatorname{div}\tau-\tfrac12\nabla\mu-\mu a,\qquad
        \mu_t=-|\lambda|^2,\\
 &\theta_t=\delta(-\operatorname{div}a+|a|^2-K)-\mu\theta,\qquad
 D_t\sigma=\delta\,{\rm tf}(-\nabla a+a^2)
                            -\tfrac12(\mu\sigma+\theta\tau),\\
 &(T_{\rm dr})_{tt}=-\delta K-\theta\mu+\chi:\lambda+3\delta|a|^2.
 \end{split}                                                      \tag{4}
\]
这里 $D_t$ 是屏协变导。为明确 $K$ 的导数阶数，用
\[
 D=\operatorname{div}a-K,\qquad
 D_t=-\mu D-2\lambda:\nabla a-2a\cdot\nabla\mu
                      -2a\cdot a_t-2\mu|a|^2 .                   \tag{5}
\]
标量 $D_t$ 即普通短导。均不需在 $w$ 导数中把 $G$ 误作同倍率拉回。取长边平移标架 $e_0$，$\mathcal L e_0=-\chi_0 e_0$，$e=e_0(e_0^\top G e_0)^{-1/2}$，$J_0=\sqrt{\det G_0}$，$u=\sqrt{J_0}e^{-1}\tau e$，$\Xi=e^{-1}D_k e$。有
\[
 \begin{split}
 k u={}&\delta\mathcal P(\partial a-\Gamma a+a^2)
       +[(T_{\rm dr})_t-\tfrac12(\theta-\theta_0)]u
       -\tfrac12\mu\sqrt{J_0}e^{-1}\sigma e-[\Xi,u],\\
 &D_ke=ke+(\chi-\partial b)e,\qquad
 kG=2G\chi-G\partial b-(\partial b)^\top G .                      \tag{6}
 \end{split}
\]
$\mathcal P$ 包括对称去迹、升指标、标架及 $\sqrt{J_0}$。尤其 $\Xi$ 是 $\chi,\chi_0,\partial b,b\partial e_0$ 的线性组合，前两项在 $G=G_0,\chi=\chi_0$ 时相消，且没有由 $\partial Y/2$ 产生的额外自系数。另一项关键是
\[
                 [\partial_Y^\alpha,\mathcal L]
                    =\tfrac12|\alpha|\partial_Y^\alpha.           \tag{7}
\]
这个项在左边有利。下文中 $u$ 仅指平移极化变量，不是仿射长。



## 2. 收缩区上的高阶估计，允许整个面积损失

这里只先用单一入射脉冲或旧解。给定 $m\ge40$，任意更大的固定数也行；$C_m$ 可依赖它，但 $s\downarrow0$ 时无额外参数幂。令 $\varphi=\varphi_N$，$N=5m+100$ 足够，(2) 的初度量阶亦如此。$w=0$ 上 $u$ 的 $t,Y$ 总阶至 $m+4$ 皆 $\le Ps$。这对单一 $A_j f(t)$ 成立，即使 $m>d$，因在自身尺度上任意固定阶都是 $O(A_j)$。

### 2.1 初值、区域和范数

由 (3) 得 $\mathcal L(J_0 a_0)=-\tfrac12 J_0a_0-J_0C_0$，$C_0=\operatorname{div}\chi_0-\nabla\theta_0$。沿 $\mathcal L$ 特征自底角点积分，(7) 在左边给额外非负项，故 $a_0$ 各固定角阶 $\le P$。同样 $\mathcal L(J_0\mu_0)=\delta J_0(\operatorname{div}a_0+|a_0|^2-K_0)$。平移标架的高角阶在求导之后使用零阶平移矩阵从两端度量得到的 $P$ 界，按层积分。其余初值依 R5-I §3 的 $t$ jets 归纳。简述为 $b=T_{\rm dr}=(T_{\rm dr})_t=0$ 在 $t=0$，(4)、(5) 每一级只需更低一级 $u$ 以及其至多固定二至三阶角导。对 (6) 作短导，最高未知 $\partial_t^l u|_0$ 的同阶系数至多 $Ps\varphi$，实际可取零的那些也包括在内。其余项为 $Ps\varphi$，角导后仍先解最高阶自项。故至所需阶数，$G,\lambda,\mu,a$ 的初值 jets 中含正次 $t$ 导的都 $\le Ps$，$\lambda_0,\mu_0$ 本身也 $\le Ps$。全程只沿不离开收缩域的 $\mathcal L$ 线向过去求，未把原角片在末端拓宽。

取 $\eta=.01/(1+W)$，
\[
 F=c-t-\tfrac14|Y|^2-\eta w-s^{.4}\int_0^w\varphi(\rho)d\rho ,
 \qquad Q=\{F>0,\ t\ge0,\ 0\le w\le W\},\quad 1.3\le c\le1.95.
\]
预设光滑存在的前缀上 $|u|_{C^8_{t,Y}}\le s^{.75}$。在 (4) 先求 $G,\mu$，再 $a,b$，由 (5) 和 (4) 余式得低阶 $G-G_0,\lambda,\mu,a-a_0=O(Ps^{.75})$，$b=O(P\delta)$，$\chi-\chi_0,T_{\rm dr},(T_{\rm dr})_t,\Xi=O(Ps^{.75}\varphi)$。这里低阶至少有两次 $t,Y$ 导，一概不含 $w$ 导。于是在 $Q$ 上
\[
 kF\le-\eta/2-|Y|^2/4,\qquad
 \operatorname{div}_{w,t,Y} k=1+O(Ps^{.75}\varphi).
\]
对任一 $w$ 前缀，写 $\|\cdot\|$ 为带 $e^{-w}dt\,dY\,dw$ 的 $L^2$ 范数。用下标 $[m]$ 表示 $t,Y$ 总阶 $\le m$ 的**所有普通导数**，$A=a-a_0$。作
\[
 E^2=\sup_w e^{-w}\|\sqrt F\,u_{[m]}(w)\|_{L^2_{t,Y}}^2
                 +\|u_{[m]}\|^2+\delta\|A_{[m]}\|^2 .             \tag{8}
\]
目标为 $E\le Ps$，特别不把换元后的 $e^{-w}$ 再消回去。主阶与 (7) 配合后不会有 $e^{C_m W}$ 的损失。

### 2.2 高低乘积的处理

必须避免假设 $m/2$ 阶预先小。为此固定 $w$，$Q_w$ 是统一高度、开口和内锥的截抛物体。在此使用通常整数阶 Moser 乘积与一阶交换估计，常数只依赖 $m$ 和固定尺度。亦可逐项由 $H^m$ 和 $L^\infty$ 的 Gagliardo–Nirenberg 插值得到。应用有三种：

* 光滑函数的 $H^m$ 代价对未知的 $H^m$ 范数至多一次，乘子只看固定低阶点态界。系数若为两个小未知的积，可留一个低阶小量。$\varphi$ 只在 $\chi_0$ 处出现，(4)、(6) 中所有其余量先对它作线性拆分。
* 一个 $\partial$ 在整个 $m$ 阶之外，例如 $D^\alpha(f\partial g)-f\partial D^\alpha g$，只需 $\|\partial f\|_\infty\|g\|_{H^m}+\|f\|_{H^m}\|\partial g\|_\infty$；带积分核的同型项先把短导打在上端或核上，余下纯角分配同理。若 $f\partial g$ 在短积分中，只有纯角 $m$ 阶全落在 $g$、积分仍在的情形才需保留积分内的 $\partial D^\alpha g$。至少一个短导打在积分外则至多 $m$ 阶。核含基解时写成两端基矩阵乘积、逆矩阵，余下是有限次普通乘法和 $\int_0^t$。一维积分在 $H^m(Q_w)$ 有界，$\partial_t$ 只去掉一重。基矩阵是由 $G,\lambda$ 的平滑函数作 $t$ 方向的线性 ODE 产生，求导后用同一交换估计，唯一同阶自项的短积分系数 $Ps^{.75}$；其低阶 $C^1$ 先用 ODE 本身。故无需在 $(t,Y)$ 上分别取高阶上确界。
* 低阶含 $s^{.75}$ 的量在乘积中只给一次这个小量；它已足够盖过 $\delta^{-1/2}$。所有含未加权 $\varphi$ 的余项在 (6) 的能量积分中，用 $e^{-w/2}\sqrt F u$ 的 $w$ 上确界配 $\varphi$ 的 $L^2_w$ 和另一份未知量的带权体积分。**没有**对 $\sqrt F$ 的退化权直接使用无权 Moser。



### 2.3 角主阶

这里给出闭合的量级，保留 R5-I §§5–6 的两个椭圆步骤，以便看出它们在收缩域为何不产生尺度损失。由 (4)，
\[
 \|(G-G_0,\mu,\lambda)_{[m]}\|\le P(s+E).
\]
这是先逐 $w$ 作 $H^m_{t,Y}$ 估计，$G_t$ 方程上高阶 $G$ 的系数含 $\lambda$ 或 $u$，$\mu_t$ 用 $|u|^2/J_0$。记
\[
 X=\|\sqrt\delta F\partial_Y(G-G_0)_{[m]}\|,\quad
 M=\|\sqrt\delta F\partial_Y\mu_{[m]}\|,\quad B_*=s^{3/2}+E.
\]
多重指标 $\alpha$ 的角导数个数写为 $j$，$U_\alpha=\partial^\alpha u,\ A_\alpha=\partial^\alpha A$，$\mathcal D=D^i\partial_i$ 是 $\operatorname{div}(e\,\cdot\,e^{-1}/\sqrt{J_0})$ 只求未知角导的主部。则
\[
 \begin{split}
 X&\le P B_*,\qquad M\le P(s^{3/2}+s^{.75}E),\\
 \partial_t A_\alpha&=\mathcal D U_\alpha+L_\alpha,\qquad
 \|\sqrt\delta F L_\alpha\|
                        \le P(s^{3/2}+\sqrt s E).                 \tag{9}
 \end{split}
\]
证法。先让最后一式右侧另有 $P(M+s^{.75}X)$。误差来自 $\partial\mu$、$\lambda\partial G$、与散度系数交换和 $\mu A$，均满足该界。尤其 $\mu_0$ 已是 $Ps$，$\mu-\mu_0$ 平方小，$s^{.75}\sqrt\delta\|A_{[m]}\|\le s^{.75}E$。写 $H_\alpha=G^{-1}\partial^\alpha(G-G_0)$，
\[
 \partial_t H_\alpha=2e U_\alpha e^{-1}/\sqrt{J_0}
                +\partial^\alpha\mu\,I+E_\alpha,\qquad
 \|\sqrt\delta F \partial_Y E_\alpha\|
      \le P\{s^{3/2}+\sqrt s E+s^{.75}(X+M)\}.
\]
只要有一次交换导落在主系数，余项多求一角导仍只到 $m$，还可能有 $m+1$ 阶的 $G-G_0$ 则必乘小量。取迹和主散度 $\partial_j(H_\alpha)^j{}_i$，后一式用 $A_\alpha$ 先在 $t$ 积分。初值按 §2.1，$A_\alpha(0)$ 为零或 $Ps$。$F$ 向前递减，带它的积分在 $L^2$ 有界。对 $F H_\alpha$ 的无迹部分用二维散度椭圆估计，得到 $X\le P[B_*+M+s^{.75}X]$。最后对 $\mu_t$ 的 $m+1$ 阶项 $u:\partial_Y U_\alpha$ 改用上式的 $\partial_Y\partial_t H_\alpha$，在 $t$ 分部，系数及其一次 $t$ 导有 $Ps^{.75}$。这给 $M\le P[s^{3/2}+s^{.75}(B_*+M+X)]$。联立即 (9)。

椭圆估计及下文的角算子仅对 $F$ 乘场后延零使用，边界无测度项。系数只需角与短导 Lipschitz，一并扩至固定环面乘 $[0,2]$。例如先在闭凸域 $\overline Q_w$ 作最近点投影，复合 $G,J_0,e_0$ 并形成各代数符号。这保留正定性与 Lipschitz 界；不对投影再求导。每层常数统一 $\le P$。

### 2.4 短积分和高阶通量

有
\[
 \begin{split}
 k U_\alpha+\tfrac j2 U_\alpha
       &=\delta\mathcal P\partial A_\alpha+
                 \delta\partial_i V^i_\alpha+\delta L'_\alpha+S_\alpha,\\
 \|\sqrt\delta F L'_\alpha\|&\le P(\sqrt s+E),\\
 \|\sqrt\delta(V_\alpha,\partial_tV_\alpha)\|
            &\le Ps^{.75} B_*,\qquad V_\alpha(0)=0 ,\\
 \int_0^W e^{-w/2}\|S_\alpha(w)\|_{L^2_{t,Y}}dw
            &\le P(s+s^{.75}E).                                  \tag{10}
 \end{split}
\]
解释每类项。(4) 的齐次解将 $\chi,T_{\rm dr}$ 中的 $\chi_0$ 贡献写成 $M_1\chi_0,N_1\chi_0$。$M_1-I,N_1,\partial_tN_1$ 的 $C^1$ 低阶界 $\le Ps^{.75}$，$[m]$ 代价至多 $P(s+E)$。所以 $\theta-\theta_0,\Xi$ 中粗自项先消去，另一项 $\mu\sigma$ 中的 $\mu_0\chi_0$ 只花 $Ps\varphi$，余项的最高交换都带 $s^{.75}$；$\mu-\mu_0$ 直接积分 $\mu_t$。$[\,\partial^\alpha,N_1\chi_0\,]\partial_tu$ 亦如此。由 §2.2 的第三条，均可收入 $S_\alpha$。

其余项用 (5)，将 $a\cdot a_t$ 写成 $|a|^2/2$ 的导数和 $\lambda(a^\sharp,a^\sharp)$。$D(0)$ 是已知 $P$ 界，$K=\operatorname{div}a-D$。在 (4) 对 $\chi,T_{\rm dr}$ 解短积分，及 (6) 的 $\Xi$ 展开 $\partial b$ 后，除显式 $\delta\mathcal P\partial a$ 外，所有超过 (9) 的角导均来自
\[
         \delta\int_0^t C(w,t,Y,z)
                             \partial_i A_\alpha(w,z,Y)\,dz,
                     \qquad j=|\alpha| .
\]
其系数在 (6) 和漂移交换子里还乘 $u,\partial_t u$ 或 $\mu$，连一次 $t,Y$ 导花 $Ps^{.75}$。把 $\partial_i$ 提到外面，取 $V$ 为余下积分。击中 $C$ 的代价入 $L'$。若至少一短导落在整个积分外，则上端项或积分本身只用 $m$ 阶 $A$，因为积分内只需对 $z,Y$ 的场求纯角导，$t$ 导只作用积分核的首端变量。对于 $[\,\partial^\alpha,T_{\rm dr}\,]\partial_t u$，抽出全部导数都在漂移上的一项后，中间项只需 $m-1$ 阶漂移乘 $\|u\|_{C^2}$ 和一阶漂移乘 $\|u\|_{H^m}$，由同一乘积估计给出。因此没有用未控的 $m$ 阶漂移范数去界整个交换子。其余主系数、$b$、$\Gamma$ 的交换按 (9) 和 §2.2 均花 $\sqrt\delta F L'$ 的预算，已知 $\partial a_0$ 在此只需 $P$。这证明 (10)。

对 (10) 的散度项用 R6-I §4.3 的角分部：
\[
 \partial_i(F U_\alpha)=\mathcal R_i\mathcal D(F U_\alpha)
                          +\mathcal R_{0i}(F U_\alpha),\qquad
   \|\mathcal R_i,\partial_t\mathcal R_i,\mathcal R_{0i}\|_{2\to2}\le P .
\]
这是二维去迹散度的右量子化逆，$\xi_i(D^j\xi_j)^{-1}$ 在单位频率圆作 Fourier 展开，系数先乘再作相应零阶乘子，误差只多一次角导。再用
$\mathcal D(F U_\alpha)=\partial_t(F A_\alpha)-F_tA_\alpha-FL_\alpha+D^i(\partial_iF)U_\alpha$
在 $t$ 分部。$V$ 顶端外恒值延拓，空截面延零，因 $V(0)=0$ 无短区间迹损失。故
\[
 \left|\int e^{-w}\delta F U_\alpha\cdot\partial_iV^i_\alpha\right|
                              \le Ps^{.75} B_*^2.                 \tag{11}
\]

最后在 (10)、(9) 分别用 $e^{-w}F U_\alpha$ 和 $e^{-w}\delta J_0 F G^{-1} A_\alpha$ 配对，角主项相消。$e^{-w}$ 的 $w$ 导恰好抵消 $\operatorname{div}(Y/2)=1$。还有左侧 $j/2$ 的正项可扔掉。$F$ 导给两项体积分，上边 $F=0$。误差 $Ps^{.75}\varphi$ 乘末边能量用 $\int\varphi\le P$，$S_\alpha$ 用末边上确界，$\delta L'_\alpha$ 配无权体 $U_\alpha$，$L_\alpha$ 配 $\sqrt\delta A_\alpha$。初边代价至多 $P s^2$。各前缀同样成立，得到
\[
                  E^2\le P(s^2+s E+\sqrt s E^2),
                     \qquad E\le Ps .                            \tag{12}
\]
特别，$m$ 是在估计开始前选定的，但损失指数不随 $m$ 增长。



## 3. 低阶恢复、真实存在和有限串

### 3.1 让 $m$ 超过 $d$，不再控制它的一半阶

固定第一版的参数，可以取 $n=60,\ d\ge 10(n+10)$，任意要求的初值有限阶可先再增大 $d$。在 R4-I (14)–(16) 取公比 $256$ 代替 $32$，其余选择法不变，份额仍有与 $d$ 无关的正下界。按 $G_0^{\pm}\le P$ 在宏观单位有 $\kappa=o(1)$，略留余量后
\[
  A=\omega^{-\alpha+o(1)},\quad
      1/16\le\alpha\le3/16+o(1),\qquad
  s=\omega^{-\alpha/d+o(1)} .
\]
取 $m\ge10^6d(n+10)$。这个取数远大于所需，目的是把插值损失显式限制在小幂。由 (12)
\[
 \|u(w)\|_{H^{m-1}(Q_w)}\le Ps e^{w/2}.                          \tag{13}
\]
确实 $Z=t\partial_t+Y\partial_Y$ 在底边切向，$-ZF=t+|Y|^2/2$ 在 $F$ 小处有固定正下界。对 $Z$ 分部给
$\|f\|_2\lesssim\|\sqrt F f\|_2+\|\sqrt F \partial_{t,Y} f\|_2$，不需在变宽底盘取迹。此步在截面高度趋零的角侧也成立。

在预设 $C^8$ 低阶界时，(6) 的 $\mathcal L u$ 逐点至多 $sP\varphi$，因所有 $a,G$ 低阶受控，$\mu_0$ 本来为 $sP$，$\mu-\mu_0$ 和齐次旋转、漂移的其余作用至少为二小量之积。沿 $\mathcal L$ 积分，$F$ 向过去只增，故 $\sup|u|\le Ps$。在各 $Q_w$ 做 $L^\infty$ 与 (13) 的内插，例如先取 $C^{m-4}$ 再内插，得到
\[
            \|u\|_{C^{n+8}_{t,Y}}\le Ps^{.98}.                   \tag{14}
\]
$e^{W/2}$ 即使用较粗的 $\le P\omega$ 也允许这一数值。因此低阶界确实改进。所有中间 $H^m$ 估计仅用 $C^8$ 的低阶预设，不能以 (14) 作为 $C^{m/2}$ 界。

### 3.2 延拓和初值来源

按 R5-I §§8.1、10 的固定参数论证使用局部相交特征存在。在此没有一根圆柱的全部侧面初值，可改为以下形式。固定参数下，$t=0$ 的每一条所需长段有普通正宽角邻域，例如中心射线直到 $W$ 在原角标仍有半径 $r e^{-W/2}$ 的邻域。沿每条取微小固定盘，由长边存在、几何唯一性得到 $t=0$ 的领。覆盖所需的紧内段所用盘数不要求一致，领宽只要固定参数后为正。长边的领使用原初球短侧真空资料；对每一旋入角线，反向到初球一直留在较大角帽内。盘间先在有余量的核心做局部识别。也可用沿整条线小盘的球面延拓，见 R5-I §10 对 [Luk 定理 2](https://arxiv.org/pdf/1107.0898) 的处理。

在任意光滑前缀中，$F=0$ 为严格未来出流。由 $kF\le-\eta/2,F_t=-1$ 及 $\delta|\partial_Y F|^2\ll\eta$ 有 $g^{-1}(dF,dF)<0$。若前缀停在某 $w_*$，(13)、(4)–(6) 在固定参数下给继续局部条所需的所有有限阶界。恢复 $w$ 导先由 (6) 求 $u_w$，再从短 ODE 求其余量的 $w$ 导，逐阶只消耗固定个角、短导；这里原面所有 $w$ 导对固定参数有限，$R$ 亦有正下界。靠近侧边底角 $c-|Y|^2/4-\eta w-s^{.4}\int\varphi$ 很小时直接用前述已有领，故其余地方取 $w_1<w_*$ 的短初面时高度有固定参数的正下界。可按 R5-I §10 覆盖并延拓少量短初资料，得到对 $w_1$ 统一的继续宽度。前缀的 $F>0$ 在过去因果方向侧边无缺，唯一性拼接后越过停点。若 $\varphi$ 仅连续，可先以稍大光滑函数代替，$L^2$ 同级。

只有在底面为真实单侧首达面时才作物理识别。$t=0$ 生成元是原侧未来依赖域的相对开光滑边，$w=0$ 均取自 R4-I §3 的真实初值局部 AF 领。将光滑特征解按同一底面和同一角点标定贴到保留的内侧，所有初边横向 jets 相容。$w$ 在未来因果方向不减，上图严格出流，过去曲线只能到两初面。固定参数时也可用共同时间函数 $t+C(w)$，令 $C'$ 大于 $|T_{\rm dr}|+1$，其梯度类时，排除内部滞留。初始领和内侧接合的拓扑同 R4-I §10.2，所补光面取严格内片，不复制割迹。故所需区域进入相应 MGHD。若只需实验点可适当略缩 $W$，保留入口余量。此处没有从一个未指定来历的抽象特征解推 AF 开集。

### 3.3 单主项的相对精度

先分别对未扰动资料和只含该 $j$ 的资料用 (13)、(14)。前者称旧解，后者称单项解。以 $\Delta$ 表同 $(w,t,Y)$ 相减。入口初球上 $\Delta u=A U_{\rm in}(t,Y)$，$U_{\rm in}$ 点态 $\le P$，主峰子段上模 $\ge P^{-1}$，早段 $t<.4$ 为零。因为 $\tau$ 等于行列式一的角度量逆乘一次短导的一半，指数微分给 $f'_1$ 乘光滑非零极化，标架和背景变化的归一误差 $sP$。由真空短面自由数据可直接核对。

假设 $\|\Delta u\|_\infty\le A s^{-.10}$。以两解的**绝对** (13) 内插，得
$\|\Delta u\|_{C^5_{t,Y}}\le P A s^{-.15}$。
由 (4)–(6) 沿 $t$ 逐项有
\[
 \begin{split}
 |\Delta(G,\lambda,a)|_{C^2_{t,Y}}&\le P A s^{-.15},\\
 |\Delta\mu|_{C^2_{t,Y}}&\le Ps^{.98} A s^{-.15},\qquad
 |\Delta b|_{C^2_{t,Y}}\le P\delta A s^{-.15},\\
 |\Delta(\chi,T_{\rm dr},(T_{\rm dr})_t,\Xi)|
                      &\le P\varphi A s^{-.15}.
 \end{split}
\]
初边相同，$\Delta\mu$ 的额外小量由短 Raychaudhuri。代入 (6)，漂移也拿到右边，$\Xi$ 及 $\theta-\theta_0$ 本身带小量，$\Delta\Xi,\Delta\theta$ 还乘旧 $u$，$\Delta\sigma$ 乘 $\mu$，故
$|\mathcal L\Delta u|\le P s^{.7}\varphi A$。
这改进连续性界并证明
\[
             \Delta u(w,t,Y)
          = A U_{\rm in}(t,e^{-w/2}Y)+O(Ps^{.7}A).                \tag{15}
\]
该证明只在相同原角标上作长积分，不比较已偏移的观察端。$C=G\lambda$ 的差也满足 (15)，将自由极化乘 $G_0e_0(\cdot)e_0^{-1}/\sqrt{J_0}$，因代数标架沿短向仅有小量改动。尤其没有把 $sP$ 的绝对背景误差拿来和 $A$ 作比较。



08:40:54 UTC 压缩恢复，§3.3 已写。继续把单脉冲恢复为同一份有限串并检验观察。

## 4. 用较低阶恢复完整有限串

上节单项解仅为比较用。以 $c=1.95$ 做单项，$c=1.7$ 做完整串，保留两者共同部分。取 $a_i=e^\xi256^i$，相位 $\xi\in[0,\log256)$，$s_i=T e^{-a_i}$，$A_i=T^{-\sigma_1} e^{-d a_i}$，各脉冲轮廓相同，支在 $1/2<v/s_i<1$，在 $w=0$ 用仿射 $v=st$。以 $j$ 为当前标签的主项。所有 $i<j$ 在 $t\le2$ 恒零。更窄的 $i>j$ 在 $t,Y$ 总阶至 $n+8$ 的**自由数据**代价至多
\[
    P A\sum_{i>j} e^{-(d-n-8)(a_i-a_j)}
                  \le P A\omega^{-12} .
\]
因 $a_{j+1}-a_j=255 a_j$ 且 $d a_j/\log\omega\ge 1/16-o(1)$。短方程和光滑代数换元使 $w=0$ 上 $u$ 的差至 $n$ 阶亦有该界。$t=0$ 处一切 jets 完全相同。这里完整串可先任意有限截断，最后只须保留固定正份额所需的有限多主项。

以下用小标 $r$ 指单项解。为排除“参考解估计不推出全解存在”的问题，在完整串光滑前缀上预设其 $C^8$ 低阶界，建立同样出流。置 $U=u-u_r,\ B_a=a-a_r$，以 $U,B_a,n$ 替代 (8) 中 $u,A,m$ 定义 $E_\Delta$。$X_\Delta,M_\Delta$ 分别由 $G-G_r,\mu-\mu_r$ 定义。则
\[
 \begin{split}
 \|(G-G_r,\mu-\mu_r,\lambda-\lambda_r)_{[n]}\|+X_\Delta
                       &\le P E_\Delta,\\
 \|(\mu-\mu_r)_{[n]}\|+ M_\Delta &\le Ps^{.75} E_\Delta,\\
 \|\sqrt\delta F L^\Delta\|&\le P\sqrt s E_\Delta,\qquad
 \|\sqrt\delta F (L')^\Delta\|\le P E_\Delta,\\
 \|\sqrt\delta(V^\Delta,\partial_t V^\Delta)\|
      +\int e^{-w/2}\|S^\Delta(w)\|_2\,dw
                            &\le P s^{.75} E_\Delta.               \tag{16}
 \end{split}
\]
这里 $L^\Delta,(L')^\Delta,V^\Delta,S^\Delta$ 是以完整串系数为主算子、对差求导的 (9)、(10) 余项，并非把两套估计作三角不等式。说明如下。

* 以 $u_r,G_r,\mu_r,a_r$ 作为给定系数，其 $C^{n+5}$ 界为 $P$，其中 $u_r,\lambda_r$ 还有 $s^{.98}$，$\chi_r,T_r$ 对应为 $P\varphi,Ps^{.98}\varphi$，皆由 (14)、(4)–(5)。光滑系数差对 $H^n$ 的代价至多 $P$ 乘自变量差的 $H^n$，直接把参考场看成有界光滑变量，在其上用零点消失的 Moser 估计。若至少两个差相乘，可留一份差的低阶界。故沿短方程先解 $G-G_r,\mu-\mu_r$，迹差保留 $s^{.75}$。
* (9) 主部为 $\mathcal D U_\alpha$。新项 $(\mathcal D-\mathcal D_r)\partial^\alpha u_r$（此处算子含一次角导）只需参考场 $n+1$ 阶。散度联络差中的主阶 $\partial(G-G_r)$ 乘小 $\lambda_r$ 或小 $\lambda$。$H_\alpha$ 换成 $G^{-1}\partial^\alpha(G-G_r)$，所有 $t=0$ 项消失，故同一迹和散度的估计中 $s^{3/2}$ 项去掉。$\mu_t$ 的主差为 $-(u+u_r):U/J_0$ 及迹平方差，分部时 $u+u_r$ 和其短导都小。
* (10) 的 $\delta(\mathcal P-\mathcal P_r)\partial a_r$ 只花 $(L')^\Delta$ 预算。$k-k_r$ 作用于参考场时，$b-b_r$ 含 $\delta$，$T_{\rm dr}-T_r$ 含 $\chi_0$ 的部分乘 $\partial_tu_r$，其余含 $\delta$ 且最高角阶仍为纯角的 $\int C\partial B_{a,\alpha}$。由 (5) 同理，差核击中参考场的导数后无额外未知导数。$\Xi-\Xi_r$ 和 $\theta-\theta_r$ 均乘小量，$\sigma_r$ 一项乘已小的迹差。于是粗的 $\varphi$ 只与小因子同时出现。此处 $V^\Delta(0)=0$，仍可作 (11)。

沿用出流通量，得
\[
 E_\Delta^2\le P(A^2\omega^{-24}+\sqrt s E_\Delta^2),\qquad
              \|U\|_{C^8_{t,Y}}\le PA\omega^{-11}.               \tag{17}
\]
后一式由 (13) 的 $n$ 阶对应和 $e^{W/2}\le P\omega$。故完整串也闭合预设，并由 §3.2 确实存在。用 $n$ 足够大还保留绝对低阶 (14) 至 $n-5$ 阶。因此 (15) 在**实际初值**和旧解之间成立，无须假定多脉冲在过渡区各自非线性叠加。

后面只用下述个别解绝对低阶。由 (6) 取 $t,Y$ 至四阶导，(14)、短方程和 $\mu_0=O(Ps)$ 给右边及移项的漂移均至多 $Ps\varphi$，(7) 的自项取有利号，依次沿 $\mathcal L$ 积分，得到
\[
 \begin{split}
 \|(u,\lambda,\mu,G-G_0)\|_{C^4_{t,Y}}&\le Ps,\qquad
          \|(a,b/\delta)\|_{C^3_{t,Y}}\le P,\\
 \|(\chi,T_{\rm dr}/s,(T_{\rm dr})_t/s)\|_{C^2_{t,Y}}
       +|\mathcal LG|+s^{-1}|\mathcal L\lambda|&\le P\varphi .
 \end{split}                                                     \tag{18}
\]
最后一项可从 $\mu=\mu_0-\int|\lambda|^2$、$\mathcal L\mu_0$ 和 $u$ 直接求。


## 5. 观察者。直接在短仿射坐标内测量

这一步不须另解光学坐标。以下均以原角标 $y$、原长参数 $x$ 求导，设
\[
 K_x=k/h=\partial_x+\beta\partial_y-D_b\partial_t,\quad
 \beta=R b/h,\qquad D_b=T_{\rm dr}/h,\qquad
       g=-2s\,dx(dt+D_bdx)+G(dy-\beta dx)^2.
\]
$a^p=a/R$ 是物理扭量。由 (18) 在测量帽内，对 $i\le2$
\[
 \begin{split}
 |\partial_y^i G|&\le PR^{-i},&
 |\partial_y^i\beta|&\le PsR^{-1-i},\\
 |\partial_y^i(D_b,\partial_tD_b)|&\le Ps\varphi/(hR^i),&
 |\chi|&\le P\varphi,\qquad |a^p|\le P/R .
 \end{split}                                                     \tag{19}
\]
这里 $R^2/h=r^2/H$ 及逆至多 $P$。不失一般性入口为 $Y=0$。取固有时 $\tau$，单位速度
\[
 V=x_\tau K_x+\zeta L+Y_p,\quad L=\partial_t,\quad
 p=GY_p,\quad {\mathfrak h}=-g(K_x,V)=s\zeta=s(t_\tau+D_b x_\tau).
\]
入口 $\mathfrak h(0)=\omega$，$p(0)$ 为 $P$ 量。由归一和 R5-I §2.1 的联络式
\[
 \begin{split}
 2{\mathfrak h} x_\tau &=1+|Y_p|_G^2,\qquad
 p_\tau=\tfrac12\partial_y g(V,V),\\
 (\log{\mathfrak h})_\tau
  &=-x_\tau\partial_tD_b+2a^p(Y_p)
          -{\mathfrak h}^{-1}
          [G(\chi Y_p,Y_p)/h+x_\tau s\,\partial_yD_b(Y_p)] .
 \end{split}                                                     \tag{20}
\]
例如 $\nabla_{K_x}K_x=-(\partial_tD_b)K_x+s\nabla D_b$，
$\nabla_LK_x=-s(a^p)^\sharp$，$\nabla_{Y_p}K_x=\chi Y_p/h+a^p(Y_p)K_x$。因此 $D_b$ 如有长向尖峰也只花本身和一阶角、短导。

### 5.1 轨道与参考线

取 $0\le t_0=\omega\tau/s\le1$。分别在新旧解上，预设 $\mathfrak h/\omega\in[1/2,2]$，$|p|\le1+|p(0)|$，$\gamma$ 仍在 $F>0$ 中。停前
\[
 \Delta x\le Ps/\omega^2,\qquad
     \Delta w\le Ps/\omega,\qquad |\Delta y|\le Ps/\omega,\qquad
     |Y|\le Ps/\sqrt\omega .
\]
这是由 $h\ge1/(P\omega)$，$R^{-1}\le P\sqrt\omega$ 及 (19)、(20)。下列三项的 $L^2_\tau$ 范数均 $\le P$：
\[
 {\mathfrak e}={1\over R}+{\varphi\over h\omega}
                           +{s^2\varphi\over hR\omega^2}.
\]
第一项直接，第二项用 $d\tau=h\,dw/x_\tau\le P\omega h\,dw$ 和 (2)，第三项为更小乘子。由此 $|p_\tau|+|(\log{\mathfrak h})_\tau|\le P{\mathfrak e}$，且 $|D_b x_\tau|\le Ps{\mathfrak e}$。故
\[
 |\Delta p|+|{\mathfrak h}/\omega-1|+|t-t_0|
                       \le P\sqrt{s/\omega} .
\]
$t$ 本身不必单调，过 $t=0$ 时 $D_b=0$ 且 $t_\tau>0$，故从不出底面。其余边沿和预设均有余量，包括 $x(W)-x_*\ge s^{1/2}/\omega^2$。所以测量实际完成。令
\[
     G_*(t_0)=G(w_*,t_0,y_*),\qquad C_*(t_0)=G\lambda(w_*,t_0,y_*) .
\]
用 (18)、(19)，沿固定原角标作 $w$ 积分，$\int_{w_*}^{w_*+\Delta w}\varphi\le P\sqrt{s/\omega}$，故在真实线上
\[
      G=G_*+O(P\sqrt{s/\omega}),\qquad
      G\lambda=C_*+O(Ps\sqrt{s/\omega}).                         \tag{21}
\]


### 5.2 固定预算的障碍

在 R4-I §1 的角变分恒等式中，$K_A=\partial_{y^A}$，$W_A=K_A+p_A V$ 用平行法标架表示。为免与极化 $C_*$ 混淆，称角一阶项 $C^{\rm ang}_{AB}=(\partial_Ag_{B\mu})V^\mu$。则
\[
 \begin{split}
 M_{AB}&=-g(V,\nabla_{K_A}K_B)
   =\zeta(G\lambda)_{AB}+x_\tau(G\chi)_{AB}/h-\Gamma^i_{AB}p_i,\\
 M_\tau&=W_\tau^\top W_\tau-p_\tau p_\tau^\top-W^\top\mathcal T W-N,
       \qquad N=\tfrac12\partial_y^2g(V,V).
 \end{split}
\]
这里 $\mathcal T$ 是平行法标架里的潮汐矩阵。用 $g(V,V)$ 的坐标二次式，在偏导中固定 $V^\mu$，有
\[
 |C^{\rm ang}|+|p_\tau|+
      {\mathfrak h}^{-1}|g(K_A,\nabla_VK_x)|\le P{\mathfrak e},
 \qquad |N|\le P\{R^{-2}+s^2\varphi/(hR^2\omega^2)\}.
\]
例如第二式中 $\partial_y^2\beta$ 额外费用 $Ps/(\omega R^3)$，但 $s/(\omega R)\ll1$。故 $\|N\|_1\le P$，最后含 $\varphi$ 的一项也可用 $\mathfrak e/R$ 支付。由 (21)
\[
 \begin{split}
 M&=(\omega/s) C_*+O_{L^2_\tau}(P),\\
 W_\tau^\top W_\tau&=MG^{-1}M+
                    O(P[{\mathfrak e}|M|+{\mathfrak e}^2]).
 \end{split}                                                     \tag{22}
\]
第二式将 $W_A$ 与 $Z=V-K_x/\mathfrak h$ 拼成基，Gram 矩阵为 $\left(\begin{smallmatrix}G+pp^\top&p\\p^\top&1\end{smallmatrix}\right)$，逆的左上块为 $G^{-1}$，其余内积误差正是前述三项和 $p$ 的乘积。$Z$ 自身的导数不入式。

若 $\mathcal T$ 有 $\|H_{\rm tid}\|_{L^2_\tau}\le C$ 的原函数，沿用 R6-I §6.2，直接在 $\tau$ 分部，用 $t_0=\omega\tau/s$ 精确线性，得到
\[
 \begin{split}
 C_*(t_0)&=c_*+\int_0^{t_0}C_*G_*^{-1}C_*\,dt+R_*,
                 \quad \|R_*\|_{L^2(0,1)}\le P\sqrt{s/\omega},\\
 \partial_{t_0}G_*&=2 C_* .
 \end{split}                                                     \tag{23}
\]
具体有 $\|M\|_2+\|W_\tau\|_2\le P\sqrt{\omega s}$。变分式乘 $s/\omega$，端点 $M$ 的误差和 $W^\top H_{\rm tid}W$ 在单位段上花 $P\sqrt{s/\omega}$，交叉积分花 $Ps\sqrt{s/\omega}$，(21) 替换逆度量的误差还乘 $Ps^2$。积分常数 $c_*$ 可任意。这里没有对 $G$ 的纯长二阶导或 $\chi$ 的长导作假定。

若新旧两预算均成立，记 $D_C$ 为两 $C_*$ 之差，$c$ 为常矩阵之差。两份 $G_*(0)$ 相同，由 (23)
\[
        \|D_C-c\|_2\le Ps\|D_C\|_2+P\sqrt{s/\omega}.               \tag{24}
\]
而 (15)、(17) 给 $t_0<.4$ 上 $|D_C|\le P A s^{.7}$，在主峰某固定子段 $|D_C|\ge A/P$。前者代入 (24) 锚定 $c$ 后与后者相悖，因 $A\sqrt{\omega/s}$ 有固定幂余量。


## 6. 条件供给命题与有限幂次版

**命题 A。** 在原初值空间 $X$，取固定初相盒和固定预算好集，如 R3-I §1。若 $D$ 上该好集中固定正份额的相点可沿同批 AF 球面 $S_T$、$T\to\infty$，取得 §§1、5 的首达带入口和收缩帽条件 (1)、(2)，则每个 $D$ 的开邻域中存在实际光滑完整真空初值，使其中固定正份额的好标签失去该预算。可只看有限实验并在这些新数据的一小开邻域内保持失败。条件允许标签组逐 $T$ 改变；$P$ 的小幂余量须在组内一致。要求 (2) 至任意所需固定阶是为了能先任意指定有限阶邻域，后取 $d$。

证明。在初值半范的有限阶要求后选 $d$ 足够大，再取 $m,N$。用 R4-I §3 的真空构造给整个球面同一串 (14)（指 R4-I 编号），在 $1/2< v/s_j<1$ 固定非零脉冲。若极化不能全局处处非零，可用有限角图选固定份额，取该图核心上光滑单位极化再向外截断。每个标签有与 $d$ 无关的正概率得到 §3.1 的主项，由对数周期平移、积分和有限截断保留正份额。$d$ 超过实际所需自由初边导数，因此有限串的缩放初值代价至多 $O(T^{\sigma-\sigma_1})$。各标签所需帽子和主项可以不一样，施加的真空数据相同。按 §3.2，测量以前的共同前史保留，新测量在真实 MGHD 内。由 (24) 必不能保留潮汐预算。取失败标签的正份额紧子集，每条真实有限段的严格失败在光滑 Cauchy 稳定及初相点联动下为开性质（可直接用最小原函数的 $L^2$ 范数）。有限覆盖即得所述持久性。若 $D$ 是该好集测度的剩余连续点，则取越来越高的初值邻域得矛盾，指示函数测度对称差趋零用 R3-I §1 的闭图论证。此处所用闭性只与那里的好集定义有关，额外几何条件本身不必闭。

**有限幂次。** 若 $\omega\ge T^{1+2\sigma+\delta_0}$，$\delta_0>0$ 固定，用 R4-I §14 的重标度量 $T^{-2}g$，$x,v,s,h,H,G$ 都按重标单位解释。原角参数还是初球角。要求 $h(W)\ge(PT\omega)^{-1}$，$R^2/h$ 及逆至多 $P$，入口 $x$ 前余长至少 $s^{1/2}/\omega^2$。此版末端角宽最小可以为 $(PT\omega)^{-1/2}$ 量级。取 R4-I (51) 的 $c>0,\ s=e^{-a_j},\ A=T^{-\sigma_1}e^{-d a_j}$，$c\le d a_j/\log\omega\le 2c$，公比改成 $>1+20/c$ 以保 §4 余量，$m$ 取大于 $10^7d(n+10)/c$。$P$ 仍是 $\omega^{o(1)}$。由于 $e^{W/2}\le P\omega$，(13)、(14) 和 §3.3 的内插仍够用。§5 中 $\Delta w\le PTs/\omega$，$|\Delta Y|\le Ps\sqrt{T/\omega}$，$\|\mathfrak e\|_2\le P\sqrt T$，$\|N\|_1\le PT$；$s/(\omega R)\le Ps\sqrt{T/\omega}$。预算重标为 $C\sqrt T$。于是 (21)、(23)、(24) 中 $\sqrt{s/\omega}$ 都换为 $\sqrt{Ts/\omega}$。例如 $\|M\|_2+\|W_\tau\|_2\le P(\sqrt T+\sqrt{\omega s})$，交叉积分乘 $s/\omega$ 后至多 $P(Ts/\omega+s\sqrt{Ts/\omega})$。由 R4-I (51)，$A\sqrt{\omega/(Ts)}$ 仍有固定幂余量。初相盒和初值邻域保持原单位，结论相同。


## 7. 去掉全部混合角导。逐线平方和纯角界版本

08:56:10 UTC。下面改进命题 A，用 R5-I 的原函数修正，补上在收缩区使用它所需的几处变化。最关键是不能使用高阶数一半的低阶预设，本区有面积损失。把 (2) 换成
\[
 \sup_w\|(G_0,G_0^{-1})(w)\|_{C_Y^N(|Y|<4)}\le P,\qquad
 \sup_{w,|Y|\le 3.8}
   \int_0^w|\chi_0(\rho,e^{(\rho-w)/2}Y)|^2\,d\rho\le P.          \tag{25}
\]
$N$ 改为任意所需充分大的固定数，下文 $N$ 可依赖 $m,d$。曲率项形算子的模取 $G_0$，坐标差别 $\le P$。此处第二项只沿初面原射线积分，不含移动轨迹和先取角上确界的积分。若所需帽沿每线还可延长固定倍数的 $h(w)$ 而割前，则由仿射 Raychaudhuri 它自动满足。确实 $\mathcal L\theta_0=-\theta_0-|\chi_0|^2$，前述余长给 $\theta_0$ 的下界，初点给上界，区间长度 $W\le P$。

### 7.1 初边原函数与移动上边

记 $\mathcal L Y_\chi=\chi_0,\ \mathcal L E_0=|\chi_0|^2$，初值为零。则
\[
 \|Y_\chi\|_{C^l_Y}\le P,\qquad
  \|E_0\|_\infty+\|\partial_Y E_0\|_{L^2_w L^\infty_Y}\le P        \tag{26}
\]
在 $|Y|\le3.3$，$l$ 为任意预先指定固定数。前式对任一终层 $w_1$ 固定原角片 $y=y_*+R(w_1)Y$，向后复合时尺度比 $e^{(\rho-w_1)/2}\le1$。用 R5-I (1) 于 $G_0^{-1}\partial_\rho G_0$，先在更大固定盘作截止延拓，所需 $L^2_\rho$ 只沿固定 $Y$。同法给 $e_0^{\pm}$ 的纯角界（二维正交化旋转角是 $A(G_0)\partial_\rho G_0$ 的积分）。$a_0$ 的方程用 R5-I (2)，角导项还有相同比率的衰减核；也可直接写成原角标散度和一次 $R(w_1)$，免去归一化导数。$\mu_0$ 的方程随后直接积分。$t=0$ 的各阶 jets 依 R5-I §3 解，因每一阶 $u$ 的 $\mathcal L$ 只含 $\chi_0$ 乘低阶平滑系数和常规源，后者只要纯角导数，前者以 R5-I (1) 积分。系数的 $\mathcal L$ 只求零角阶，绝对值 $\le P(1+|\chi_0|)$，需小量时还含 $s$。$a_0$ 的 $\mathcal L$ 不需点态，因为它不出现在 $\chi_0$ 的乘子中。这里 $N$ 允许逐级损失有限阶。

后式由 $E_0=\theta_0(0)-\theta_0-\log(J_0/J_0(0))$，起点沿 $\mathcal L$ 回取。$\theta_0$ 逐线有界，且 $\int_{w,Y}|\chi_0|^2\le P$，后者将 $w$ 分单位段作一次有界换元即可。对 $\theta_0$ 作角截止取 $\int|\partial_Y^j\theta_0|^2$，一边全部角导分部到另一边，后者写 $\theta_0=\mathcal L\log J_0$ 再作 $\mathcal L$ 分部。交换只出 (7)，$\mathcal L\theta_0$ 的时空 $L^1$ 界已经具备，$j\le4$ 后用二维嵌入即得 (26)。

改用 $F=c(w,Y)-t$，在 $c>0$ 上取
\[
       \mathcal L c=-T_{\rm dr}(w,c,Y)-\eta-|Y|^2/4,\qquad
              c(0,Y)=c_0-|Y|^2/4,\quad c_0=1.95,\ 1.7 .
\]
设低阶 $|u|_{C^8}\le s^{.75}$。$T_{\rm dr}=N_1\chi_0+\delta V_1$，$N_1,\partial_tN_1$ 的低阶 $t,Y$ 界为 $Ps^{.75}$，$\mathcal L N_1$ 零角阶至多 $Ps^{.75}(1+|\chi_0|)$，$V_1$ 有低阶纯角界。沿固定原角标先得
\[
    c=c_0-|Y|^2/4-\eta w+O(Ps^{.75}),\qquad
           \partial_Y c=-Y/2+O(Ps^{.75}).
\]
后一式只需对 $N_1\partial_Y\chi_0$ 用 (26) 分部，$\mathcal L\partial_Y Y_\chi=\partial_Y\chi_0-\partial_Y Y_\chi/2$，全导击中 $N_1(w,c,Y)$ 逐线可积。$c=0$ 时 $\mathcal L c<0$，过零即停，$c_+$ 延零 Lipschitz。故
\[
 kF\le-\eta/2-|Y|^2/4+Ps^{.75}(1+|\chi_0|)F
\]
且侧边严格出流。截面有统一内锥，靠角侧底棱可用沿角半径往内再稍升 $t$ 的方向；(13) 的 $-ZF$ 在近边仍有固定正下界。


### 7.2 各向异性乘积，处理角侧和底棱

取 $m$ 为足够大偶数，偏导权 $|D_t|_*=1,\ |D_Y|_*=2$。以 $f_{\le m}$ 表此权下至 $m$ 的全部普通导数。在 $Q_w$ 上使用下面的乘积规则。若各自的 $L^\infty$ 只用固定低阶，$L^2$ 用 $m$ 阶，则分配总权至 $m$ 的任意乘积可用至多一次最高阶 $L^2$，其余只用低阶 $L^\infty$。总权至 $m+2$ 且每个因子至多 $m$ 阶时同样成立，可多用二低阶。常数再允许和各场底边 jets 对应的已知项；这些对小场同样小，对差场为零。

证明。各场先减去 $t=0$ 的 $m+2$ 阶 Taylor 多项式，系数在 $|Y|\le3.2$ 已由长面控制并可向外截断。余项在 $t<0$ 延零，考虑 $t<c_+(w,Y)$ 的整块下图。所有所需弱导数延零无边界项。关键是这里上图函数只须 Lipschitz，即使 $c_+=0$ 在外部大片恒成立，任意点往负 $t$ 移 $h$，同时往角向移至多 $C h^2$，小 $h$ 下一定仍在下图。因此可用 $t$ 位移在 $[-2h,-h]$、角位移不超过 $h^2$ 的乘积消矩核作内平滑，完全不求 $c$ 的高阶导数。

具体设 $p<m$，$D^p$ 表权 $p$ 的任一单项。忽略已减的已知项，有
\[
 |D^p f|\lesssim h^{-p}\|f\|_\infty+
          h^{m-p}\mathcal M(|\partial_t^m f|+|\partial_Y^{m/2} f|).
\]
$\mathcal M$ 可取时间和角 Hardy–Littlewood 极大算子复合，先把最高导数延零用于计算。第一项为低频，第二项将相邻平滑尺度之差拆成时间核差乘角核和时间核乘角核差。时间核差用 $m$ 重原函数，角核差用 $m/2$ 重（角核取坐标乘积，各坐标依次换尺度）。消去足够多矩，原函数紧支在原尺度内，$D^p$ 全给核，逐尺度求和即得。上式对任意足够小 $h$ 成立。优化给 $L^{2m/p}$ 插值，若最优半径较大另加 $C\|f\|_\infty$，只在原有界区域取范数。于是总权 $\le m$ 的乘积按 Hölder、Young 得所述规则。总权 $m+1,m+2$ 时，如至少两因子有权 $\ge2$，对每个这样的因子先提出权 2 的导数为基场，使用偶数 $m-2$ 插值；剩余权之和至多 $m-2$。若只有一个则其余均为低阶。证明对各差变量单独齐次，遇到已知的参考场就用其直接有界的 $C^{m+2}$（在差方程此处 $m$ 换成 $n$）。特别若积中含两个小变量，可以保留一个低阶小量。这里的底边 jets 代价也可在作各乘积之前一次性剥离。

此规则对短 ODE 中的矩阵基解可先把基解作为场估计，因它的正次短导由微分方程给出，纯角最高自项在短积分的系数为 $Ps^{.75}$。低阶及底边 jets 由 ODE 直接解。含积分的角主项也可先提出积分首端矩阵，按 (4)–(5) 逐个操作。积分余项如为 $\int C\partial A$，其低阶用已知固定低阶，高阶在内部乘积按本节规则，至多高出 $m$ 两个权者如下节单独抽取。没有把带 $F$ 的最高 $\partial G,\partial\mu$ 参加无权插值。

### 7.3 最高阶、原函数修正和面积损失

按 R5-I (11)，改本稿 (8) 中阶数为上述权，体积分多加
\[
        s^{.1}\int e^{-w}F|\chi_0|^2|u_{\le m}|^2 .
\]
以下 $E$ 指此新范数的平方根。权 $\Lambda=1-s^{.1}E_0$，在配对的两边同乘。每个 R5-I 体积分均再乘 $e^{-w}$，上确界取 $e^{-w/2}$ 乘截面 $L^2$ 范数。由 (7) 多出的 $j/2$ 在左边，面积项与漂移散度恰消。下面逐条列出其他修改。

1. 不含粗系数 $\chi_0$ 的估计照 R5-I §§5–6，那里 $q$ 换为 $\delta$，除 $X,M$ 外要加 $Z_1=\|\sqrt\delta F\partial_Y u_{\le m-1}\|$。对 $a_t$ 的 $m-1$ 阶交换，左侧 $A_{\le m-1,t}$ 已控，故椭圆给 $Z_1\le P[B_*+M+s^{.75}(X+Z_1)]$。在 $X,M$ 的证明中，仅一个短导落在散度主系数或标架时需用 $Z_1$，系数带 $s^{.75}$。于是 (9) 原样且 $Z_1\le P B_*$。在 (10)，$\partial A_{\le m-1}$ 超出预算时，要么是 $\mathcal P_t\partial A_{\le m-1}$，要么来自积分上端或积分内部乘小量。全部用 $\partial V$，$V_t$ 至多 $A_{\le m}$ 或去掉积分的一项。$V(0)$ 非零时为已知 $Ps^{1+.75}$ 以下的项，$A(0)$ 的正次短导有 $Ps$。延拓 $V$ 用 $V(0)+\int_0^{\min(t,c_+)} V_t$，把 $V(0)$ 在空截面置零即可。底边积分由相同预算支付。$b\partial_Y$ 中的超阶项用 $Z_1$。其余每项总权至多 $m+2$，每因子至多 $m$，故 §7.2 足以替代 R5-I 的半阶预设。
2. 只有 $\Lambda$ 把角导代价增至 $\|\partial_Y E_0\|_{L^2_w L^\infty_Y}$。它在 $b\partial_Y\Lambda$ 项用末边上确界，在 $\partial V$ 分部和主符号配对项用一份末边上确界及另一份带权体积。由 (26) 均够用。$\mathcal L\Lambda=-s^{.1}|\chi_0|^2$ 支付 $F$ 内全部未求导尖峰。具体，(6) 中粗项若无导数落在 $\chi_0$，则已知零阶源 $Ps|\chi_0|$ 的时空 $L^2$ 有界，其余以 $\sqrt F|\chi_0|$ 乘最高变量。这里需带权乘积，处理见下一段。


3. **带尖峰的乘积不能直接作无权驯服。** 上条中的最高变量指某一因子已经恰为权 $m$。此时其他因子至多一次短导，因为粗项总权至多 $m+1$。沿短向的 $G,\mu$ 及基矩阵积分在 $\sqrt F|\chi_0|$ 权下仍有界。对于它们的乘积中再次有最高变量者保持这一处理；若无则并入下一类，用原函数修正。具体可将它们在 $t$ 方程中逐次变分，保留只有一个未知因子的线性积分项（用基础矩阵表示其核），其余展开至各被求导因子均为 $u,G_0,e_0,\mu_0$ 或基矩阵的低阶分量。$G_0,e_0,\mu_0$ 的高纯角阶为已知量。线性项中的权 $m$ 变量有系数 $Ps^{.75}$，故支付代价至多 $Ps^{.70} E$。若最高是已知量，粗源系数至多 $Ps$ 或含至少两小量。注意**凡余下分配的若干因子合计高阶但各自低于 $m$ 者，一概不能取 $\sqrt F|\chi_0|$ 权作上述插值**。
4. 对这些余项及有角导落在 $\chi_0$ 的项，统一写成
\[
       (\partial_Y^i\chi_0)\,f_\alpha,\quad
 i\ge0,\qquad f_\alpha\text{ 总权}\le m+1-2i,\quad
              \text{每个未知因子权}\le m-1 .                   \tag{27}
\]
当 $i=0$ 此处只收上条未处理的乘积。所有 $f_\alpha$ 只含 $u,G,\mu,G_0,e_0,\mu_0$、这些量的平滑函数和短向线性 ODE 基解及短积分。不含 $a_0$ 或其角导，不含 $a$。所有未求导的这些场及只取所需 $t$ 导的 $\mathcal L$ 界为 $P(1+|\chi_0|)$（取少量短导用 (6) 即可，取任意多的只在 $t=0$ 用 jets）。长初面系数的角导若需作 $\mathcal L$ 微分，也按下述平滑移导处理。

给出 (27) 的修正细节。取固定 $Y$ 盘的二进块，截止在 $3.3$ 内、$3$ 上恒一。由 (26) 和单位长分段的时空平方界，
\[
 \|\partial_Y^i\chi_{0,j}\|_{L^2_wL^\infty_Y}
       \le P2^{(i+1)j},\qquad
 \|\partial_Y^i Y_{\chi,j}\|_\infty\le P_L 2^{-Lj} .
\]
块与 $\mathcal L$ 的交换在 $Y_\chi$ 上产生的误差也有后一个界（减低一阶纯角阶即可），包括截止项。取 $2^{j_*}\asymp s^{-1/(200(m+2))}$，低频直接用两 $L^2_w$ 配末边上确界，费用至多 $P s^{-.01}(s+s^{.75}E)$。高频时，对 $f_\alpha$ 的**每个被求导场分别**在求导后做 §7.2 的向下平滑，尺度 $h_j=2^{-(m+4)j}$。保留同一个短积分结构，场对 $t<0$ 用底边 Taylor 多项式，不越上图。称结果 $f_{\alpha,j}$。有
\[
        \|f_{\alpha,j}-f_\alpha\|
                \le P h_j(s+s^{.75}E).                          \tag{28}
\]
这是无权乘积规则（只有 $e^{-w}$ 体权）。逐因子望远镜，时间平滑误差多一短导，仍在 $m$ 内。角平滑误差多一角导，若该因子本来权 $m-1$，因 $m$ 偶，必有短导可移给时间核，代价 $h_j^{-1}$，仍剩 $h_j$。若总权达到 $m+3$，在 §7.2 中改为提出 4 个权为基场，用 $m-4$ 插值；能提出 4 的因子若不到两个，其余本来就是低阶。平滑和有界平移在所需 $L^p$ 上常数统一，短积分用 Minkowski 或 $\|\int_0^t f\|_{L^p}\le C\|f\|_{L^p}$。已知源仅含 $Ps$，线性化最高变量一律另有 $s^{.75}$。对 $i=0$ 已知底边项经 Taylor 延拓有相同代价。

于是以
\[
 R_\alpha=\sum_{(27)}\sum_{j>j_*}
                   \partial_Y^iY_{\chi,j}\,f_{\alpha,j}
\]
改 $D^\alpha u$ 为 $D^\alpha u-R_\alpha$。在 $kR_\alpha$ 中，击中原函数的主项还原 (27) 的高频，误差由 (28) 配 $2^{(i+1)j}$ 可和。其余所有导数移给核，长向一次导最多留给未求导的场，$t<0$ 的 Taylor 延拓也有前述逐线 $\mathcal L$ 界。$Y/2$ 与平滑交换只花核代价。短积分核可写成两端基矩阵相乘，故这些代价均为 $P2^{C_mj}$，含一次长导时以 $L^2_{w,t,Y}$ 计，利用 $\|\chi_0\|_{L^2_{w,Y}}\le P$。取 $L$ 足够大，$R_\alpha$ 及其一阶 $t,Y$ 导的上确界、其余误差的 $L^1_w L^2_{t,Y}$ 都可压到 $s^b$，任意预给固定 $b$。这个修正也支付上面带权乘积中的**所有中间分配**，因此没有假定尖峰权上的极大算子有界。$j/2$ 在 (7) 的交换项中作用到修正时仅为固定因子（此处 $j$ 指导数个数）。

结论为
\[
 E^2\le P(s^2+s^{.99}E+s^{.4}E^2),\quad E\le Ps^{.99}.           \tag{29}
\]
用于差方程，令 $n$ 为足够大固定偶数（例如 $n=160$），$d\ge10(n+10)$。先在单项和旧解取 $m\gg d(n+10)$，必要时再乘一个足够大常数，令 (13) 中 $H^{m-1}$ 改为 $H^{m/2-2}$、$s$ 改 $s^{.99}$。由 (6) 沿 $\mathcal L$ 积分仍有 $\sup|u|\le Ps$，故 (14) 仍得。§3.3 亦只沿原角标用 $\int|\chi_0|$，仍给 (15)。在完整串与单项间作 $n$ 阶差，所有底边 jets 相同，参考场纯 $t,Y$ 导由 (14) 给出。上面 (28) 及低频代价中的独立项 $s$ 消失，每个非修正乘积含至少一个差，最高差乘小量，参考场的 $\mathcal L$ 只在估修正时用。高频修正不必保留差因子，取 $b$ 充分大使 $s^b\le A\omega^{-15}$ 即可，因 $d$ 固定。故 (17) 保持。继续局部真解同 §3.2，用 $c_0$ 间固定余量。


### 7.4 粗长向下的观察。先在固定原角标上消漂移

此时 (19) 关于 $D_b$ 的一二角导不再可用。取 $|Y|\le1$，上边 $c_0=1.7$ 时 $0\le t\le1.35$ 可用。仍有各低阶 $u,\lambda,\mu,G-G_0$ 的 $Ps$ 界。证明为 R5-I §9.1 的固定角积分，但可先固定任一终层 $w_1$，在 $y=y_*+R(w_1)Y$ 对整段 $[0,w_1]$ 使用，向早处角微分只多出 $\le1$ 的比率。具体，在 (6) 的 $\mathcal L u$ 中，粗项写成 $\chi_0$ 乘光滑系数，系数及纯 $t,Y$ 低阶导为 $Ps$，一次 $\mathcal L$ 不加角导为 $Ps(1+|\chi_0|)$，来自两小量乘积或 $\mu_0$。对 $Y_\chi$ 用 R5-I (1) 后，无粗项者直接积分，取固定多余纯角阶后嵌入即可。$\mu$ 用短方程。故亦有
\[
       |\mathcal LG|+s^{-1}|\mathcal L\lambda|
                    \le P(1+|\chi_0|).
\]

求 $t=\Phi(w,r_0,Y)$，$\mathcal L\Phi=-T_{\rm dr}(w,\Phi,Y)$，$\Phi(0,r_0,Y)=r_0$。对任意足够的低阶 $l$（下文取 $l=6$）有
\[
                   \|\Phi-r_0\|_{C^l_{r_0,Y}}\le Ps .            \tag{30}
\]
这里粗乘子 $\chi_0$ 前为 $N_1(w,\Phi,Y)$，其纯角、参数 $H^j$ 代价为 $Ps$ 乘 $1+\|\Phi-r_0\|_{H^j}$，$j\ge l+3$，$\mathcal L$ 全导仍逐线平方可积。R5-I (1) 可在每一终层的固定原角片上用，$r_0$ 作第三个空间变量。为使各终层的 $H^j$ 低阶换元不损失角面积，可用下法。对每个目标终层 $w_1$，自始至终在同一固定原角盘 $y_*+R(w_1)Y$ 上作连续性估计，$H^j$ 用该盘的 $Y$。截止延拓可用固定盘和参数区间的有限阶局部反射（每点有限个固定变换，保持逐线平方界）。这一盘直到 $w_1$ 有共同的短高度，所有非 $\Phi$ 场已有逐点纯导界。故 Gronwall 型吸收不涉及跨半径的 $H^j$ 比较。以 $H^j$ 差至多 1 启动，R5-I (1) 直接得 $Ps$，其余 $\delta V_1$ 项同级。上述 $u$ 的固定角积分也可作同样处理。

写 $t=D(w,z,Y)=\Phi(w,\rho(w,z,Y),Y)$，求
\[
 \mathcal L D+T_{\rm dr}(w,D,Y)+b(w,D,Y)\partial_Y D
                   +\tfrac{\delta}{2}|\nabla_YD|^2=0,\quad D(0,z,Y)=z .
\]
$\rho$ 的 Hamilton–Jacobi 方程除 $Y\partial_Y/2$ 外系数都有 $Ps$ 界，因 (30) 且 $\Phi_{r_0}$ 接近 1。此处必须注意 $Y/2$ 的向前膨胀。可在 $|Y|\le1-\eta w$ 上用特征延拓，侧面向外，角动量 $P_\rho=\partial_Y\rho$ 的方程左边有 $+P_\rho/2$，右边至多 $Ps(1+|P_\rho|^2)$（在有界范围）。对 $\rho$ 的 $j$ 次角导和参数导，主输运外左边同样有 $j/2$（$j$ 只计角导），余下为有界范围内 $Ps$ 乘各阶多项式。二阶的 Riccati 项也有 $Ps$。沿特征逐阶积分，保持 $C^4$ 差 $\rho-z$ 为 $Ps$，特征变分在固定参数下可逆，过去侧不需额外数据。故在核心有
\[
 \|D-z\|_{C^4_{z,Y}}\le Ps,\qquad
 |\mathcal L D|+|\mathcal L D_z|\le Ps(1+|\chi_0|).
\]
$v=sz,\ Q=D_z$，$D(w,0,Y)=0,\ Q(w,0,Y)=1$。按 R5-I (30) 换回原角标，
\[
  g=-2Q\,dx\,dv+\widetilde G(dy-\beta\,dx)^2,\qquad
   \beta=(R/h)(b+\delta\nabla_YD),\quad \widetilde G=G(w,D,Y).
\]
$Q,\widetilde G$ 至二次 $y$ 导的代价为 $P R^{-i}$，$\beta$ 为 $PsR^{-1-i}$，$|\partial_v\beta|\le P/R$；长向形算子 $\widetilde\chi_3$ 和 $k_x\log Q$ 的模 $\le P(1+|\chi_0|)/h$，$k_x=\partial_x+\beta\partial_y$。这几式皆不求 $\chi_0$ 的角导。

### 7.5 用 (26) 追踪真实测地线

在光学坐标中取 $\mathfrak h=Q v_\tau$，仍有 $2x_\tau\mathfrak h=1+|Y_p|^2$，$p=\widetilde G Y_p$。$|p_\tau|\le P/R$，由 R6-I §6.1 的光学联络式，
\[
 |(\log\mathfrak h)_\tau|
      \le P\left(R^{-1}+{1+|\chi_0|\over h\omega}\right)
\]
在同一自洽条件下。此处 $\chi_0$ 沿实际角路径。由 (26)
\[
 \int_I|\chi_0(w,Y(w))|^2dw
     \le P\left(1+\|Y'-Y/2\|_{L^2(I)}\right),\quad
 \int_I|Y'-Y/2|^2dw
      =\int {h\over R^2x_\tau}|y_\tau|^2d\tau\le Ps .
\]
第一式将 $E_0$ 沿路径积分，第二式用 $|y_\tau|\le P$ 及测量长度，正是 $R^2/h$ 的比率起作用。于是 §5.1 的 $\mathfrak e$ 可用前述括号替代，$L^2$ 范数至多 $P$（重标版 $P\sqrt T$）。选 $t_0=D(w_*,z,0)$ 为测量参数。沿线 $|Q-Q(w_*,z,0)|\le P\sqrt{s/\omega}$，由先沿固定原角标积分再用角低阶界得到，故 $(s/\omega)(t_0)_\tau=1+O(P\sqrt{s/\omega})$，$|D(w,z,Y)-t_0|\le P\sqrt{s/\omega}$。在重标版统一改用 $\sqrt{Ts/\omega}$。这样 (21) 仍成立。$M$ 的主项为 $v_\tau Q G\lambda/s$，$N$ 只花 $P/R^2$，$C^{\rm ang}$ 和 $\mathfrak h^{-1}|g(K_A,\nabla_V k_x)|$ 用同一 $\mathfrak e$。因此 (22)–(24) 保持，二次项换参数的误差再乘 $Ps^2$。两解各自选光学图，仅比较 $t_0$ 数值，故 (15)，无需比较光学变换差。这个证明将命题 A 的混合要求降到 (25)，相流角投影和新旧开带的预设都不需要。


## 8. 与 R7-G §7 的接口和停点

09:04:18 UTC 检查 R7-G (17)–(19)。在 (25) 版本也可得其单线下界。把 §7.5 的实际观察时间放至 $1.12\,s/\omega$，仍在光学图与 $c_0=1.7$ 的共同域内。若定义
\[
 e=\Delta\inf_{H'=\mathcal T}\int_0^\Delta |H|^2d\tau,\qquad
       \Delta=s/\omega\quad(\text{重标版物理 }\Delta=Ts/\omega),
\]
则 (23) 误差为 $P(\sqrt\Delta+\sqrt e)$，因为唯一使用原函数的是一次分部。$t_0$ 在观测末端可能小于 1，但超过任何预定的固定主峰子段，故可统一在略小固定段写 (23)。重标时 $e$ 不变。直接得
\[
        \min(1,e_{\rm old})+\min(1,e_{\rm new})\ge A^2/P .
\]
于是依 R7-G 的图和共同入口条件，可用其余量支付。没有为得到此单线不等式要求两张延拓图同时存在。

**当前最强结论**为命题 A 加 §7 的 (25) 替换。按 $R=r e^{-w/2}$ 检验原入射面，$k$ 阶原角导数可有 $P R^{-k}$ 增长，径向除逐射线平方量外无需任何混合导数。其余开带与观察者均从真空初边作出，初值保持原空间与同一份 AF 连串。高阶面正则性目前随指定邻域阶数而增，不允许只把逐射线光滑理解为 (25)。先前 R5-I 是半径 $P^{-1}$ 不退的宏观帽，此处末端可以到 $(P\omega)^{-1/2}$，幂次版可到 $(PT\omega)^{-1/2}$。新依赖为二者结合时的驯服乘积和高频修正，并非对前面独立候选的外部终审。

**首个实质缺口**仍是一般弱出口是否给足够份额穿过这样的入射面，或在共同入口投影意义上满足 R7-G 的代价阈值。即便给了大频率和一条严格割前的 ray，纯角高导、$G_0^{-1}$ 的次幂控制及帽内割迹余量均不是 (25) 的逐线积分能直接推出。此稿不据条件结论填平原题。


### 8.1 末项尺度观察

给定有限邻域并选好 $d$ 后，还可令 $r=s^{(1-\nu)/2}r_0$，$r_0^{\pm}\le P$，任意**固定** $0<\nu<1$。此时几何小量统一以 $s_0=s^\nu$ 代替，$\delta=s_0 H/r_0^2$，短初边绝对界 $Ps\le Ps_0$。角导只会因初盘缩小而降。高阶 $m$ 再增 $1/\nu$ 倍，(15) 的误差用 $s_0^{.7}$。§7.5 的路径平方代价变为 $Ps_0$，$\|\mathfrak e\|_2$ 增加因子 $s^{-(1-\nu)/2}$，故 (23)–(24) 几何误差改为 $P\sqrt{s_0/\omega}$（重标版多 $\sqrt T$）。例如主 $M$ 只界为 $P(\omega/s)s_0$，轨道替换的误差在乘 $s/\omega$ 后有额外 $s_0$，仍够用。$A\sqrt{\omega/(T s_0)}$ 仍有固定幂余量。此条是进一步可用的固定邻域尺度，不能取 $\nu$ 随序列趋零。

09:09:55 UTC 读数已过负责人停点，以上为最后自然收尾。按 08:09:11 起计约 61 分钟自然主攻，常规压缩恢复已记，读数间隔全计，无另补时。R7 交接后等下一轮。
