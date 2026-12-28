# OP56-025 R5 · I 席。仅以原入射端控制真实真空响应

UTC 2026-12-27 05:49:14 接本轮主攻派单。按 R5-全局审视与席位说明（共 R1–R15），本轮 06:49 UTC 滚动交接。题目、初值与泛型同负责人全局说明。先攻 R4-I §17.2 的主要混合导数障碍，再视所得选择真正 AF 可见性的下一步。


## 1. 沿生成元的无角阶损失积分

先加强 R4-I (45)。在角环面 $Y$，$\rho\in[0,W]$ 为长向，$H^m=H^m(Y)$。记
\[
 P_m(A)=\sup_\rho\|A(\rho)\|_{H^m},\qquad
 F(A)=\sup_{y\in Y}\Big(\int_0^W|\partial_\rho A(\rho,y)|^2d\rho\Big)^{1/2}.
\]
以下对每一份光滑解估计；要点是常数不需要混合导数。令 $m>1$，$U(w)=\int_0^w A(\rho)\partial_\rho B(\rho)d\rho$。有
\[
 \begin{split}
 P_m(U)\lesssim_m\;&
   P_m(A)\sup_\rho\|B\|_\infty+P_m(B)\sup_\rho\|A\|_\infty\\
  &+\|A\|_{L^2_\rho H^m}F(B)+\|B\|_{L^2_\rho H^m}F(A).             \tag{1}
 \end{split}
\]
$F$ 是逐角取平方积分后再上确界，不能误作 $\int\sup$。尤其右边并不需要 $H^{m+\delta}$。在角小片可先局部化，或用固定尺度的重标延拓；在此只用角环面。

证明。在光滑非齐次二进分解 $A=\sum_{j\ge0}A_j$ 中，先加 $A_j\partial_\rho B_{\le j}$。低频截断卷积核的 $L^1$ 统一有界，故
\[
       \left\|\int_0^w A_j\,\partial_\rho B_{\le j}\,d\rho\right\|_{L^2_y}
              \le C\|A_j\|_{L^2_{\rho,y}}F(B)
\]
由逐角 Cauchy。其频谱在半径 $C2^j$ 以内，不需与零频隔开。投到第 $k$ 块后乘 $2^{km}$，用 $2^{(k-j)m}$ 在 $j\ge k-C$ 上可和，离散 Young 给所需平方和。剩余项 $A_{<j}\partial_\rho B_j$ 先分部积分，端值用角低频截断的 $L^\infty$ 控制，其余同上。证毕。

该式还有一阶形式。若 $m>2$，对固定角导 $\partial$，
\[
 P_{m-1}\left(\int_0^w A\,\partial_\rho\partial B\,d\rho\right)
 \ \lesssim_m\
   P_m(A)P_m(B)
  +\|A\|_{L^2_\rho H^m}F(B)+\|B\|_{L^2_\rho H^m}F(A).              \tag{2}
\]
证明仍逐项。低频上额外的 $\partial$ 只花 $C2^j$，高频上也是 $C2^j$，正好抵消 $m$ 变 $m-1$；在低高部分的端值由 $\sup\|A\|_\infty P_m(B)$ 控制。若把导数给 $A$，也可由乘积微分和 (1)–(2) 得。重要的是 (2) 不能直接替换 $L^2_{\rho,y}$ 所给的总曲率通量，需有 $F$ 一侧的逐角界。


05:55:46 UTC 压缩恢复，(1)–(2) 已在。继续寻找直接处理角能量顶阶的结构。


## 2. 改用短向仿射参数。三个结构

这是本轮继续 (1) 的新选择。以下先在任一光滑发展中推方程。保留 R4-I §§8、12 的重标，$q_0=s h(w)$，$h=H e^{-w}$，$0<H\le P=s^{-o(1)}$，$0\le w\le W\le P$。令 $t$ 是每条短生成元的仿射参数，$dt=Q dz$，同时角标沿短向携带。在长边 $t=0$ 归一化 $g(\partial_w,\partial_t)=-q_0$。以后本稿简写 $q=q_0$。有
\[
 g=-2q\,dw(dt+T dw)+G(dy-B dw)^2,\qquad
 L=\partial_t,\qquad k=\partial_w+B^A\partial_A-T\partial_t,
 \qquad T=B=0\quad(t=0).                                    \tag{3}
\]
特别 $k$ 在一般截面不必测地。写 $\chi,\lambda$ 为 $k,L$ 的屏形算子，$\theta,\mu$ 为迹，$\sigma,\tau$ 为无迹部，$a_A=-q^{-1}g(\nabla_Ak,L)$。角联络和度量内积取 $G$，$K$ 是其 Gauss 曲率。屏协变导 $D$ 由全联络正交投影。除 $B$ 以外角分量均按 $\partial_A$ 写。$t=0$ 上 $\chi=\chi_0$，$G=G_0$，原长面 $p_3=-1$ 故 $T_t(0)=0$。

### 2.1 方程和核对

在真空中有
\[
\begin{aligned}
&G_t=2G\lambda,\qquad B_t=-2q a^\sharp,\qquad
  a_t=\operatorname{div}\tau-\tfrac12\nabla\mu-\mu a,\qquad
  \mu_t=-|\lambda|^2,\\
&\partial_t\theta=q(-\operatorname{div}a+|a|^2-K)-\theta\mu,\qquad
 D_t\sigma=q\,\mathrm{tf}(-\nabla a+a^2)
             -\tfrac12\mu\sigma-\tfrac12\theta\tau,\\
&T_{tt}=-q K-\theta\mu+\chi:\lambda+3q|a|^2,\\
&D_k\tau=q\,\mathrm{tf}(\nabla a+a^2)
           +T_t\tau-\tfrac12\theta\tau-\tfrac12\mu\sigma,\\
&K_t=\operatorname{div}C-\mu K,\qquad C=\operatorname{div}\tau-\tfrac12\nabla\mu .
\end{aligned}                                                     \tag{4}
\]
为避免将不仿射项混入符号，核对如下。$d=-a$ 因 $q$ 仅随 $w$ 变，$\nabla_L L=0$，$\nabla_L k=-q a^\sharp$，$\nabla_k L=q a^\sharp+T_t L$，$[k,L]=2q a^\sharp+T_t L$。又 $\nabla_k k=(-1-T_t)k+q(\nabla T)^\sharp$，故在长边 $T_t=0$。在 $g(R(k,L)L,k)$ 中，$-\nabla_L\nabla_k L$ 给 $qT_{tt}-q^2|a|^2$，$-\nabla_{[k,L]}L$ 给 $-2q^2|a|^2$，合计等于 $-q^2 K-q(\theta\mu-\chi:\lambda)$。$D_k\lambda$ 的计算照 R4-I (12)，只多 $T_t\lambda$，因 $[k,\partial_A]$ 的 $L$ 分量打在 $L$ 上为零；$D_t\chi$ 不使用 $\nabla_k k$。另两条约束是 $\operatorname{Ric}_{LL}=\operatorname{Ric}_{LA}=0$，只沿 $L$ 微分，最后一式用曲率变分。

另记 $D=\operatorname{div}a-K$，则
\[
 D_t=\operatorname{div}(-\mu a)-2\lambda:\nabla a
       -(2\operatorname{div}\lambda-\nabla\mu)\cdot a+\mu K .       \tag{5}
\]
此行 $D_t$ 指标量 $D$ 的普通 $t$ 微分。可用 $K=\operatorname{div}a-D$ 解此 ODE。由此可见 (4) 中的 $K$ 只需一阶角导，不必用二阶角导直接展开 $G$。

### 2.2 大的入射量只作零阶系数

由 (4) 在 $t$ 方向先解 $\chi,T$，得严格分解
\[
 \chi=M[\lambda,G]\chi_0+q X,\qquad
 T=N[\lambda,G]\chi_0+q V.                                      \tag{6}
\]
$M$ 为齐次形算子 ODE 的基解，$M(0)=I$，$M-I=O(\int|\lambda|)$，$N(0)=N_t(0)=0$ 且 $N_{tt}\chi_0=(\lambda-\mu I):M\chi_0$。$X$ 是 $\nabla a,a^2,K$ 的 Volterra 积分，$V$ 是同类积分而且至少二重。**不在 (6) 内出现 $\nabla\chi_0$**。这一步若改用 $k$ 无漂移的长向参数而不改短向仿射，一阶角能量还要估第二个扭量 $d$，其散度方程中有 $(a-d)\nabla\theta$ 和相应的角标导数损失。

沿 $t=0$ 用 $G_0$ 的屏平移正交标架 $e_0(w,y)$，$e_{0,w}=-\chi_0 e_0$。可由 R4-I §12 的二维角度积分或 (1) 得到 $e_0$ 及逆所有固定纯角阶次幂界（下称 $P$ 界）。在每个 $(w,y)$ 处沿 $t$ 平移此标架，$e_t=-\lambda e$。屏分量 $e^{-1}\tau e$ 的 $k$ 导数只再有斜对称旋转，旋转系数在 $t=0$ 恰为零。置
\[
      u=\sqrt{J_0}\,e^{-1}\tau e,\qquad J_0=\sqrt{\det G_0}.
\]
$\partial_w\sqrt{J_0}=\tfrac12\theta_0\sqrt{J_0}$ 消去 $\theta_0\tau$ 主项。可不微分 $e_t$ 的高角阶，直接用屏曲率算旋转。后面写明其表达式。这种标架和重标的目的是使 $u$ 方程每一项 $\chi_0$ 在 $u$ 的线性化中都带小量，唯一例外是 $\mu(0)$ 由短向初值给出时的独立源项。



实际计算可用更简便的代数标架（以下统一取这个），$H=e_0^{\mathrm T}G e_0$，$e=e_0 H^{-1/2}$，仍记 $u=\sqrt{J_0}e^{-1}\tau e$。它在 $t>0$ 不必平移。写 $\Omega=e^{-1}D_ke$。由
\[
 kG=2G\chi-G\partial B-(\partial B)^{\rm T}G,\qquad
 D_ke=ke+(\chi-\partial B)e,\qquad
 ke_0=-\chi_0e_0+B\partial e_0
\]
直接代入，$\Omega$ 是 $\chi,\chi_0,\partial B,B\partial e_0$ 的线性组合，系数为 $G,G_0,e_0$ 的光滑函数。$G=G_0,\chi=\chi_0$ 时前两项恰好相消。因此
\[
 k u=q\,\mathcal P(\partial a)+q\,\mathcal P(-\Gamma a+a^2)
       +(T_t-\tfrac12(\theta-\theta_0))u
       -\tfrac12\mu\sqrt{J_0}\,e^{-1}\sigma e-[\Omega,u],         \tag{7}
\]
其中 $\mathcal P$ 包含 $\sqrt{J_0}$、$G^{-1}$、两次标架变换和对称去迹。所有 $\chi_0$ 的系数只由 $G_0,e_0,J_0,u$ 和 $\lambda,\mu,G$ 的 $t$ 积分生成，不含 $a$，不含角导。而 $G,\mu,\lambda$ 由 $u$ 和 $G_0,\mu|_{t=0}$ 逐 $w,y$ 作 $t$ 向 ODE 得到。若 $u=O(s^\alpha)$，$\mu|_0=O(sP)$，则 (7) 右边含 $\chi_0$ 的系数除 $-\mu|_0\sqrt{J_0}e_0^{-1}\widehat{\chi_0}e_0/2$ 这一项（已连 $\chi_0$ 写出）以外为二阶小量。$T=N\chi_0+qV$ 的 $N$ 只是一阶小量，但它乘 $\partial_t u$，未交换时是流场的一部分。

### 2.3 代价和目标

这里要使用**固定有限阶**的短向导数。对于 R4-I (14) 取 $d$ 高于该阶数，在 $t\le2$ 内所有所需阶 $\partial_t G$ 和 $t,y$ 导数在 $w=0$ 上仍为 $sP$。但不能既要求短向阶数高于 $N(d)\gg d$ 又要求 $d$ 大于该阶。所以本方案必须同时控制同一仿射标定下两解的差，不能交回 R4-I §6 的高阶内插。下面先做能量，随后处理差的适用性。

## 3. 两种径向粗系数和移动边

以 $s\downarrow0$ 作估计。长边只用 R4-I (44) 的纯角界，加
\[
     \sup_y\int_0^W|\chi_0(w,y)|^2dw\le P.                      \tag{8}
\]
角环面延拓如 R4-I §8.2。长边 $\mu,a,\lambda$ 及其固定阶 $t$ jets 有纯角界，$\partial_t^j\lambda=O(sP)$，$a=O(P)$。说明这一点时，可先在双零规范按 R4-I §12 解，再作 $dt=Q dz$ 的 jets 变换。也可由 (4)、(7) 在 $t=0$ 对 $u$ 的 jets 逐级解线性常微分方程。后者的 $u$ 方程中新的同阶量只乘 $O(sP)(1+|\chi_0|)$：$T=T_t=B=0$，$\mu$ 的第 $i>0$ 阶只需 $i-1$ 阶 $u$，且 $i=0$ 已由长面迹方程给出。所有低阶源中 $\chi_0$ 只以一次出现，其系数纯角界及逐线 $w$ 导的 $L^2$ 界已知时，可用 (1) 及其有限损失版本。不对 $a_w$ 作点态估计，凡 $a$ 的 $t$ jets 先按 $a_t$ 表示。长面 $a(0)$ 的角界从 R4-I §12 的 $\partial_w(J_0 a)=-J_0 C_3$ 得到，这里 $C_3=\operatorname{div}\chi_0-\nabla\theta_0$。其中 $a(0)$ 指 $t=0$，不是角点。

令 $Y=\int_0^w\chi_0$，$E=\int_0^w|\chi_0|_{G_0}^2$。每个所需固定角阶 $Y$ 都有 $P$ 界，由 (1) 应用于 $G_0^{-1}G_{0,w}$。虽 $E$ 未必有逐点角导界，仍有
\[
  \|E\|_{\infty}+\|\nabla_y E\|_{L^2_w L^\infty_y}\le P.           \tag{9}
\]
事实上 $\theta_0=(\log J_0)_w$，$\theta_{0,w}=-\theta_0-|\chi_0|^2$，故逐线 $\sup|\theta_0|+\int|\theta_{0,w}|\le P$，且 $E=\theta_0(0)-\theta_0-\log(J_0/J_0(0))$。对整数 $j$，
$\int |\nabla_y^j\theta_0|^2=\int\theta_0\,\partial_w(-\Delta)^j\log J_0$
在两变量上积分，右边沿 $w$ 分部，故左侧 $\le P$。取 $j\le4$ 即可。这样 $(1-s^\delta E)$ 可作能量权，$w$ 导数给 $-s^\delta|\chi_0|^2$；不会需要对 $\chi_0$ 本身作任何角导估计。



06:23:19 UTC 收到中断恢复指令，上段已于 06:15:29 写入。本席不补组时。继续仿射系统的移动角边、最高阶和差分。

在光滑存在的部分先设 $u$ 及所需低阶 $t,y$ 导数至多 $s^{.72}$。低阶包括下文总阶数的一半以上固定余量。则由各 $t$ 方程，$G^{\pm},a$ 的相应低阶界为 $P$，$B$ 为 $qP$，$T$ 与 $T_t$ 至多 $P s^{.72}(1+|\chi_0|)$。还可得 $u_w$ 和一阶 $t$ 导为 $sP(1+|\chi_0|)$。后式用 (7) 和 $.72\times2>1$。这些估计不包括 $\partial_y T$ 和 $\partial_y\partial_w u$。

取 $1<c(0,y)=c_0<2$，$\eta=(10+W)^{-1}/10$，逐 $y$ 解
\[
             c_w=-T(w,c,y)-\eta .                                \tag{10}
\]
到 $W$ 只改动高度 $1/10+o(1)$ 以内，可选 $c_0=7/4$。$\partial_y c=O(Ps^{.72})$，核对如下。对 (10) 求角导，$T_t(w,c)$ 乘未知的逐线绝对积分小于 $Ps^{.72}$，其余只需处理 $N(w,c)\partial_y\chi_0$。对此用 $\partial_y Y$ 在 $w$ 分部。$N(w,c)$ 本身至多 $Ps^{.72}$，而 $w$ 全导仅需 $u_w,\partial_wG_0,\partial_we_0,\partial_w\mu(0), c_w$。$\partial_w\mu(0)=O(sP)(1+|\chi_0|)$ 由长面方程，故全导绝对积分也至多 $Ps^{.72}$。取积分形式后作 Grönwall 即得。$V_y$ 仅用 $a,G,\mu,u$ 有限低阶。注意不沿变角路径积分 $\chi_0$。

记 $\mathcal D_w=\{0<t<c(w,y)\}$，$F=(c-t)_+$。在此移动边上 $kF\le-\eta/2+Ps^{.72}F(1+|\chi_0|)$，因 $T(w,t)-T(w,c)$ 可用 $T_t$ 控制。$F_t=-1$。这使短边通量与空间积分中的 $q|a|^2$ 都有正系数，也给没有 $F$ 的 $\eta|u|^2$。后面只使用 $c$ 的一次导数。



## 4. 角导落在入射剪切时的原函数修正

本节把最粗的一族交换子单独处理，避免把 $\chi_0$ 的角导界偷偷放回。取大偶数 $m\ge80$，记 $D_\alpha=\partial_y^r\partial_t^l$，$|\alpha|_*=2|r|+l$，$f_{\le m}$ 表所有这些阶数 $\le m$ 的导数。相对于一阶 $t$ 导，角导算两阶。令 $A=a-a|_{t=0}$，在 $\mathcal D=\bigcup_w\{w\}\times\mathcal D_w$ 用
\[
 {\cal H}^2=\sup_w\|\sqrt F\,u_{\le m}(w)\|_2^2
       +\int_{\mathcal D}\!\Big[(1+s^{.1} F|\chi_0|^2)|u_{\le m}|^2
                              +q|A_{\le m}|^2\Big].               \tag{11}
\]
低阶连续性界取 $u_{\le m-12}\le s^{.72}$。以下 $P$ 吸收域的有限体积及固定常数，$J_0^{\pm1}$、$G^{\pm1}$ 都有 $P$ 界。由 $t$ 方程和乘积法则有
\[
 \|(G-G_0,\lambda,\mu)_{\le m}\|_2\le P(s+{\cal H}),\qquad
 \|(G-G_0,\lambda,\mu)_{\le m}\sqrt F|\chi_0|\|_2
                           \le P(s+s^{-.05}{\cal H}).            \tag{12}
\]
先沿 $t$ 解线性化的 $G,\mu$ 的 ODE，再依阶归纳。$F$ 朝 $t$ 递减，$|\chi_0|$ 与 $t$ 无关。常数含低阶系数所生的指数时只出现 $e^{Ps^{.72}}$。$G$ 的单独初值纯角导界用 $P$，不是 $sP$。

对 (7) 交换 $D_\alpha$，联同 $-T\partial_t$，有三类含 $\chi_0$ 的项。

* 流场保留 $-T\partial_t D_\alpha u$。其余没有角导落在 $\chi_0$ 上的，都是 $\chi_0$ 乘某个 $L^2$ 受 (12) 控制的项。去掉 §2.2 的已知源，线性化系数 $\le s^{.72}P$，包括 $\partial^\beta N\,\partial^{\alpha-\beta}\partial_t u$ 中 $|\beta|_*\ge1$ 的情形。乘 $\sqrt F$ 的 $L^2$ 界因此 $\le P(s+s^{.67}{\cal H})$。已知源只花 $sP$。
* 至少一个角导在 $\chi_0$ 上的，逐项写成
\[
        (\partial_y^i\chi_0)\,D_\beta f,\qquad
        i\ge1,\quad |\beta|_*\le m-2i.                            \tag{13}
\]
$f$ 是整个系数，含 $N\partial_t u$ 时也按整个乘积看。它本身有
$\|f_{\le m-1}\|_2\le P(s+s^{.72}{\cal H})$，而不求角导的
$|f|+|\partial_w f|\le sP(1+|\chi_0|)$。后者不需要 $a_w$，由 (7)、(6) 和一次 $\partial_t$ 即得。注意此处损失一个 $t$ 阶仍有 $m-1-|\beta|_*\ge1$ 的余量。连 $i=1$ 的漂移交换子也保留这点余量。

精确结论是 (13) 为 $k R_\alpha+S_\alpha$，对任意固定 $b$ 可以做到
\[
 \|(R_\alpha,\partial_t R_\alpha,\partial_yR_\alpha)\|_\infty
       \le s^b,\qquad
 \|S_\alpha\|_{L^1_w L^2_{t,y}}
             \le P s^{-.01}(s+s^{.72}{\cal H}).                 \tag{14}
\]
这里及以后 $|\partial_y^i|$ 表多重指标长 $i$。证明如下。对 $\chi_0$ 取角二进块 $\chi_{0,j}$，记 $Y_j$ 为 $Y$ 对应的块。由 (8) 和二维 Bernstein，
\[
 \|\partial_y^i\chi_{0,j}\|_{L^2_wL^\infty_y}
       \le P2^{(i+1)j},\qquad
 \|\partial_y^iY_j\|_\infty\le P_L2^{-Lj}
\]
后一式任给固定 $L$，初资料只需足够高但固定角阶。令 $2^{j_*}\asymp s^{-1/(200(m+2))}$，$j\le j_*$ 的部分逐项 Cauchy 即入 (14)。

对 $j>j_*$，在 $D_\beta f$ 上作尺度 $h_j=2^{-(m+4)j}$ 的单侧平滑 $S_h$。卷积用 $t$ 位移 $\pm[h,2h]$，$y$ 位移 $\le h^2$，正负分别取在靠近底边和其余区域，固定的光滑分割只随 $t$ 变。由于 $c>1$、$|c_y|\le1$，所用点都在同一 $w$ 的域内。此算子没有 $w$ 依赖，并且
\[
 \|(1-S_h)D_\beta f\|_2\le C h\|f_{\le m-1}\|_2 .                \tag{15}
\]
先在 $t$ 平滑，由一次 $t$ 导即得误差。再平滑角标，若多一角阶已足，直接用 $h^2$；唯一欠一阶的情况 $|\beta|_*=m-2$、$l=0$ 时，$f_{\le m-1}$ 的确不含该多一角阶。此时须用 $f$ 的结构，见下。



(15) 在该临界项右端准确写成 $ChP(s+s^{.72}{\cal H})$，不单由一般 $f_{\le m-1}$ 推出。若 $l\ge1$，补角阶后把一个 $t$ 导放在平滑核，代价 $h^{-1}$。若 $l=0$，除 $N\partial_tu$ 外，$f$ 实有 $\|f_{\le m}\|_2\le P(s+s^{.72}{\cal H})$。在 $N\partial_tu$ 的新角导中唯一缺项为 $N\partial_t\partial_y^{m/2}u$，把 $t$ 导移给核和 $N$，代价仍至多 $h^{-1}P(s+s^{.72}{\cal H})$。整个操作在平滑所需的内侧平移域上完成，平移作 $L^2$ 估计常数为一。这样 (15) 的误差乘 $2^{(i+1)j}$ 可和。

剩下的修正取
\[
       R_\alpha=\sum_{j>j_*}\partial_y^iY_j\, S_{h_j}D_\beta f
\]
（各项按原系数相加）。除击中 $Y_j$ 的 $w$ 导外，平滑内的所有 $t,y$ 导均可给核；至多再有 $f_w$，其 $L^2$ 界已知。平滑的任何所需代价都是 $2^{C_m j}$，$L$ 取充分大后得到 (14)，$B\partial_yR_\alpha$ 和 $T\partial_tR_\alpha$ 也显然可放进 $S_\alpha$。因此高阶能量中用
$U_\alpha=D_\alpha u-R_\alpha$，在 $\partial_t D_\alpha A$ 的散度主项中替换它仅付 $O(s^bP)$。这个修正不用在 $w$ 方向截断任何频率。



## 5. 不损失角阶的三个配套估计

下面所有 $L^2$ 都在 $\mathcal D$ 中。记 $A_\alpha=D_\alpha A$，$\nabla$ 在范数中表示坐标角导，方程中的几何量仍用 $G$。取
\[
\begin{split}
 X&=\|\sqrt q F\nabla(G-G_0)_{\le m}\|_2,\qquad
 M_*=\|\sqrt q F\nabla\mu_{\le m}\|_2,\\
 Z&=\|\sqrt q F\nabla u_{\le m-1}\|_2,\qquad
 B_* =s^{3/2}+{\cal H}.
\end{split}
\]
（此处 $X,Z$ 只是范数，不是 (6) 的余项和 R4-I 的组合。）则
\[
       X+Z\le P B_*,\qquad M_*\le P(s^{3/2}+s^{.72}{\cal H}).     \tag{16}
\]
同样有
\[
 \partial_t A_\alpha=\mathcal D_G U_\alpha+L_\alpha,\quad
 \|\sqrt q F L_\alpha\|_2
     \le P\big(s^{3/2}+(\sqrt s+s^{.72}){\cal H}\big),             \tag{17}
\]
写 $\mathcal D_G U$ 为 $\operatorname{div}_G(e U e^{-1}/\sqrt{J_0})$ 的**只微分 $U$** 部分。其主系数和 (7) 的 $\mathcal P$ 互为转置，配对为平矩阵内积和 $J_0 G^{-1}$ 一形式内积。

为核实 (16)，只需二维去迹对称散度的一阶椭圆估计。对任意这样的场 $H$，$\nabla H$ 的 $L^2_y$ 由 $\operatorname{div} H,H$ 控制，变系数代价 $\le P$。可对 $F H$ 在每个 $w,t$ 先延零再应用：$G$ 等系数在 $c<t$ 处保持为 $t=c$ 值，故低阶 Lipschitz 常数为 $P$。$\partial_y F$ 乘场的误差没有 $F$，由 (11)–(12) 控制。无需在截下的角域加边界条件。椭圆估计可在 $P^{-1}$ 尺度小角块冻结系数、吸收差项；常系数符号在 $\xi\ne0$ 上由 $H\xi$ 唯一确定 $H$，范数代价是 $G^{\pm}$ 的多项式。

具体地，对 (17) 暂把右界改为
\[
 P\big(s^{3/2}+\sqrt s{\cal H}+M_*+
                      s^{.72}({\cal H}+X+Z)\big).                \tag{18}
\]
这直接由 $a_t$ 方程得出。$-\mu a$ 的高阶 $A$ 有小系数；出现 $\nabla G$ 必乘 $\tau$，只有当 $\nabla G$ 是高阶时才需保留小系数；$\nabla u_{\le m-1}$ 超出 $u_{\le m}$ 的项只在一阶 $t$ 导落在散度系数时出现，系数含 $\lambda$。$R_\alpha$ 的误差可忽略。取 $|\alpha|_*\le m-1$，用 $\partial_t A_\alpha=A_{\alpha+(0,1)}$，上述椭圆估计给
\[
        Z\le P\big(B_*+M_*+s^{.72}(X+Z)\big).                    \tag{19}
\]

再设 $h_\alpha=D_\alpha(G-G_0)$，$H_\alpha=G^{-1}h_\alpha$。其方程为
\[
 (H_\alpha)_t=2e(D_\alpha u)e^{-1}/\sqrt{J_0}
                         +D_\alpha\mu\, I+E_\alpha .
\]
有
\[
 \|\sqrt q F\nabla E_\alpha\|_2
     \le P\big(s^{3/2}+\sqrt s{\cal H}
                    +s^{.72}(X+Z+M_*)\big).                     \tag{20}
\]
这是 $G_t$ 乘积式。角导落在低阶系数上后，剩下的 $\nabla u$ 仍在 $\le m$ 以内；只落一个 $t$ 导时用系数小量；$G_0$ 高阶纯角导是已知量，必乘 $\lambda$ 或 $u$。$\nabla H_\alpha$ 与 $\nabla h_\alpha$ 可互换，低阶误差由 (12) 控制。以上枚举也覆盖 $|\alpha|_*=0$，在这个情形直接按 $h_0=G-G_0$ 展开。先取迹对 $t$ 积分，用 $F$ 向前递减，得到 $\sqrt q F \nabla\operatorname{tr} H_\alpha$ 的界为 (20) 加 $P M_*$。再对无迹部分取散度，主项由 (17) 为 $2\partial_t A_\alpha$ 及 (18) 内的项。可用坐标下的主散度 $H^j{}_i\mapsto\partial_j H^j{}_i$，不对角联络求 $t$ 导。初值用长边 jets，$A_{\alpha}(0)$ 对 $l=0$ 为零，对 $l>0$ 为 $sP$。积分后再用相同椭圆估计，得
\[
        X\le P\big(B_*+M_*+s^{.72}(X+Z)\big).                    \tag{21}
\]

最后 $\mu_t=-|u|^2/J_0-\mu^2/2$。交换到 $\nabla D_\alpha$ 后唯一还不能直接控制的是 $u:\nabla D_\alpha u$。用 (20) 前的等式将 $\nabla D_\alpha u$ 换成 $\nabla(H_\alpha)_t$ 的无迹部分，在 $t$ 积分中分部。端点系数 $u$ 以及击中它或标架的 $t$ 导均给 $Ps^{.72}$，余下只见 $X,Z,M_*$ 和已控项。于是 $M_*\le P[s^{3/2}+s^{.72}(B_*+X+Z+M_*)]$。联立 (19)、(21) 便得 (16)，代回 (18) 即 (17)。



## 6. 角主项旁的 Volterra 项

还须避开 $T$ 和 $\chi$ 的角导损失。以下 $\mathcal D_G=D^i\partial_i$ 仍是 (17) 的主散度，矩阵作用在二维去迹分量上，$D^i\xi_i$ 在 $\xi\ne0$ 可逆。对交换后的 (7) 除去 §4 已处理项，得到
\[
 k U_\alpha=q\mathcal P(\partial A_\alpha)
           +q\sum_{i}\partial_i V_\alpha^i+q L'_\alpha+S'_\alpha, \tag{22}
\]
其中 $S'_\alpha$ 为 (14) 及 §4 未求角导的粗项。后一族只按 $\sqrt F S'$ 的 $L^2$ 用，不要求无权 $L^2$。可以安排
\[
 \begin{split}
 \|\sqrt q F L'_\alpha\|_2&\le P(\sqrt s+{\cal H}),\\
 \|\sqrt q(V_\alpha,\partial_t V_\alpha)\|_2+
        \|\sqrt q V_\alpha|_{t=0}\|_2
       &\le P s^{.72} B_* .                                      \tag{23}
 \end{split}
\]
解释这一分类，尤其是第二行的小系数。

1. $B/q$ 是 $a^\sharp$ 的 $t$ 积分乘 $-2$。交换 $B\partial_y$ 的唯一额外导数是 $\partial_y u_{\le m-1}$，由 $Z$ 处理。$q\mathcal P\partial a$ 除主项外，只当唯一一个 $t$ 导落在 $\mathcal P$ 时产生未控的 $\partial_y A_{\le m-1}$。写成 $\partial_y[(\partial_t\mathcal P) A_{\le m-1}]$ 加低阶。$\partial_t\mathcal P$ 连同一次 $t$ 或 $y$ 导都带 $s^{.72}$，括号内求一次 $t$ 导仍只需 $A_{\le m}$，这就入 $V_\alpha$。只有 $\partial_y a(0)$ 的项一律作 $L'_\alpha$，不丢角阶。
2. $K=\operatorname{div}a-D$。在 (5) 内用 $2\operatorname{div}\lambda-\nabla\mu=2a_t+2\mu a+\nabla\mu$，再合并 $-\mu\operatorname{div}a+\mu K$，得到
\[
 D_t=-\mu D-2\lambda:\nabla a
                      -2a\cdot\nabla\mu-2 a\cdot a_t-2\mu|a|^2 .
\]
$a\cdot a_t$ 写成 $\tfrac12\partial_t|a|^2+\lambda(a^\sharp,a^\sharp)$。因此 (6) 的 $X,V,V_t$ 中，除初值已知项外，唯一仍需角移导的项是 $t$ 积分内的 $\partial_y A$；$\nabla\mu,\nabla G$ 由 (16) 即可。不含角导的 $D$ 项先解标量线性 ODE。$t$ 积分中所有系数均为 $u,\mu,G,a$ 和它们的常微分积分的光滑函数。$t$ 微分可在连续积分方程上作，或将一次导先改用被积项。击中 $\partial_y A$ 的最高项形如
\[
 \int_0^t C(w,y,t,r)\,\partial_y D_\beta A(w,y,r)\,dr,\quad
        |\beta|_*\le m,\qquad\text{或}\quad
   C(w,y,t)\partial_y D_\beta A(w,y,t),\quad |\beta|_*\le m-1 .
\]
后一种因至少去掉一个 $t$ 积分。其余高阶击中系数，或乘低阶角导，可用 (11)、(12)、(16) 放入 $L'$。只需保留 $|\beta|_*\ge m-1$ 的前两类，因而 $C$ 至多另被一个 $t$ 导击中。它们在 (7) 的 $T,\Omega,\theta,\sigma$ 项中**总还乘 $u,\partial_tu$ 或 $\mu$** 及其至多一次 $t$ 导。于是将 $\partial_y$ 提到外面，余下的 $V$ 连同一次 $t$ 导有 (23) 的第二个界。$V$ 在 $t=0$ 只用 $A$ 的底边 jets。$\Omega$ 中 $\partial B$ 同理。对于高低阶乘积，至多一个因子超过 $m-12$ 的控制（给 $a,G$ 的低阶预留额外四阶），这是只需有限次链式法则的原因。
3. $L'$ 中有已知的 $O(P)$ 角源，故 $\sqrt q$ 权下有 $\sqrt s P$，不要求达到 $s$。它在 (22) 还带外面的 $q$，故配对无权 $U_\alpha$ 时仍只有 $sP{\cal H}$ 的线性误差。

### 6.1 角分部后把导数换回短向

记 $\Lambda=1-s^{.1}E$。要估计 $\int q F\Lambda\, U_\alpha:\partial_y V$。普通角分部后要用 $\nabla(FU_\alpha)$，其中 $F$ 已置在内。这里有一个便利的右量子化写法。在整个角环面上存在零阶算子 $\mathcal R(t)$，满足
\[
 \nabla H=\mathcal R(t)\mathcal D_G H+\mathcal R_0(t)H,\quad
 \|\mathcal R,\partial_t\mathcal R,\mathcal R_0\|_{2\to2}\le P.     \tag{24}
\]
$w$ 是参数。对每个所求第 $j$ 个导数，将 $\xi_j(D^i(y)\xi_i)^{-1}$ 在单位频率圆上展开，系数 $R_k(y)$ 连 Lipschitz 范数和一次 $t$ 导一致为 $P(1+|k|)^{-3}$，因为符号可逆度及系数低阶界均为 $P$。扩展系数仍用前节的 $t\wedge c$。令 $\mathcal R=\sum_k M_k R_k(y)$，$M_k$ 是乘子 $e^{ik\arg\xi}$，零频取零。则 $\mathcal R D^i\partial_i H$ 将 $\partial_i$ 移到 $R_k D^i H$ 之上，主项在输出 Fourier 频率处恰为 $\partial_j H$，误差至多 $P\|H\|_2$。这证明 (24)，并且不对 $\partial_y c$ 求二次导。

取 $H=F U_\alpha$，代入 (17)，
\[
 \mathcal D_G H=\partial_t(F A_\alpha)-F_t A_\alpha
                    -F L_\alpha+D^i(\partial_i F)U_\alpha .
\]
$F$ 在上边为零，乘它的量延零后无界面测度。将 $V$ 延到整个固定条 $0\le t\le2$，在 $t>c$ 沿 $t$ 保持常值。仅需它和 $t$ 导，故 (23) 仍成立。**先**在原域内角分部得到与 $\nabla H$ 的配对，再作此延拓，不对延拓后的 $V$ 求角导。在 (24) 的 $\partial_t(F A_\alpha)$ 项作 $t$ 分部，$\mathcal R_t$ 有界，$\Lambda_t=0$，另有底边 $A_\alpha(0)$ 的 $sP$ 界。由 (17)、(23)，所得总绝对值至多
\[
                     P s^{.72} B_*^2 .
\]
角分部若打在 $\Lambda$ 上，用 (9)、$\sup_w\|\sqrt F U\|_2$ 和 (23) 先对 $t,y$ 再对 $w$ 作 Cauchy，仍在该界内。以上没有取出 $V$ 的角导数范数，也不需在上边评价 $U$ 或 $A$ 的最高阶。



## 7. 能量结论

以 $F\Lambda U_\alpha$ 配对 (22)，以 $q J_0 F\Lambda G^{-1} A_\alpha$ 配对 (17)，按 $\alpha$ 加总。在任意 $w$ 前缀积分。$F$ 和 $\Lambda$ 在计算点作 Lipschitz 权即可；每份解单独光滑。主项相消，因
\[
 U:\mathcal P(\xi a)=
       J_0\big\langle a, (D^i\xi_i)U\big\rangle_{G^{-1}} .
\]
对 $k$ 分部所得正项含末边 $\|\sqrt F U\|_2^2$、体项 $\eta\|U\|_2^2$ 和 $s^{.1}\|\sqrt F |\chi_0| U\|_2^2$。底边 $k$ 切向，顶边 $F=0$。对 $\partial_t$ 分部给 $q J_0 G^{-1}(A,A)$ 的体项，底边已知通量 $\le s^3P$。末边与各体项控制 $P^{-1}{\cal H}^2$，只差 (14) 的任意高阶小量；体项和上确界可各用一次前缀不等式。

核对其余项。$\operatorname{div}B-T_t$ 和 $kF$ 的误差至多 $Ps^{.72}(1+|\chi_0|)F$ 乘 $|U|^2$，由两种体项吸收。$\partial_t G^{\pm}$ 误差同理。$B\partial_y\Lambda$ 用 (9) 和 $\sup_w\|\sqrt F U\|_2^2$，为 $Ps^{1.1}{\cal H}^2$。角主项分部打在 $F,G,J_0,e$ 上至多 $P\sqrt s{\cal H}^2$，打在 $\Lambda$ 上仍由 (9) 和末边范数处理。$qL'$ 用 (23) 配对无权 $U$，$L$ 用 (17) 配对 $\sqrt q A$；Volterra 项已在 §6.1 处理。$S'$ 用 (14) 配对 $\sup_w\|\sqrt F U\|_2$，或用其余的 $\sqrt F S'$ 的 $L^2$ 界。于是
\[
 {\cal H}^2\le P\big(s^2+s^{.99}{\cal H}+s^{.4}{\cal H}^2\big),
       \qquad {\cal H}\le P s^{.99}.                             \tag{25}
\]
若需要，$\eta^{-1}$ 也并入 $P$，因 $P$ 的每个固定次幂仍是 $s^{-o(1)}$。

由 $\|\sqrt F f\|_2+\|\sqrt F f_t\|_2$ 可控制每个 $\mathcal D_w$ 上无权 $\|f\|_2$，在 $t$ 分部 $F_t=-1$ 即得，底边迹在 $0\le t\le1/2$ 作通常一维估计。再用三维 $H^2\to L^\infty$，这些图形域有统一内锥，可在各内锥直接作 Sobolev 估计。故 $u_{\le m-6}\le P s^{.99}$，足以改进 §3 的低阶假设。它是 $t,y$ 导的结论，绝无 $\partial_y\partial_w u$ 的推论。



## 8. 固定参数的存在与两份解的差

### 8.1 存在

以上先验给的是实际角边，而非长边 jets。对固定参数用真空局部相交特征存在和唯一性（同 R4-I 的 Rendall、Luk 输入）从 $w=0,t=0$ 起步，在现有发展内按短仿射线建 (3)。$w$ 单调不减，$F=0$ 在此侧为严格未来出流，因为 $kF\le-\eta/2$、$LF=-1$，角梯度 $O(Ps^{.72})$，故 $g^{-1}(dF,dF)<0$。可先在任何已有 $w$ 前缀上应用 (25)。

若 $w=w_*$ 首次停止，(25) 和 (4)、(6)、(7) 在此前每张短片直至上边给出统一的高有限阶 $t,y$ 界和正的角特征值下界，此段的统一只对固定资料。所需 $w$ 导也有限：先用 (7) 求 $u_w$，再从 $G_t,\mu_t,a_t$ 及 (6) 求其余一阶 $w$ 导；逐阶重复，每阶至多预留固定个 $t,y$ 导，$\chi_0$ 的这些导在固定参数下有限。由 (10) 同时恢复 $c$ 所需的高阶界。用略早的 $w=w_1$ 作短初面，沿短向以 $t/c(w_1,y)$ 重新标定到固定区间，上述光滑有限阶界给出相交特征局部存在所需的统一控制。长侧 $t=0$ 的资料本来就光滑给定。可以在 $w_1$ 的短面把自由资料作有界延拓到稍大区间，沿各线重解仿射约束，再用长零面附近的一致宽度存在；只需有限个高阶界，$m$ 可在一开始增大。原上边是严格出流，故回到 (3) 并继续 (10) 时，在要求的区域内解与此前者相合且不依赖于额外延拓。这样可越过 $w_*$。底边处无换接初值的问题，因为给定的是同一条完整的 $t=0$ 光滑资料，$q(w)$ 及角标可以在每次相交处重新按它们的几何定义选取。最高阶估计本身并未使用固定参数的这些非一致界。回到真实角片的侧边识别在 §9 作。

### 8.2 直接差估计

固定 $m_1\ge80$，以上先做至 $m\ge2m_1+40$，以下只到 $m_1$。旧解与新解均有 (25)，因而所需所有 $t,y$ 阶的系数现在都可按 $P$ 或 $s^{.99}P$ 的点态界使用。假定两份短面在 $w=0$ 的 $u$ 差至 $m_1$ 阶不大于 $P\varepsilon$，长面的 jets 完全相同。$\varepsilon$ 可为任意小正数。在新解内重取 (10) 的上边 $c_0=1.40$，使整域在两份解内。以下也适用于 $c_0=.45$、$\eta=.01/(10+W)$、底边平滑位移分割随之缩小。仍在同一 $(w,t,y)$ 作比较。记 $\dot f=(f'-f)/\varepsilon$，主系数取新解。则
\[
       \dot{\mathcal H}\le P,\qquad
       |(\dot u,\dot G,\dot a)_{\le m_1-10}|\le P,\qquad
       |\dot\mu_{\le m_1-10}|\le s^{.99}P,                       \tag{26}
\]
$\dot{\mathcal H}$ 指 (11) 使用 $\dot u,\dot a$。这是两份真解之差，并非只对线性化的陈述。

逐项核对。差式使用 $ (fg)^{\cdot}=f'\dot g+\dot f g$，光滑矩阵函数用积分微分即可（$G,G'$ 都离同一 $G_0$ 极近）。有如下变化。

* (12) 去掉常数 $s$；$\mu_t$ 中每份 $\dot u$ 都另乘 $O(Ps^{.99})$。所有长边 jets 差为零。(16) 至 (21) 中的 $s^{3/2}$ 可删，$B_*$ 换成 $\dot{\mathcal H}$。比如 $\dot{\mathcal D}_G u$ 至多是 $\dot G$ 乘旧 $u$ 的受控导数，$\dot{\mathcal P}\partial a$ 也只需 $\dot G$，$\delta\Gamma$ 项在 $a_t$ 带小 $\tau$，在 $u_w$ 带 $q$；$\nabla \dot G$ 的估计仍由 $\dot G_t$ 的散度和 $\dot\mu_t$ 的分部给出。$t$ 导落在主系数上照旧带小量。
* 由 (11) 加权 Hardy 和 Sobolev 先有低阶 $\dot u,\dot a,\dot G$ 点态至多 $P\dot{\mathcal H}$，其中 $\dot a$ 用其 $t$ 方程，$\dot\mu$ 还多 $s^{.99}$。未求角导的 (7) 差式给 $|\partial_w(\dot u,\partial_t\dot u)|\le Ps^{.99}(1+|\chi_0|)\dot{\mathcal H}$。这是用能量未知量作上界，不需任何对 $\varepsilon^{-1}$ 的估计。于是 §4 对 $\dot f$ 仍可用，所有 $P s$ 独立源均消失，修正误差 $\le s^b\dot{\mathcal H}$，(14) 的 $S$ 至多 $Ps^{.71}\dot{\mathcal H}$。特别新项 $\dot N \partial_tu$ 仍有 $\partial_tu$ 的小量；$\dot N$ 仅由 $\dot G,\dot u,\dot\mu$ 和它们的 $t$ 积分给出。
* $\dot B\partial_yu$ 仅需 $\dot B/q$ 的无损失界，$q\dot V\partial_tu$ 的导数损失部分仍带 $\partial_tu$，因此 (23) 去掉已知源后原封使用。主系数同取新解后，通量相消不变。底边通量差为零，$w=0$ 通量 $\le P$。

总计得 $\dot{\mathcal H}^2\le P(1+s^{.4}\dot{\mathcal H}^2)$，证明 (26)。还得到一个比仅有上界更直接的主信号公式
\[
            \dot u(w,t,y)=\dot u(0,t,y)+O(Ps^{.99}),              \tag{27}
\]
在固定 $t,y$ 的整条竖线都在区域内处，由上面的 $\dot u_w$ 和 (8) 积分。式 (27) 在短仿射截面、长初值平移标架中成立，因此没有把背景的短向变化当作新解增量。



## 9. 换回光学坐标与真实发展

### 9.1 除掉含 $\chi_0$ 的漂移

先在每个较小固定条 $0\le t\le1.22$ 上，把 (25) 的点态低阶界 $s^{.99}P$ 提到 $sP$。这里后续只需 $t,y$ 各十阶左右，初始 $m,m_1$ 均可加大。把 (7) 改写成 $\partial_w u$，把 $T\partial_t u$ 放到右边。无 $\chi_0$ 的项全有 $sP$ 的低阶界；有 $\chi_0$ 的系数及各固定低阶 $t$ 导的 $H_y^j$ 范数都是 $sP$，因为除已知源外全为两小量相乘。该系数的 $w$ 导（只再求 $t$ 导）逐线为 $O(sP)(1+|\chi_0|)$。对 $Y_w=\chi_0$ 用 (1)，沿固定 $t,y$ 积分，得所说改进。较小脉冲前缀可取 $0\le t\le .40$。

在同类固定条上解
\[
 \Phi_w(w,r,y)=-T(w,\Phi,y),\qquad \Phi(0,r,y)=r .               \tag{28}
\]
对内条，$\Phi-r$ 的有限阶 $r,y$ 导有 $sP$ 界，差除以 $\varepsilon$ 后为 $P$。证明先用 (6) 得 $\sup|\Phi-r|\le sP$。$r$ 端可光滑截短到环面，具体可对 $r$ 取内条的有界延拓，(1) 证明对三维参数完全一样。为说明界的闭合，设 $\|\Phi-r\|_{H^j_{r,y}}\le1$，$j$ 取足够大。$N(w,\Phi,y)$ 由 $t$ 常微分和链式法则有 $sP$ 的 $H^j$ 界，它的 $w$ 全导逐 $r,y$ 至多 $sP(1+|\chi_0|)$。$qV(w,\Phi,y)$ 本身已是 $sP$，不需 $w$ 导。故 (1) 与 (28) 将连续性界改进为 $sP$。差式则在 $N$ 的变化中多用一次 $t$ 导：
\[
 \frac{N'(w,\Phi',y)-N(w,\Phi,y)}{\varepsilon}
          =\dot N(w,\Phi',y)
               +\int_0^1 N_t(w,\Phi+\rho(\Phi'-\Phi),y)\,d\rho
                              \cdot\dot\Phi .
\]
第一项 $H^j$ 范数 $\le P$，$w$ 全导逐线 $\le P(1+|\chi_0|)$，由 (26) 和低阶差式。第二项的 $H^j$ 范数至多 $sP\|\dot\Phi\|_{H^j}$，其 $w$ 全导逐线至多 $sP(1+|\chi_0|)(1+\sup|\dot\Phi|)$，因为 (28) 本身已界 $\dot\Phi_w$。代入 (1) 可吸收，$qV$ 的差直接按纯角、短向阶处理。这里 (28) 的自变量沿**固定角标**，不沿实际观测路径。

构造零面 $t=D(w,z,y)=\Phi(w,\rho(w,z,y),y)$，$D(0,z,y)=z$。零条件为
\[
 D_w+T(w,D,y)+B(w,D,y)\partial_yD
                 +\tfrac q2|\nabla_yD|_G^2=0 .
\]
代入 (28)，只剩
$\rho_w=-(B\partial_yD+q|\nabla D|^2/2)/\Phi_r$。这是 $\rho,\partial_y\rho$ 的一阶 Hamilton–Jacobi 方程，系数及固定阶导为 $qP$，因 $\Phi_r$ 在 1 附近。逐 $z$ 从 $\rho=z$ 解，特征和动量 ODE 的长度 $W\le P$，线性化系数 $qP$，故特征映射保持近恒等，$\rho-z$ 为 $sP$，差除以 $\varepsilon$ 后至多 $sP$。余下只需固定较低阶导数；可对 ODE 逐阶微分。于是
\[
 \|D-z\|_{C^j_{z,y}}\le sP,\qquad
 \|\dot D\|_{C^j_{z,y}}\le P .                                   \tag{29}
\]
$D(w,0,y)=0$，$D_z(w,0,y)=1$，由 $B=T=T_t=0$ 在底边。$D_z>0$。

在 $(w,z,y)$ 中直接配方，
\[
 g=-2qD_z\,dw\,dz+\widetilde G(dy-\widetilde Bdw)^2,\qquad
  \widetilde G=G(w,D,y),\qquad
  \widetilde B=B(w,D,y)+q(\nabla_yD)^{\sharp_{\widetilde G}} .      \tag{30}
\]
因此旧、新可各自作到 $0\le z\le1$，前缀作到 $z\le1/3$。这里无需把两个 $z$ 图预先当作相同物理点。初始角标沿短向携带，恰是 R4-I §7.1 的标定。$\widetilde B/q$ 及差除以 $\varepsilon$ 的有限低阶界都是 $P$。$a,d$ 在新截面的分量由
$a+d=\nabla\log D_z$ 和 $qD_z(a-d)^\sharp=-\partial_z\widetilde B$
得到，亦有同类界。换回 R4-I 的物理 $u_{\rm aff},v$，$du_{\rm aff}=h(w)dw,\ v=sz$，则
\[
 q_{\rm phys}=D_z,\quad
 \beta=\widetilde B/h,\qquad
 \widetilde\chi_4=D_z\,\lambda(w,D,y)/s,\quad
 p_4=s^{-1}\partial_z\log D_z.                                   \tag{31}
\]
故 $\beta$ 及低阶角导 $O(sP)$，$\widetilde\chi_4,p_4$ 及其低阶角导 $O(P)$，差分别为 $O(sP\varepsilon)$ 与 $O(P\varepsilon/s)$。$\widetilde G,D_z$ 及其逆的差为 $O(P\varepsilon)$。长向对 $\widetilde G,\widetilde\chi_4,p_4$ 的变化界还可直接由 (28)、(7)、(30) 求得，或用双零方程 R4-I (12)。$\chi_3$ 的重标分量至多 $P(1+|\chi_0(w,y)|)$，由对 (30) 的 $\widetilde G$ 作 $\partial_w+\mathcal L_{\widetilde B}$，使用 $D_w$ 方程和 $G_w$ 方程即可。故在 $(u_{\rm aff},v,y)$ 的短向无漂移标定，逐 $v,y$ 有
\[
                     \int|\widetilde\chi_3|^2du_{\rm aff}
                       \le P/h(W)\le P\omega .                   \tag{32}
\]
本式不需要初值角导混合范数，且初始长边 (8) 充分。



### 9.2 观测与输入的范围

令 $m_1,m$ 如上固定，随后任选足够大的固定 $d>5(m+10)$，增加以满足指定的有限阶初值邻域。仍用 R4-I (14)–(16) 的真实有限串。主项记 $\mathfrak A=A_j$，以区别 $A=a-a|_0$。在 $w=0$，$y$ 是初始角标，$t=v/s$；每个较早的 $i>j$ 脉冲对第 $l\le m+2$ 阶短导数，按 $\mathfrak A$ 归一后的额外因子至多
\[
 \exp[-(d-l)(a_i-a_j)]\le
          \omega^{-31(1-l/d)/16+o(1)}\le\omega^{-1}
\]
且留固定余量。支集不交，轴向标架和 Raychaudhuri 重建只需固定阶。于是 (26) 全段取 $\varepsilon=\mathfrak A$，早段取 $\varepsilon=\mathfrak A\omega^{-1}$。短初面 $u$ 的归一化差等于 $f'_1(t)$ 乘归一极化的非退化线性变换，外加 $o(P^{-1})$ 的误差。直接看 $\tau=S^{-1}S_t/2$（$S$ 为行列式一的角度量），指数微分给 $f'_1P_T/2$，背景 $S_t$ 和极化短变化均有 $sP$，$e$ 变化只乘背景 $O(sP)$。在紧含于 $1/2<t<1$ 且 $|f'_1|>c$ 的子区间，(27) 给 $|\Delta u|\ge \mathfrak A/P$。用 (29)–(31)，改在同一光学 $z$ 取值至多多出 $sP\mathfrak A$ 的重标误差，来自旧 $\partial_t u$、$D_z$、标架变化和旧 $\lambda$。$\Delta\mu=O(sP\mathfrak A)$ 也不能抵消无迹信号。得到
\[
    |\Delta\widetilde\chi_4|\ge \mathfrak A/(sP)
      \quad\text{在一段固定正长的 $z$ 区间}.                    \tag{33}
\]

由 (30)，因果曲线的角漂移相对 $w+z$ 为 $O(P\sqrt s)$，两坐标均单调。按 R4-I §10.2 的角侧缩小和接合，核心角片属于真实 MGHD，要求原输入确为无割的单侧首达片，并采用 R4-I §3 的 AF 资料。原角片的人为环面延拓不影响核心。这里仍沿用此前的几何局部唯一性和长边全阶匹配论证，不把任意无焦浸入面当首达片。

为明确和观测判据的接口，不必再改动角标。用 (31) 的短向无漂移坐标直接应用 R4-I §§7、15.3，其中 $j,j^{-1}\le P$，$F_z=I$（这里的 $F_z$ 指旧稿 §7 的角坐标变换矩阵）。同点 $\widetilde G,\beta,p_4$ 和 $\widetilde\chi_4$ 的差已由 (31) 给出，强于那里的 $\omega^{4\epsilon}$ 损失。旧 $\widetilde\chi_4,p_4,\widetilde G$ 在同一固定 $v,y$ 的末段 $u_{\rm aff}$ 变动至多 $P\sqrt{s/\omega}$，由 R4-I (12) 或其随角标平移的形式、(32) 及角导界。相流换元时 $u_{\rm aff}$ 的共轭动量为 $-\omega_\tau-\beta^A p_A$，与使用 $-\omega_\tau$ 的体元相同。故 (32) 正好给 R4-I (54) 的平方积分。除本来趋零的标签份额外，两条实际观察线同时完成测量。用 (33) 作主项，(31) 的同点上界和早段小量控制 R4-I (31)–(34) 的余项。主项的 $L^2_v$ 大小至少 $\mathfrak A/(P\sqrt s)$，而潮汐预算允许的余项 $\le P/\sqrt\omega$，因 (16) 有固定幂余量；两条测地线不可能都保持该预算。

### 9.3 本轮结论及状态

**条件排除候选。** 按 R4-I §§3、5、7.5、15.1，假设有固定份额的好标签、公共初始前沿、超多项式频率、同类角片覆盖和统一的末端余量。现在只要求**原解长边**在这些首达片上有所需固定有限阶的纯角 $G_0,G_0^{-1}$ 次幂界及 (8)，不要求新解或原解先有双零矩形控制，也不要求 $\int\sup_y|\partial_y^i\chi_0|^2$。其余角点和短边用真实 AF 构造。则在好标签测度的剩余连续点上该情形矛盾。所需纯角阶数虽很大，可以在选 $d$ 前固定。(8) 在 $-\theta_0(0)>0,\ -\theta_0(W)\le P$ 时已由 Raychaudhuri 和 $\log J_0$ 给出，角片统一仿射余量也能保证。不能用 (8) 反推出所缺的纯角控制。

这是对 R4-I §17.2 的实质推进，仍按候选交接。能量新环节建议优先独立核对 §4 临界漂移的平滑、§5 以散度恢复 $G^{(m+1)}$、§6.1 的角移导及 §8.1 一致延拓。成立也尚未触及两个全局必需输入。一是实际延拓若只导致 $\omega/T\to\infty$ 而达不到信号所需幂率，当前有限串仍不能直接辨别。二是初始首达的单生成元估计（含面积下界）不保证无割开帽内的纯角高阶界和角宽。此前的逐线聚焦或支持间隙不直接给这样的几何正则性。

06:39:49 UTC 读数后完成上述接口与停点。若还在 R5 时段，继续自检最脆弱的角配对和固定数据延拓。



## 10. 续查固定参数延拓的截面问题

06:41 UTC 复核 [Luk, *On the Local Existence for the Characteristic Initial Value Problem*, §2.5, Theorem 2](https://arxiv.org/pdf/1107.0898)。原文的交截面为二球，给条宽所需的量是角度量非退化界、联络至三阶角导的范数及初始曲率的有限阶范数。不能只用“同样适用于环面”替代拓扑说明。§8.1 中把 $t$ 除以 $c$ 的动作也只宜用来展平数据域；若真用依角的因子作仿射归一，另一侧归一和光学函数都会变。以下替代前述这一局部步骤。

* 固定参数下 $c(w_1,y)$ 及足够多角导统一有界。这里由 (10) 和已恢复的 $T$ 的高有限阶界得出。自由资料在 $t=c$ 处先展平作光滑延拓，复原**原仿射 $t$** 后重解面积约束。正定性等给某个统一的额外宽 $\ell>0$，只求有限阶范数有界，可用半空间的光滑延拓算子。角盘取得足够小使同盘上 $c$ 的振幅小于 $\ell/10$，于是该盘可用同一常数上端 $t_{\max}$，比本盘 $c$ 大 $\ell/4$ 以上。角盘半径可极小，但对 $w_1$ 统一。
* 每盘内核套用球面版本。先把两初面在盘内的角点公共角度量延为球上正定度量。盘的过渡环仍保持原角点度量。每条初面都取从新角点量起的仿射参数 $\xi$（长面先把 $w$ 换为仿射差，角点归一只用常数）。在过渡环将资料矩阵 $G(\xi,y)$ 换成 $G(\zeta(y)\xi,y)$，$\zeta=1$ 在内盘，$0\le\zeta\le1$ 并在靠外的开环为零。角点度量不变，仿射 Raychaudhuri 的所有项都乘 $\zeta^2$，故仍相容。开环以外取球上角点度量沿 $\xi$ 恒定。角点扭量可任意光滑延拓。其余约束在各初面重解。此法没有要求球面存在平凡化标架，也不将整个环面嵌进球面。
* 固定 $s$ 下这些球面初值满足定理 2 的有限阶界，常数允许依赖这份真解的初资料。可在每盘套用统一小的横向长度。两个零面的长度若须一致，可将一边预先限制到小正长，采用互逆常数重标使两边参数范围相等，角点归一保持不变。条内规范联络界给 lapse、角度量和漂移的统一控制（漂移用扭量沿横边积分）；沿因果线角位移由零向长度乘积开方加横向漂移控制，缩小条宽可使其远小于盘内余量。短参数由 lapse 平方的一维积分恢复仿射 $t$，与原 $t$ 在 $w=w_1$ 相同。其低阶角和横向一阶变化由 lapse 的角导及另一零向导控制，亦即扭量和非仿射系数。因而可在较短统一条内继续使用 (3)，有 $|T|$ 的固定参数界，$c$ 保持在附加宽度内。
* 将各盘核心按局部几何唯一性拼接。靠 $t=c$ 的不同外加延拓无须一致，因 $c$ 为严格出流边，限制在各自内侧从原资料的依赖域所得解唯一。具体可先用 $c$ 的严格不等式在交界第一处作局部唯一延拓，(10) 决定同一个上图。所用内盘均有更大公共资料盘，沿因果线不足以从角侧逃出。这样不论原有 $w_1$ 越来越靠近何处的首次停点，都有对这份初值统一的小正宽。该论证只处理固定参数；所有涉及趋于零的 $s$ 的代价仍由 (11)–(25) 给出。



## 11. 进一步去掉相流平均和共用角帽计数

这是对 §9.2 的加强。由 (9) 可**逐条实际轨迹**排除尖峰跟踪问题，完全不用 R4-I (54)。对任意绝对连续路径 $y(w)$ 和区间 $I$，
\[
 \int_I|\chi_0(w,y(w))|_{G_0}^2\,dw
     = [E(w,y(w))]_{\partial I}
             -\int_I \partial_y E(w,y(w))\,y'(w)\,dw
     \le P\big(1+\|y'\|_{L^2(I)}\big).                            \tag{34}
\]
因此无需假定 $\int\sup_y|\chi_0|^2$，也无需截取正常观察者。这个证明使用 Raychaudhuri 提供的**平方原函数**，不是对 $\chi_0(w,y(w))$ 用未经允许的换元。

在 (30) 的短向无漂移坐标，按 R4-I §7.1 先停在任一自洽条件将失效时。停前 $dv/d\tau\asymp\omega$，$(P\omega)^{-1}\le du_{\rm aff}/d\tau\le P/\omega$，$|dy/d\tau|\le P$。则
\[
 \int_I |y'(w)|^2dw=\int\frac{|dy/d\tau|^2h(w)}{du_{\rm aff}/d\tau}\,d\tau
            \le P\omega\,\frac{s}{\omega}\sup h\le P s.         \tag{35}
\]
因 (32) 之前的 $\partial_w$ 形算子界，沿该实际观察线也有
\[
 \int \left(\frac{du_{\rm aff}}{d\tau}\right)^2
                     |\widetilde\chi_3|^2\,d\tau
       \le \frac{P}{\omega h(W)}
                   \int_I (1+|\chi_0(w,y(w))|^2)\,dw
       \le \frac{P}{\omega h(W)} .                               \tag{36}
\]
这里已使用 $W\le P$。这正替代 R4-I (30) 中唯一需跟踪径向尖峰的部分。无论新旧，两条线都可各自使用 (34) 至 (36)，不依赖初相上的换元。每个标签只需自身一张在协议尺度上受控的帽，末高也可各自不同。特别是 §9.3 的共同片数假设可删。初始球面和施加的那份真空信号仍须公用，每线可选有限串的不同一项。这里使用的是 §9 的坐标，不能在 (34) 里随意换成任意角标的 $\chi_3$。

直接后果是**有限幂次版本**。按 R4-I §14 改用 $\bar g=T^{-2}g$ 和其角尺度，若 $\omega\ge T^{1+2\sigma+\delta_0}$，$\bar h(W)\ge(PT\omega)^{-1}$，$\sup\bar h\le P$，各线有上述重标角帽和末端余量。只要原帽上的纯角控制和 (8)，不加混合界。用 R4-I (51) 的 $\bar s,A$，取 $d>5(m+10)$。公比 $\lambda>1+5/c$ 使更早脉冲至 $m+2$ 阶也 $\le P A\omega^{-1}$，因 $(\lambda-1)(1-(m+2)/d)d a_j> 3\log\omega$。本稿 (3)–(33) 直接以重标单位使用，$\bar s$ 仍是 $\omega$ 的固定负幂，所有 $P$ 仍可吸收。唯一变动是 (32) 右侧改成 $PT\omega$，(36) 右侧是 $PT$。后者恰配 R4-I (50) 的 $\sqrt T$ 潮汐预算。故 R4-I §14 的末段误差估计仍成立，主项 $A/\sqrt{\bar s}$ 压过 $P\sqrt{T/\omega}$。若把物理相流体积粗暴代入重标相图，三对动量坐标会引入额外的幂次；(34) 完全绕开了这一点。

此结论仍需在 $T$ 的物理尺度上有充足开角；它未证明一般 AF 可见片在该尺度受控。纯角输入在 (34)–(36) 一步极低，具体只需 $\log J_0$ 的八阶纯角界、逐线能量及初点扩张控制，而在特征传递步骤所需的纯角阶数远高于此。



## 12. R5 交接

06:48:40 UTC。§11 的逐线 (34)–(36) 是最后加强，优先使用。下一轮可独立复核 §§4–8，或优先改攻当 $J_*$ 有固定幂塌缩时的开放矩形问题。若 $G_0=j\gamma$，$\gamma^{\pm}$ 的纯角阶可控，主符号角能量权将涉及 $q/j$，累计为 $s\int du_{\rm aff}/j$；即使此积分仅次幂增长，$u=\sqrt{J_0}\tau$ 的小量也未必足以令 $\lambda$ 小，因为还有 $\mu$ 的 $1/J_0$ 放大。不能把本轮 $J_0^{-1}\le P$ 的推导直接替换为面积可塌缩的结论。实际频率、帽宽、纯角控制三项均未从一般延拓得到。原题未决。
