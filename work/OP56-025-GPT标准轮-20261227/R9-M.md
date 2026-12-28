# R9 M　光状锥中的真实真空集中

2026-12-27 11:07:50 UTC 接手，预计至 11:33:34 UTC。按 [R9 全局审视](R9-全局审视.md) 末段、席位说明 和 [R1 题面](R1-全局审视.md)。本稿攻 [R5-L §5、§7.1](R5-L.md) 的无例外集加强。以下为局部数学候选，尚未将其放进泛型初值的任何论证。

## 1　结论

**命题 M1。** 固定四维坐标盒及其内部包含原点的小盒，平直度量写成
\[
                 \eta=-2du\,dv+dx^2+dz^2 .
\]
有光滑真空度量 $g_j$ 在整个盒上满足
\[
  g_j\to\eta\ \text{一致},\qquad
  \sup_j\|\partial g_j\|_2<\infty,\qquad
  \liminf_j\|\mathcal P(\chi\Gamma(g_j))\|_2>0 .                \tag{1}
\]
$\mathcal P$ 按 R5-L §5 对联络的一形式脚取欧氏无散投影，$\chi$ 为原点附近恒为一的固定内截断。也可取线性化联络。正交时间空间坐标与上述零坐标可用正交线性变换互换。集中面是光状二平面 $\{u=x=0\}$。这些度量有一条极化空间 Killing 方向。

两级参数的作用如下。先取光状角缺陷大小 $\epsilon$，光滑芯半径 $\delta=\exp(-1/\epsilon^2)$，得到精确零尘解，非零的 Ricci 张量有大小 $O(\epsilon)$ 的 $L^1$ 范数。它的一阶物理量平方含 $\epsilon^2\log(1/\delta)$。固定这一解，再以远短于芯半径的波长 $\lambda$ 用真空波逼近。真空波本身只消耗 $O(\epsilon)$ 的额外一阶平方量。这里与 [R6-D §1、§3](R6-D.md) 的类时轴有别，支撑锥角的有效物质为无迹零尘，能与光速波同走。

反 Burnett 的思路可对照 [Huneau–Luk](https://arxiv.org/abs/1706.09501)、[Luk–Rodnianski](https://arxiv.org/abs/2009.08968) 和 [Touati](https://arxiv.org/abs/2402.17530)。本例背景的高阶范数没有小量，也没有覆盖全盒的第二族无焦零面先验。下文在本例中直接作单相构造，不调用这些文献的大范围存在性结论。

## 2　零尘锥的光滑图

在 $2+1$ 维用一个常数内积空间，基 $L,N,E$ 满足 $\langle L,N\rangle=-1$、$\langle E,E\rangle=1$，其余配对为零。令
\[
 T L=0,\qquad T N=E,\qquad T E=L .
\]
取 $0\ne f\in C_c^\infty(\mathbb R^2)$ 径向，支于单位圆盘。平面 $(u,x)$ 用极坐标 $(r,\vartheta)$。置
\[
 \nu=\epsilon\delta^{-2}f(u/\delta,x/\delta)^2,\qquad
 m(r)=\int_0^r s\nu(s)\,ds,\qquad q=-m\,d\vartheta .
\]
则 $dq=-\nu\,du\wedge dx$。先用径向同伦 $\mathcal H$ 在这个平面内解结构方程
\[
 \theta^N=du,\quad \theta^E=dx-\mathcal H(q\wedge du),
 \qquad \theta^L=dv-\mathcal H(q\wedge\theta^E),\qquad
 \omega=Tq .
\]
三分量为向量值余标架 $\theta=L\theta^L+N\theta^N+E\theta^E$。显然 $d\theta+\omega\wedge\theta=0$。因此 $\omega$ 是 $\bar g_*=\langle\theta,\theta\rangle$ 的 Levi-Civita 联络形式。以 $\theta_0=Ldv+Ndu+Edx$ 记平直余标架，
\[
 |\theta-\theta_0|\lesssim\epsilon,\qquad
 |D\theta|+|q|\lesssim \epsilon/(r+\delta),\qquad
 |D^2\theta|+|Dq|\lesssim\epsilon/(r+\delta)^2 .                \tag{2}
\]
确实 $\mathcal H(Fdu\wedge dx)=(u\,dx-x\,du)\int_0^1 t F(tu,tx)\,dt$，逐次代入即得。

作一次光滑零旋转 $\theta\mapsto\exp(hT)\theta$，其中 $h=-\theta^L_x/\theta^E_x$。则 $q\mapsto q-dh$，保持 (2) 中所需的一阶界。后文以星号指旋转后量，写
\[
 \theta_*^N=du,\qquad \theta_*^E=P_*dx+B_*du,\qquad
 \theta_*^L=dv+J_*du,\qquad \omega_*=Tq_* .                   \tag{3}
\]
整个标架独立于 $v$，$\partial_v=L$ 平行。曲率形式为 $T\,dq_*$，故
\[
    \operatorname{Ric}(\bar g_*)=F^2du^2,\qquad
    F=\epsilon^{1/2}\delta^{-1} f(u/\delta,x/\delta)P_*^{-1/2}.
                                                                    \tag{4}
\]
例如 $R(E,N)N=(\nu/P_*)E$，这里时空向量以余标架后的坐标表示。下文的曲率约定是 $R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$。

## 3　从零尘到真空所需的逼近

**引理 M2。** 固定 (3)–(4) 的光滑解及任一固定有限盒，$\epsilon$ 只需使余标架在一个固定小邻域内。存在光滑实标量和 $2+1$ 维度量满足
\[
 \operatorname{Ric}(\bar g_\lambda)=2d\psi_\lambda\otimes d\psi_\lambda,
 \qquad \Box_{\bar g_\lambda}\psi_\lambda=0 ,
\]
\[
 \bar g_\lambda\to\bar g_* \ \text{在 }C^1,\qquad
 \psi_\lambda\to0 \ \text{在 }C^0,\qquad
 d\psi_\lambda=F\cos(u/\lambda)\,du+o_{C^0}(1).                \tag{5}
\]
允许误差常数依赖固定的全部光滑背景。§§5–8 证明引理。

据此取
\[
              g_{\epsilon,\lambda}
       =e^{-2\psi_\lambda}\bar g_\lambda+e^{2\psi_\lambda}dz^2 .
\]
这是真空度量。直接用一维翘积公式，底部 Ricci 为 $\operatorname{Ric}(\bar g_\lambda)-2d\psi_\lambda^{\otimes2}+\bar g_\lambda\Box_{\bar g_\lambda}\psi_\lambda$，竖直分量为 $-e^{4\psi_\lambda}\Box_{\bar g_\lambda}\psi_\lambda$。因为 $\int F^2du\,dx\lesssim\epsilon$，可逐 $\epsilon$ 选 $\lambda$ 使
\[
   \|g_{\epsilon,\lambda}-(\bar g_*+dz^2)\|_\infty\le\epsilon,\qquad
   \|\partial(g_{\epsilon,\lambda}-(\bar g_*+dz^2))\|_2
                                                  \lesssim\sqrt\epsilon .
                                                                    \tag{6}
\]
由 (2) 得 (1) 前两项。

## 4　投影下界

加入 $z$ 方向上的恒等分量，把 $\theta_0$ 视为常数矩阵。坐标联络为
\[
 \Gamma_*=\theta_*^{-1}d\theta_*+\theta_*^{-1}T\theta_*\,q_*
 =d(\theta_0^{-1}\theta_*)+\theta_0^{-1}T\theta_0\,q_*+O_{L^2}(\epsilon).
\]
这里 $T$ 在 $z$ 方向补零。第一项截断后投影只余 $O_{L^2}(\epsilon)$。由 (6)，真空联络与此至多相差 $O_{L^2}(\sqrt\epsilon)$。只须证 $\|\mathcal P(\chi q_*)\|_2\gtrsim1$。在 $\chi=1$ 的小柱中取测试
\[
       w=\alpha(v,z)\,\epsilon\log(r_0/r)
\]
在 $2\delta<r<r_0/2$ 上如式，内侧平滑接成常值 $\epsilon\log(r_0/\delta)$，外侧平滑接成零。$\alpha$ 为固定非负非零内截断。有 $\|Dw\|_2\le C$，而
\[
   \left|\int w\, [d(\chi q_*)]_{ux}\right|
      =\epsilon^2\log(r_0/\delta)\int f^2\int \alpha\ \gtrsim1 .
\]
外微分不见梯度部分，分部给所需下界。换为线性化联络只损失 $O_{L^2}(\epsilon)$。这也给 $\|\mathrm{Ric}^{(1)}(\chi(g_{\epsilon,\lambda}-\eta))\|_{\dot H^{-1}}\gtrsim1$，因为线性 Ricci 由联络外微分的常数缩并给出，$T\,dq_*$ 这项缩并后的 $uu$ 分量为 $\nu$。证明了 M2 推 M1。

## 5　单零标架的演化

以下固定 $\epsilon,\delta$。写 $t=u+v,\ y=u$，在 $t=0$ 给初值，正反向演化。始终取
\[
 \theta^N=du,\qquad
 \theta^E=Pdx+Bdu,\qquad
 \theta^L=dv+Kdx+Jdu,\qquad
 \omega_v=0.                                                   \tag{7}
\]
把 $L,N,E$ 同时视为对应的标架向量场，则
\[
 L=\partial_t,\quad E=P^{-1}(\partial_x-K\partial_t),\quad
 N=\partial_y+(1-J)\partial_t-B E .
\]
记 $\omega$ 的三个一形式分量为
\[
  \omega L=pL+kE,\qquad \omega N=-pN+qE,\qquad
  \omega E=qL+kN .
\]
以 $\alpha$ 为待求一形式，$a=\alpha(L),b=\alpha(E),c=\alpha(N)$。$p_N$ 等下指标均表在标架上取值。给定 $\alpha$，记 $\mathscr R$ 为代数曲率中 Ricci 等于 $2\alpha\otimes\alpha$ 者，在三维唯一，即
\[
 \langle D,\mathscr R(X,Y)C\rangle
 =\langle D,X\rangle S(C,Y)-\langle D,Y\rangle S(C,X)
 -\langle C,X\rangle S(D,Y)+\langle C,Y\rangle S(D,X)
 -\tfrac12\operatorname{tr}S
  \{\langle D,X\rangle\langle C,Y\rangle-\langle D,Y\rangle\langle C,X\rangle\},
\]
其中 $S=2\alpha\otimes\alpha$，各向量按余标架取值。保留结构方程中的 $v$ 分量
\[
   \partial_v\theta_i=\omega_i L,\qquad
   \partial_v\omega_i=\mathscr R(L,\theta_i),\qquad i=u,x .       \tag{8}
\]
这里 $i=u$ 指原坐标，即 $\theta_u=\theta(\partial_y+\partial_t)$，$\partial_v=\partial_t$。右端第一式沿 $N$ 分量为零，与 (7) 相容。标量用下列对称双曲系统
\[
\begin{aligned}
 2N a-E b &= -q_E a-k_E c+2p_N a+2k_N b,\\
 (L+N)b-E(a+c)&=(q_N-p_E)a-(k_E+q_E)b+(k_N+p_E)c,\\
 2L c-E b &= -q_E a-k_E c .
\end{aligned}                                                    \tag{9}
\]
合记 $Z=(\theta,\omega,a,b,c)$，(8)–(9) 是
\[
     A^t(\theta)Z_t+A^x(\theta)Z_x+C Z_y=\mathcal B(Z),           \tag{10}
\]
矩阵对称，$A^t$ 一致正定只需 (7) 邻近平直，$C$ **常数**，只在 $a,b$ 上分别为 $2,1$，其余为零。这解释了即使 $\partial_y c$ 达到 $\lambda^{-1}$ 也可适用固定时长的误差估计。

### 5.1　约束传播

令 $\mathcal T=d\theta+\omega\wedge\theta$，$\mathcal U=d\omega+\omega\wedge\omega-\mathscr R$，$\mathcal A(X,Y)=(D_X\alpha)(Y)-(D_Y\alpha)(X)$，$D$ 是标架联络的协变导数。由 (8)，$\iota_L\mathcal T=\iota_L\mathcal U=0$。由 (9)，$\operatorname{tr}D\alpha=0$，$\iota_{L+N}\mathcal A=0$。初面上要求 $\mathcal T,\mathcal U$ 的拉回为零及 $\alpha$ 的拉回为某个函数的微分。因
\[
           d\alpha=\mathcal A+\alpha(\mathcal T)
\]
且 $L,L+N$ 横截初面，故三项初始均为零。

又 $D\mathcal T=\mathcal U\wedge\theta$，$D\mathcal U=-D\mathscr R$，$d\mathcal A=-d(\alpha(\mathcal T))$。后两右端是三项的光滑系数线性组合。对 $D\mathscr R$ 说明如下。微分其两个余标架因子只出 $\mathcal T$，余项在三维用代数双对偶即是 $S-\tfrac12\operatorname{tr} S\,\bar g$ 的协变散度（只微分标架分量），可将上面代数式代入或用两侧反对称指标各与体积形式收缩。该散度为
\[
    2\alpha_j\operatorname{tr}D\alpha+
           2\alpha^i\big((D_i\alpha)_j-(D_j\alpha)_i\big).
\]
对 $d\mathcal A$ 用刚写的 $D\mathcal T$ 即可。分别收缩 $L,L,L+N$ 就得到齐次耦合运输方程，故三项恒零。于是 $\omega$ 真为 Levi-Civita 联络，在单连通工作域上可取 $\alpha=d\psi$，(8)–(9) 给出引理 M2 的两条精确方程。

## 6　初始约束及其两阶准备

令 $X=\partial_x,\ U=\partial_y$ 为 $t=0$ 上切向量，故 $U=\partial_u-\partial_v$。选
\[
 K=0,\quad B=P d,\quad d=B_*/P_*,\quad J_x=P j,\quad
 j=J_{*x}/P_*,\quad D_0=1-J,
 \quad \theta_X=P E,\quad\theta_U=N-D_0 L+B E .
\]
用 $p,k,q$ 暂记 $\omega_X$ 的三个分量。余标架无挠和剩余的一个自由量按下列取值
\[
\begin{aligned}
    k_U&=-p/P+d k,& q_U&=j-D_0 p/P+d q,& p_U&=-k/P,\\
    P_y&=(P d)_x+q-D_0 k .
\end{aligned}                                                     \tag{11}
\]
这里 $p_U$ 是所选自由量，其他三式正是
$\partial_x\theta_U-\partial_y\theta_X+\omega_X\theta_U-\omega_U\theta_X=0$。曲率约束为
\[
 \partial_y\omega_X=\partial_x\omega_U+[\omega_X,\omega_U]
                                      -\mathscr R(\theta_X,\theta_U).
                                                                    \tag{12}
\]
写 $\varphi=y/\lambda$，给定
\[
 \psi_{\rm in}=\lambda F\sin\varphi,\qquad
 a_{\rm in}=\lambda^2 M\cos\varphi,\qquad
 M=-\tfrac12 P_*^{-1}\partial_x(P_*^{-1}F_x).
\]
为使初面上一形式精确，取
\[
   b_{\rm in}=P^{-1}\partial_x\psi_{\rm in},\qquad
   c_{\rm in}=(\partial_y-d\partial_x)\psi_{\rm in}+D_0a_{\rm in}. \tag{13}
\]

### 6.1　可解性

用 $V=(p,k,q,P)$，(11)–(12) 成为关于 $y$ 的一阶系统。把 $J$ 按 $J_*+\int_0^x (P-P_*)j\,dx'$ 算出。主部为 $V_y=A V_x$，其中
\[
 A=\begin{pmatrix}
 0&-1/P&0&k/P^2\\
 -1/P&d&0&p/P^2\\
 -D_0/P&0&d&D_0p/P^2\\
 0&0&0&d
 \end{pmatrix}.                                                 \tag{14}
\]
两个单特征根为左上 $2\times2$ 块的特征值，离 $d$ 有统一余量。二重根 $d$ 有两个独立特征向量，因为 $(A-dI)$ 的第三行恰是第二行的 $D_0$ 倍。各谱投影光滑，取其转置乘自身之和给光滑正定对称化子。

以下只需任意预定的有限初面矩形。可把 $x$ 延到大圆周，在矩形外将 $J-J_*$ 的积分乘光滑截断，在 $x$ 端为零。背景量平滑延拓保持小振幅，$F$ 延零。若延拓后的背景未满足平均方程，在矩形外将背景代入平均方程的误差作为固定光滑外力补上。这样 (11)–(13) 在矩形上不变。在延拓区 (14) 仍可保留，因 $J_x$ 的附加项全是低阶。非局部积分在 $H^s_x$ 有界，故对称双曲 Picard 和能量估计照常适用。取 $y$ 下端在 $F$ 支集之前，给 $V_0=(0,0,(q_*)_x,P_*)$ 为初值，这里 $(q_*)_x$ 指一形式在 $X$ 上的分量。

### 6.2　初面展开

对背景固定后，系统右端的非主部是 $V,J,y,x,\lambda,\varphi$ 的光滑函数，$\varphi$ 周期 $2\pi$。其零阶平均正是 (3)–(4) 的约束，因为在 $a=b=0,c=F\cos\varphi$ 时
\[
              \mathscr R(\theta_X,\theta_U)
                              =2P F^2\cos^2\varphi\ T.
\]
按总导数 $\partial_y+\lambda^{-1}\partial_\varphi$ 解至二阶，得
\[
 V=V_0+\lambda V_1+\lambda^2 V_2+O(\lambda^3),\quad
 V_1=(0,0,-P_*F^2\sin(2\varphi)/2,0).                          \tag{15}
\]
其中 $V_2$ 是光滑 $\pi$ 周期函数。为核实平均部分，零阶非平均方程确定了所示的 $V_1$ 振荡项。一次显含 $\lambda$ 的曲率源只含 $\sin\varphi\cos\varphi$，其平均为零。$V_1$ 振荡项只在 $q$ 分量，曲率源不含 $q$，其余线性化系数与相位无关。因此一次平均满足齐次线性系统，零初值给零。二阶时同法先取 $V_2$ 的振荡部分，再取平均。平均未知量总按 (14) 在背景的线性化方程求出，其他源都已知。各次只出现 $\pi$ 周期，$J$ 的积分保持相位不变。

具体误差按如下取。再用零均值 $V_3$ 原函数消去二阶振荡余项，所得近似解的残差为 $O(\lambda^3)$，任意固定有限个 $\partial_x,\lambda\partial_y$ 导数下保持此阶。所有校正在初始 $y$ 下端都为零。精确解与近似解之差的 $H^s_x$ 能量估计在固定 $y$ 区间给 $O_s(\lambda^3)$。只需自举差在 $H^s_x$ 小于固定常数，$s\ge3$，对称化子的 $y$ 导数由方程得一致界，显含 $\varphi$ 的低阶项不需要 $y$ 导数。用方程回代误差的 $y$ 导数，每一阶至多失去 $\lambda^{-1}$ 及一阶 $x$ 导数。故去掉 $\lambda^3 V_3$ 后 (15) 在任意预定有限阶 $\partial_x,\lambda\partial_y$ 导数下成立。高阶光滑性由固定 $\lambda$ 时的标准延续得出。

## 7　时空中的三阶近似

对 (10) 用同一相位 $\varphi=y/\lambda$，取
\[
 Z^{\rm app}=Z_0+\lambda Z_1+\lambda^2 Z_2+\lambda^3 Z_3,\qquad
 Z_0=(\theta_*,\omega_*,0,0,F\cos\varphi).
\]
各系数依赖 $(t,y,x,\varphi)$，几何量在 $\varphi\mapsto\varphi+\pi$ 下偶，标量三分量在这个变换下奇。因 (8) 中曲率二次，(9) 对三分量线性，以下递推均保持这个性质。

令 $H=(\theta,\omega,c)$，$W=(a,b)$。在每阶 $m=0,1,2$，已知 $W_m$ 时，$H_m$ 由 (8) 及 (9) 末行确定，按每个 $(y,x,\varphi)$ 解 $t$ 常微分方程，初值是 §6 对应的系数。(9) 末行的 $E b$ 在此只微分已知的 $b_m$ 或更低项。对 $m=0$，所示 $Z_0$ 满足方程，因为 $L$ 平行且 $\mathscr R(L,\cdot)=0$。$m>0$ 时未知最高阶只线性出现，故任意固定有限时段均可解。再由 (9) 前两行在阶 $m$ 的余量确定
\[
                 2\partial_\varphi a_{m+1},\qquad
                  \partial_\varphi b_{m+1}.
\]
右端对半周期平移为奇，唯一取同样为奇的原函数即可。最后取 $H_3=0$。所得 (10) 残差在固定有限阶的 $\partial_t,\partial_x,\lambda\partial_y$ 下为 $O(\lambda^3)$。

### 7.1　两项非平凡核对

第一，$W_1,W_2$ 在 $t=0$ 的值不能再任选，须与约束初值吻合。第二，度量的一阶振荡项必须为零，才能在 (5) 得到 $C^1$ 收敛。逐项验证如下。

写 $E_*=P_*^{-1}\partial_x$ 及 $Y_*=\partial_y-d\partial_x$。零阶方程给
\[
             a_1=0,\qquad b_1=(E_*F)\sin\varphi .
\]
(8) 的 $p,k$ 方程右端是 $\mathscr R(L,\theta_i)L$ 的分量，只有 $a^2,ab,ac,b^2$，没有 $bc$ 或 $c^2$。因此一次 $p,k$ 的 $t$ 导数为零，初值也为零。由 (8) 第一式及 (15)，$\theta_1=0$。$q_1$ 无须消失。接着
\[
 c_1=\big(Y_*F+\tfrac t2 E_*^2 F\big)\sin\varphi,\qquad
 a_2=-\tfrac12(E_*^2 F)\cos\varphi=M\cos\varphi .
\]
在 $t=0$ 上，
\[
 \partial_\varphi b_2=
   \big([E_*,Y_*]F-(q_*)_E E_*F\big)\sin\varphi=0 .
\]
最后等号由 $P_{*y}-(P_*d)_x=(q_*)_x$ 直接给出。故 $b_2(0)=0$，也与 (13) 及 $P_1=0$ 一致。这样全部初值至二阶都匹配。这里 $c_1$ 的 $t$ 导数保留下来很重要，即使背景本身沿 $L$ 不变。

## 8　从近似到精确

取足够大的初面矩形，正反时间分别用随 $|t|$ 缩小的矩形，使边界以超过 (10) 的统一特征速度内移，仍覆盖所需工作盒。速度界只用余标架的固定紧邻域。记
\[
 \|e\|_{s,\lambda}=\sum_{|\beta|\le s}
       \|(\lambda\partial_{x,y})^\beta e\|_{L^2(dx\,dy)},\qquad s\ge5 .
\]
引入真解误差 $e=Z-Z^{\rm app}$，初面由 §6 和 §7.1 得 $\|e(0)\|_{s,\lambda}\lesssim\lambda^3$。在 $\|e\|_{s,\lambda}\le\lambda^{5/2}$ 下，二维缩放嵌入给
\[
              \|e\|_\infty\lesssim\lambda^{3/2},\qquad
              \|\partial_{x,y} e\|_\infty\lesssim\lambda^{1/2}.
\]
近似解的 $Z^{\rm app}$ 及 $\partial_x Z^{\rm app},\partial_t Z^{\rm app}$ 的有限阶缩放导数一致有界。虽然 $\partial_y Z^{\rm app}$ 可大，但 (10) 中 $C$ 为常数，误差方程右端不出现它。$A^\mu(\theta^{\rm app})$ 的任一阶正阶缩放空间导数为 $O(\lambda)$，其中纯背景导数贡献 $O(\lambda)$，由 $\theta_1=0$ 其余贡献 $O(\lambda^2)$。对称双曲估计于是给
\[
  \|e(t)\|_{s,\lambda}\le
       C\bigg(\lambda^3+\int_0^{|t|}\|e(\pm s')\|_{s,\lambda}\,ds'\bigg).
                                                                    \tag{16}
\]
为明确此处的一阶代价，误差方程的非主部除残差外只含
\[
 \mathcal B(Z)-\mathcal B(Z^{\rm app})
 -\sum_{\mu=t,x}(A^\mu(\theta)-A^\mu(\theta^{\rm app}))
                                          \partial_\mu Z^{\rm app}.
\]
其缩放范数由 $C\|e\|_{s,\lambda}$ 控制。由方程亦有
$\|\partial_t e\|_{s-1,\lambda}\lesssim\lambda^{-1}\|e\|_{s,\lambda}+\lambda^3$，及 $\|\partial_t e\|_\infty\lesssim1$。微分主部交换子中，若击中纯近似系数，正阶缩放导数的 $O(\lambda)$ 支付一次非缩放导数。若击中系数差，用通常缩放乘积估计，最高系数导数的 $L^2$ 为 $O(\|e\|_{s,\lambda})$，乘 $\partial_{t,x}e$ 的 $L^\infty$。另一项用系数差的一阶缩放导数 $O_{L^\infty}(\lambda)$ 乘 $\partial_{t,x}e$ 的 $s-1$ 阶缩放范数。能量本身微分只需 $\partial_t A^t,\partial_x A^x$ 有界，边界通量有利。故 (16) 的常数可依赖整个固定背景和时长，无 $\lambda$ 损失。

Gronwall 给 $\|e\|_{s,\lambda}=O(\lambda^3)$，闭合自举。对每个固定 $\lambda$，标准光滑对称双曲局部理论和一阶延续判据给所需时段的解。这里一阶量对固定 $\lambda$ 有界即可。由 §5.1 是精确解，$\theta_1=0$ 和误差估计给 $C^1$ 收敛。由 $\alpha$ 的展开有 $d\psi=F\cos\varphi\,du+O(\lambda)$，$\partial_t\psi=a$，与初面值合用得 $\|\psi\|_\infty=O(\lambda)$。证毕。

## 9　改图必须付出的代价

**推论 M3。** 在 (1) 的任一固定小内柱 $Q$ 中心穿过集中平面时，有
\[
       \inf_{B\colon Q\to GL(4,\mathbb R)}
            \|\Gamma(g_j)-B^{-1}d B\|_{L^2(Q)}\ \ge c_Q>0            \tag{17}
\]
对充分大的 $j$ 成立。下确界对一切光滑矩阵场取，不要求 $B$ 或逆有先验上界。因此在 [R9-L 定理 2](R9-L.md) 的设置中，若要把例外集彻底去掉并保留新图的强 $W^{1,2}$ 消失，则任何覆盖本柱的真坐标变换都不得有统一双 Lipschitz 常数。

证明时先用零尘联络 $\Gamma_*$。固定 $v,z$ 和 $\delta<r<r_0$，取 $(u,x)$ 平面半径 $r$ 的整圆。在标架内它的平移为
\[
      \exp\!\left(-T\oint q_*\right)
        =\exp\!\left(\epsilon T\int_{\mathbb R^2} f^2\right).
\]
回坐标架只作一个一致趋恒等的标架共轭（固定的 $\theta_0$ 除外）。与单位矩阵之差至少 $c\epsilon$。又 $\oint|\Gamma_*|\,d\ell\le C\epsilon$。$B^{-1}d B$ 的整圈平移是恒等。若两联络沿圈的 $L^1$ 差小于一，用有界 $L^1$ 系数下常微分方程的差估计，得到该差至少 $c'\epsilon$，否则已经足够。于是
\[
        \int_{\partial B_r^2}|\Gamma_*-B^{-1}dB|^2\,d\ell
                                      \ \ge c''\epsilon^2/r .
\]
积 $dr\,dv\,dz$ 得 (17) 对 $\Gamma_*$ 成立。由 (6) 取三角不等式即得真空版本。这也说明只要保留按 $dr/r$ 计的正比例整圈，就不能在这些圈上统一抹去联络代价。

特别若 $Y$ 将物理柱光滑等距嵌入另一张图，$\widetilde g$ 及其逆有统一坐标界，令 $B=DY$，则
\[
 \Gamma(g_j)-B^{-1}dB=B^{-1}\widetilde\Gamma(Y)(DY,DY),\qquad
              \int_Q |DY|^6|\widetilde\Gamma(Y)|^2\ge c'_Q .        \tag{18}
\]
这里 $B^{-1}=g_j^{-1}B^{\mathsf T}\widetilde g(Y)$，且体积 Jacobian 有上下界。若 $\|\widetilde\Gamma\|_2\to0$，则 $|DY|$ 必无界。利用联络 **物理侧** 在 (17) 中的测量至关重要，(18) 还不足以排除大快度。举例说 $T$ 是零旋转生成元，可由固定在纵向的 Lorentz 推移共轭为任意小的非零倍数，因此不能仅据平移矩阵的谱得一个无条件的新图能量下界。

## 10　任意横向测度都可出现

**推论 M4。** 取平面 $(u,x)$ 上任意非负有限紧支测度 $\mu$，存在 (1) 前两项所述的真空列，使每个固定光滑内截断 $\chi$ 都有
\[
     |\mathcal P(\chi\Gamma(g_j))|^2\,d^4x
       \ \rightharpoonup\ c_f\,\chi^2\,d\mu(u,x)\,dv\,dz,\qquad
     c_f=\frac{|\theta_0^{-1}T\theta_0|^2}{2\pi}
                       \left(\int_{\mathbb R^2} f^2\right)^2 .      \tag{19}
\]
特别是 $\mu$ 可有光滑正密度。因此即使物理投影平方的弱极限在开集内对体积绝对连续，仍不能删除 (24) 的容量例外。这里的投影平方与有效物质张量须区分，后者在本列的平直极限为零。

**证明。** 每步用有限正原子测度 $\sum_i w_i\delta_{o_i}$ 逼近 $\mu$，中心相异且在公共紧部，质量总和有界。取 $R_j\downarrow0$ 使各 $B_{2R_j}(o_i)$ 不交。再取每点角参数 $\epsilon_i>0$ 极小，使
\[
  \sum_i \epsilon_i \sqrt{1+|\log R_j|}\longrightarrow0,\qquad
    \delta_i=R_j\exp(-w_i/\epsilon_i^2)<R_j/2 .
\]
各中心按 §2 取 $q_i,\nu_i$，用相应中心的径向同伦 $\mathcal H_i$，置
\[
 q=\sum_i q_i,\quad
 \theta^E=dx-\sum_i\mathcal H_i(q_i\wedge du),\qquad
 \theta^L=dv-\sum_i\mathcal H_i(q_i\wedge\theta^E).
\]
则 $\theta-\theta_0=O(\sum_i\epsilon_i)$ 一致，结构方程保持，$d q=-(\sum_i\nu_i)du\wedge dx$。旋转到 (3) 后仍满足 (4)，$F$ 用各芯上的光滑带符号平方根之和再除以 $\sqrt{P_*}$ 即可。有限个芯的支撑不交。M2 的证明逐字适用，只须初面 $y$ 的下端在所有芯之前。

核对 $D\theta$ 的统一 $L^2$ 界。在包含各中心的一个固定大凸圆盘内，$\sum_i\epsilon_i/(|\,\cdot-o_i|+\delta_i)$ 的 $L^2$ 范数有界，因内圆盘 $B_{R_j}(o_i)$ 分离，各自平方积分 $O(w_i+\epsilon_i^2)$，而各自外部范数之和为 $o(1)$。该和控制 $q,D\theta^E$ 和微分 $\theta^L$ 时未击中 $\theta^E$ 的部分。击中 $\theta^E$ 的部分另有上界
\[
 C\sum_i\epsilon_i\int_0^1 t\,|D\theta^E(o_i+t(X-o_i))|\,dt
 \quad(X=(u,x)).
\]
由二维缩放和 Minkowski，其 $L^2$ 范数至多 $C\sum_i\epsilon_i\|D\theta^E\|_2$。因而 (6) 的真空对角化可使一阶差为 $o(1)$，用 $\int F^2=O(\sum_i\epsilon_i)$ 即可。

现在在未旋转标架用 §4 的联络分解，得
\[
 \mathcal P(\chi\Gamma(g_j))
       =\theta_0^{-1}T\theta_0\ \mathcal P(\chi\sum_i q_i)+o_{L^2}(1).
\]
右边各 $q_i$ 截到半径 $R_j$，并将 $\chi$ 换成 $\chi(o_i,v,z)$，总误差仍为 $o_{L^2}(1)$。所得一形式在四维无散，因它只有各内盘上的整圆切向分量。因此 $\mathcal P$ 完全可以去掉。在每个盘内，
\[
         \int_{B_{R_j}(o_i)}|q_i|^2\,du\,dx
             =\frac{w_i}{2\pi}\left(\int f^2\right)^2+O(\epsilon_i^2)
\]
由角积分直接得出。用任一固定连续紧支函数检验即证 (19)。∎

## 11　停点

M1 还有一条尺度信息。由 (2)、(5) 在选取对角列时可同时使 $\|\partial g_j\|_\infty\lesssim\sqrt\epsilon/\delta$。波长再短也无需付额外的一阶导数，因为微分标量的主项正是 $F\cos\varphi\,du$。故把 R5-L §7.1 的小量换成 $\|g_j-\eta\|_\infty^p\log(2+\|\partial g_j\|_\infty)\to0$，任意 $p>2$ 均不足。$1<p\le2$ 未定。

主要断点是 (18) 尚未控制任意大相对快度的图变换。更根本地，(1) 是逐个精确光滑真空盒的序列，未从一份光滑完备 AF 初值在首点前产生，也不涉及初值全空间中非贫乏性。未由局部反例推出原题结论。若接续可查光状集中能否在实际终端出现及 (18) 的快度障碍。

本席 R9 11:07:50 UTC 起，主体推导和 §10 于 11:29:28 已写入。11:29:46 至 11:35:04 两次回显跨过 11:33:34 计划转轮点，按自然时间无补时，计划段 25 分 44 秒，之后仅留停点，无可核故障。总轮数 R1–R15，本席候派。
