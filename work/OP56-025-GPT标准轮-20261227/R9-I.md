# OP56-025 R9 · I 席。用实际旧解的低阶传递代替整帽高阶输入

10:24:42 UTC 接续，负责人主攻段为 10:29:11–11:29:11，自然时间，间隔全计。按 R9 全局审视的 I 分工。沿用原题 $X$、两个时间方向、实际真空发展、初相预算与 R8-I §§4、12–14 的量词。目标是去掉 R8-I (53) 一类原入射面的高阶输入，特别不能预设任意**新解**有整齐的开带。

## 1. 思路

在一张孤立光面上，共形角度量本来就是自由资料。逐线 Raychaudhuri、单点 Jacobi 以及满秩并不排除任意角振荡。这里改用**原来的真实发展中，连接早期资料与接收光面的真空双零区域**。若这部分可以取得，则检验其低阶量，看能否推出所需高角阶，并在目标面上用 R8-I 的真空播入。贯穿的长条只对旧解作要求。特别区分两类导数：

* 不希望控制 $\nabla_{e_3}\widehat\chi_3,\nabla_{e_4}\widehat\chi_4$，它们含极端曲率。也不希望有 $\partial_y^j\partial_{3,4}\log q$ 的输入。
* 高纯角阶用两个散度、两种屏曲率及归一化的 Raychaudhuri 恢复，全部零阶输入在旧解的已知区检验。坐标恢复要防止在终点从光学标定改仿射时又求出径向高导，所以后面也要改 R8-I 的标定。

开局先对完整屏幕。仍是局部真空方程，没有用到全域终局假设。下面给出候选。



## 2. 纯角阶的双向通量，不假设极端曲率

### 2.1 几何方程

考虑旧解中光滑双零区，完整闭二维定向屏幕 $S_{u,v}$，取
\[
  g=-2q\,du\,dv+G(dy-Bdu)^2,\qquad
         X=\partial_u+B^i\partial_i,\quad Y=\partial_v .
\]
也允许两个方向都有移速（只需几何 Lie 导）；先写上式。用 $X,Y$ 作用在角张量指屏幕间流的 Lie 导。令
\[
  2\chi=XG,\quad 2\lambda=YG,\quad
  \theta=\operatorname{tr}\chi,\quad \mu=\operatorname{tr}\lambda,
 \quad a_i=-q^{-1}g(\nabla^{(4)}_iX,Y),\quad
     d_i=-q^{-1}g(\nabla^{(4)}_iY,X).
\]
$\chi,\lambda$ 此处均降指标，$\nabla$ 是 $G$ 的角联络。$K$ 为内禀 Gauss 曲率，$\ell=a+d=\nabla\log q$。记
\[
  b=\operatorname{div}\lambda-\nabla\mu,\quad
  c=\operatorname{div}\chi-\nabla\theta,\quad
  C=\operatorname{curl}a=-\operatorname{curl}d,\quad
  M_a=\operatorname{div}a-K,\quad M_d=\operatorname{div}d-K .
\]
$\operatorname{curl}a=\epsilon^{ij}\nabla_i a_j$，正交同向坐标中 $J(x_1,x_2)=(-x_2,x_1)$。

R4-I (12) 及交换两零向，给
\[
 \begin{split}
  X\theta&=(X\log q)\theta-|\chi|^2,\qquad
  Y\mu=(Y\log q)\mu-|\lambda|^2,\\
  Ya&=b+\mu d,\qquad Xd=c+\theta a,\qquad
                   YB=q(d-a)^\sharp,\\
  X\lambda&=q(\nabla_{(i}a_{j)}+a_i a_j-KG_{ij}/2)
    +\chi_{(i}{}^k\lambda_{j)k}-(\theta\mu-\chi:\lambda)G_{ij}/2,\\
  Y\chi&=q(\nabla_{(i}d_{j)}+d_i d_j-KG_{ij}/2)
    +\lambda_{(i}{}^k\chi_{j)k}-(\theta\mu-\chi:\lambda)G_{ij}/2.
 \end{split}                                                       \tag{1}
\]
后两式 Lie 导较屏协变导多出 $\chi\lambda+\lambda\chi$；取迹后 $X\mu=q(\operatorname{div}a+|a|^2-K)-\theta\mu$，$Y\theta$ 对称。以下不求 $X\chi,Y\lambda$ 除各自的迹。


由曲率变分、外微分及体元变分，
\[
 \begin{split}
 YK&=\operatorname{div} b-\mu K,\qquad
 XK=\operatorname{div} c-\theta K,\\
 YC&=\operatorname{curl} b+\nabla\mu\wedge d-2\mu C,\qquad
 XC=-\operatorname{curl} c-\nabla\theta\wedge a-2\theta C,\\
 YM_a&=\operatorname{div}(\mu d)-2\lambda:\nabla a
                    -(2b+\nabla\mu)\cdot a+\mu K,\\
 XM_d&=\operatorname{div}(\theta a)-2\chi:\nabla d
                    -(2c+\nabla\theta)\cdot d+\theta K .
 \end{split}                                                       \tag{2}
\]
特别 $M_a,M_d$ 不再含 $\nabla b,\nabla c$。由 (1) 计算两个散度的另一方向导数，
\[
 \begin{split}
 X b&=\tfrac q2(\nabla K+J\nabla C)+F_b,\\
 Y c&=\tfrac q2(\nabla K-J\nabla C)+F_c,\\
 F_b &\in
   \chi*\nabla\lambda+\lambda*\nabla\chi+
       q\{\ell*\nabla a+a*\nabla a+
               (\ell+a)*K+\ell*a*a\} ,
 \end{split}                                                       \tag{3}
\]
$*$ 指有限多个固定系数收缩，$F_c$ 交换 $\chi,\lambda$ 与 $a,d$。确实
$\operatorname{div}(\operatorname{sym}\nabla a)-\nabla\operatorname{div}a
=J\nabla C/2+K a$，另 $-KG/2$ 给 $\nabla K/2$。$X$ 与角联络的交换仅是 $\nabla\chi$；$XG^{-1}$ 是 $-2\chi^{ij}$。用散度相减而不取裸 Weyl 分量，使 (3) 中没有 $X\log q$ 或 $Y\log q$ 的导数。


### 2.2 一个可局部化的判据

10:31:54 UTC 附近发生上下文压缩，接 (3) 继续。令 $\omega\to\infty$，$P=\omega^{o(1)}$，常数或次幂上界都可随固定导数阶数变化。先给无渐近参数的估计。

**命题 1。** 取矩形 $0\le u\le U,0\le v\le V$，$0<r=r(u,v)$ 沿两个方向非增。假定常数 $C_0$ 使
\[
 \begin{split}
 &Q=q/r^2\le C_0,\quad
       X\log q,\ Y\log q\le C_0,\quad
       |\chi|+|\lambda|+r(|a|+|d|)\le C_0,\\
 & K=\operatorname{div}V_0+f_0,\qquad
                 r|V_0|+r^2|f_0|\le C_0 .                       \tag{4}
 \end{split}
\]
最后一条可在每张屏单独取，不求 $V_0,f_0$ 的任何导数界，允许以弱形式成立。例如局部正交架的角联络一形式有 $C_0/r$ 上界，或已知 $|K|\le C_0/r^2$，均可。对完整闭屏，无需其它条件。对带侧边的开片，假定存在光滑或分段光滑 $0\le\zeta\le1$，在所用片正，在侧边为零，满足
\[
 X\zeta,\ Y\zeta\le0,\qquad
        (X\zeta)(Y\zeta)\ge q|\nabla\zeta|^2,\qquad
        r|\nabla\zeta|\le C_0.                                    \tag{5}
\]
可先对闭包光滑的片使用，再作穷尽；面积项也要求侧边对 $X,Y$ 均无流入。闭屏取 $\zeta=1$。这里 $r$ 是角长度的标尺，非面积半径。$q$ 和 $r$ 均不需要统一正下界。

写 $\mathcal D=r\nabla$，$A=ra,D=rd,H=r^2 K,S=r^2 C,N_a=r^2 M_a,N_d=r^2 M_d,\ \beta=rb,\gamma=rc$。以下用 $\mathcal D^j$ 表示有序协变导，所有指标按 $G$ 收缩，范数下的逗号是平方和。为避免求非仿射系数的导数，置
\[
       T_j=q\mathcal D^j(\theta/q),\qquad
       \bar T_j=q\mathcal D^j(\mu/q).
\]
对 $m\ge0$、额外幂次 $e\ge0$，定义
\[
\begin{split}
 E_X(m,e)={}&1+\operatorname{Area}+\sum_{j=0}^m\int \zeta^{2(j+2+e)}
     \big(2|\mathcal D^j\beta|^2+Q|\mathcal D^j(H,S,N_d)|^2\\[-3pt]
 &\hspace{46mm} +|\mathcal D^j D|^2+|T_{j+1}|^2\big)\,dA_G\\
 &\quad +\sum_{j=0}^{m-1}\int\zeta^{2(j+3+e)}
                        |\mathcal D^j(H,S)|^2\,dA_G,               \tag{6}\\
 E_Y(m,e)={}&\text{交换 }(\beta,D,N_d,T)\leftrightarrow
                 (\gamma,A,N_a,\bar T)\text{ 后的同式}.
\end{split}
\]
注意 $E_X$ 是沿 $X$ 求导的密度，因而控制的是在 $u$ 固定时沿 $v$ 的积分。下面 $E=E_X+E_Y$。有
\[
 \begin{split}
 \partial_u E_X(m,0)+\partial_v E_Y(m,0)&\le C_m E(m,0),\\
 \partial_u E_X(m-1,1)&\le C_m(E_X(m-1,1)+E_Y(m,0)),\\
 \partial_v E_Y(m-1,1)&\le C_m(E_Y(m-1,1)+E_X(m,0)).              \tag{7}
 \end{split}
\]
后两式取 $m\ge1$。$C_m$ 只依赖 $m,C_0$。特别，若 $U+V=o(\log\omega)$，边值 $\sup_v E_X(m,0)(0,v)+\sup_u E_Y(m,0)(u,0)\le P$，则
\[
   \sup_u\int_0^V E_X(m,0)\,dv+
   \sup_v\int_0^U E_Y(m,0)\,du+\sup_{u,v}E(m-1,1)\le P.           \tag{8}
\]
对第一式乘 $\exp(-2C_m(u+v))$ 后在子矩形积分，再用后两式即可。这里只支出一次指数。额外幂次是为了在**逐屏**估计时把没相消的主项交给对向的高一阶通量。

### 2.3 屏上的乘积与 Hodge

固定 $u,v$。赋次数零给 $W=(\chi,\lambda,A,D)$，次数一给 $Z=(\beta,\gamma,H,S,N_a,N_d)$，每个 $\mathcal D$ 加一次。$W$ 有界，$Z$ 的每个分量都是若干 $\mathcal D$ 作用在有界张量的收缩加上有界张量。该表示对 $H$ 正是 (4)。记 $\rho=1$ 或 $Q$，则 $|\mathcal D\log\rho|\le C_0$。以下简单内插避免对屏幕几何的常数依赖。

固定 $p\ge1,L\ge p$ 为整数，令 $d\nu=\rho\zeta^{2L}dA_G$。任取若干上述张量的导数与收缩，总次数不超过 $p$，有
\[
 \|\text{乘积}\|_{L^2(d\nu)}
 \le C_{p,L}\big(1+\sqrt{\operatorname{Area}}
       +\|\mathcal D^p W,\mathcal D^{p-1} Z\|_{L^2(d\nu)}\big) .     \tag{9}
\]
只需右端列入实际用到的张量。证明取 $Z_i=\mathcal D^i W$ 或 $\mathcal D^{i-1} Z$，$1\le i\le p$，置 $x_i=\|Z_i\|_{2p/i,\nu}$，$x_0=C_0'$ 足够大。若 $i<p$，将一个导数移走，不交换导数顺序，得到
\[
 x_i^2\le C_{p,L}x_{i-1}\big(x_{i+1}+
                \|1+\zeta^{-1}\|_{2p,\nu} x_i\big).
\]
$i=1$ 把散度表示移导，余下零阶项已计。$L\ge p$ 确保系数范数至多 $C(1+\sqrt{\operatorname{Area}})^{1/p}$。按右端大括号的 $i/p$ 次方除 $x_i$，从任一最大内点向 $0$ 或 $p$ 递推（或用离散对数凸性）有统一上界。最后用 Hölder。该证法完全保留 $Q$ 的一次密度，不需 $Q^{-1}$。

为具体写 Hodge，记 $\|\cdot\|_{\rho,L}=\|\cdot\|_{2,\nu}$。$j\le n$ 时，令 $L=j+2+e$，有
\[
 \begin{split}
 \|\mathcal D^{j+1}(\chi,\lambda)\|_{1,L}
     +\|\mathcal D^{j+1}(A,D)\|_{Q,L}
                         \le C_{n,e}E(n,e)^{1/2}.                 \tag{10}
 \end{split}
\]
如下对 $j$ 递推。对一形式或对称无迹二阶张量 $F$，在 $\mathcal D^jF$ 的原张量指标取散旋或散度，二维主符号是椭圆的。分部积分一次并交换相邻两导，平方积分给出普通的 div-curl 恒等式，右端有权重导数乘 $\mathcal D^{j+1}F*\mathcal D^j F$ 和**带符号**的
$\int H*(\mathcal D^j F)^{\otimes2}d\nu$。例如在同向正交架中无迹分量为 $(x,y;y,-x)$，散度为 $(\nabla_1x+\nabla_2y,\nabla_1y-\nabla_2x)$，交叉项正是交换子。附加 $j$ 个协变指标仅在曲率收缩中添项。对曲率项先用 (4) 移导再作 Young，可吸收最高导并余 $C_{j,L}\|\mathcal D^j F\|_{\rho,L-1}^2$。故
\[
 \|\mathcal D^{j+1}F\|_{\rho,L}\le
 C_{j,L}\big(\|\mathcal D^j\mathcal H F\|_{\rho,L}
       +\|\mathcal D^j F\|_{\rho,L-1}
       +\sum_{i+k=j-1}\|\mathcal D^i H*\mathcal D^k F\|_{\rho,L}\big),       \tag{11}
\]
$\mathcal H$ 含 $r$ 因子。末和来自把散旋移到 $j$ 个导之内。其次数为 $j$，由 (9) 及 (6) 的不带 $Q$ 的 $H$ 阶层控制。具体 $\mathcal D^{j-1}H$ 对应幂次 $j+2+e$；少一个 $\zeta$ 将无法直接闭合。$A,D$ 的 $j$ 阶低项由 (6) 直接控制，$\chi,\lambda$ 由上一步 (10)，$j=0$ 用 (4)。又
\[
 T_{j+1}=\mathcal D^{j+1}\theta+
   \text{总次数至多 }j\text{ 的 }W\text{ 乘积},                    \tag{12}
\]
因一个导数落在 $1/q$ 就出现 $A+D$。故 (9) 和 (6) 给 $\mathcal D^{j+1}\theta$ 的界，$\mu$ 同理。无迹散度由 $\beta,\gamma$ 加一半迹梯度恢复；$A,D$ 的散旋为 $N_a+H,S$ 与 $N_d+H,-S$，用 $\rho=Q$。这证明 (10)。



### 2.4 能量证明

将 (3) 及 (2) 用上面的标尺改写，先省略 $X\log r,Y\log r$ 乘自身的项，得到
\[
\begin{array}{ll}
 X\beta=\frac Q2(\mathcal D H+J\mathcal D S)+F'_b,
 &Y\gamma=\frac Q2(\mathcal D H-J\mathcal D S)+F'_c,\\
 Y(H,S)=(\mathcal D\cdot\beta,\mathcal D\times\beta)+F'_1,
 &X(H,S)=(\mathcal D\cdot\gamma,-\mathcal D\times\gamma)+F'_2 .
\end{array}                                                       \tag{13}
\]
$F'_b,F'_c$ 中不带 $Q$ 的是 $\chi*\mathcal D\lambda+\lambda*\mathcal D\chi$；带 $Q$ 的余项次数至多一。$F'_1,F'_2,YN_a,XN_d$ 的右端次数亦至多一。$XD=\gamma+\theta A,\ YA=\beta+\mu D$。所有这些式子取 $\mathcal D^j$ 后，除显式主项、标尺导数外，次数均至多 $j+1$。这是因为

* 任意 $i\ge1$，$\mathcal D^i Q$ 是 $Q$ 乘次数至多 $i-1$ 的乘积。故 (13) 首行当至少一个导数打在 $Q$ 上时，总次数至多 $j+1$。
* $[X,\nabla]$ 只有 $\nabla\chi$ 作用于各张量指标；反复交换只出现 $\mathcal D^i\chi*\mathcal D^{j-i}(\cdot)$，$1\le i\le j$。当 $\mathcal D$ 与散旋交换又有 $\mathcal D^i H*\mathcal D^{j-1-i}(\cdot)$，次数至多 $j+1$，均在带 $Q$ 的能量配对中。
* 对 $T_{j+1}$，由 (1) 得
\[
 \begin{split}
 XT_{j+1}={}&(X\log q+(j+1)X\log r)T_{j+1}
                -q\mathcal D^{j+1}(|\chi|^2/q)\\
       &+\sum_{i=1}^{j}\mathcal D^i\chi*T_{j+1-i}.
 \end{split}                                                       \tag{14}
\]
乘积的 $j+1$ 次部分只含 $\chi$，余下部分次数至多 $j$。$\bar T$ 同理。$X\log q,Y\log q$ 因此始终只以能量上界所容许的符号出现。

取 $p=j+1,L=j+2$。对有 $Q$ 配对的项用 (9)、(10) 和 (6) 的 $Q$ 层。对其余项，次数 $j+1$ 只需 $\chi,\lambda,\beta,\gamma$，以及来自 $XD,YA$ 交换的至多 $j$ 阶 $A,D$。后者次数至多 $j$，故对该部分取 $p=j$，$j=0$ 直接用 (4)。不带 $Q$ 的 $(H,S)$ 层在 $j\le m-1$，取 $L=j+3$，其未交换主项需要 $\mathcal D^{j+1}(\beta,\gamma)$，恰好可用 (6) 的下一层。上述所有余项平方积分至多 $C_m E$。标尺导数的系数对带 $Q$ 的层为 $X\log q+2(j+1)X\log r$ 或 $Y$ 对应项，对其它层也都只需上界。对体积和张量内积求导用 (4)。

最后配对 (13) 首列的顶部项，得到屏上的散度
\[
  2Q\zeta^{2L}\mathcal D\cdot
       \big(H_j\beta_j-S_j J\beta_j\big),
\]
下标表示 $j$ 个有序导数，导数指标也相互收缩。$Q$ 导数项由 $A+D$ 控制。$\zeta$ 导数项由 $2|\beta_j|^2 X\zeta+Q|(H_j,S_j)|^2 Y\zeta$ 产生的好项和 (5) 吸收，另一列改符号并交换 $X,Y$，恰好用完另两项。于是得 (7) 第一式。

证明第二式，只对 $E_X(m-1,1)$ 求 $u$ 导数。所有余项按 $n=m-1,e=1$ 重用上证，有 $E_Y(m-1,1)\le E_Y(m,0)$。现在将 $X\mathcal D^j\beta$ 与 $X\mathcal D^j(H,S)$ 的主项直接估计，分别需要带 $Q$ 的 $\mathcal D^{j+1}(H,S)$ 和不带 $Q$ 的 $\mathcal D^{j+1}\gamma$，幂次同为 $j+3$，均在 $E_Y(m,0)$ 内。此处没有角分部积分。另一式同理。命题得证。

**一处重要的非对称性。** 初边 $u=0$ 上 $E_X$ 虽写有 $\beta$、$D$ 和 $T$，仅 $\beta$ 含沿该边自由给定的 $\lambda$ 的导数；$D$ 可由 $\nabla\log q-a$ 得到，$T$ 源于沿该边横向的迹演化。若两条初边实际都在低退化的已知区域，直接给 (6) 最简单。若需从一边很长且粗糙的旧自由资料开始，仍要另证初边条件，命题未隐含这一点。



### 2.5 曲率原函数可由零阶量产生

(4) 中独立的角曲率条件还可去掉。将 (2) 中散度展开后再组，恰有
\[
  YM_a+\mu M_a=\operatorname{div}(\mu\ell-2\lambda^\sharp a),
 \qquad
  XM_d+\theta M_d=\operatorname{div}(\theta\ell-2\chi^\sharp d).     \tag{15}
\]
此处乘积读作向量或相应一形式。以第一式为例，
$-2\lambda:\nabla a=-2\operatorname{div}(\lambda^\sharp a)+2(b+\nabla\mu)\cdot a$，
余 $\nabla\mu\cdot a+\mu K=\operatorname{div}(\mu a)-\mu M_a$。这也可用作 (2) 的更短验证。由此给出两种无需额外角信息的情形。

沿每条 $Y$ 线以起点为 $0$，记 $L(z,v)=\int_z^v|\lambda|\,dv'$，范数取该线实际值。在 $v=0$ 已有 (4) 的曲率表示时，若对每个终点
\[
 \frac{r(u,v)}{r(u,0)}e^{4L(0,v)}
   +\int_0^v \frac{r(u,v)}{r(u,z)}e^{4L(z,v)}|\lambda|(u,z)\,dz
                      \le C_1,                                    \tag{16}
\]
则全矩形的曲率表示以 $C(C_0,C_1)$ 自动成立。事实上在 $Y$ 流标上
$\partial_v(J M_a)=\partial_i[J(\mu\ell-2\lambda^\sharp a)^i]$。初值分解
$M_a=\operatorname{div}V+f$，给出
\[
 V(v)=\frac{J(0)}{J(v)}V(0)+
    J(v)^{-1}\int_0^v J(z)(\mu\ell-2\lambda^\sharp a)(z)\,dz,
 \quad f(v)=\frac{J(0)}{J(v)} f(0).
\]
体积比至多 $e^{\sqrt2 L(z,v)}$，向量长度之比至多 $e^{L(z,v)}$。由 (16) 得 $r|V|+r^2|f|\le C$，$K=\operatorname{div}(a-V)-f$。$X$ 方向完全对称。因而下列任一即可：
* 一个方向逐线总形变有界，例如 $\sup\int_0^v|\lambda|\,dv'\le C$。不需要先取整屏上确界。
* 一个方向标尺收缩快于形变，例如 $-X\log r\ge5|\chi|$。此时交换 (16) 的两方向，积分由指数的导数直接界住。

这些是**充分**条件。行列式恶化时可直接用长度比和逆体积比代替 (16) 的指数。另可由纯初边输入取得 $v=0$ 的曲率原函数，不必给出区域内任何角联络上界。



## 3. 从通量到真实目标帽，不需无限阶或求径向高导

### 3.1 以 $X$ 在线标定

令目标为 $v=V$，在该面从 $u=0$ 取 $X$ 流的角标 $y$。设 (8) 成立，$U+V=o(\log\omega)$，并用 (4) 中的常数，在初屏的角图有 $G^{\pm}$ 和所需有限角阶的 $P$ 界。由形变积分全程 $G^{\pm}$ 零阶至多 $P$。以下取固定 $N$，$m=4(N+6)$ 足够。对闭屏或 $\zeta\ge P^{-1}$ 的子域，来证两种恢复。

* 若入口中心没有任何角投影下界，则可要求已知两初边对每个固定 $m$ 都有 (8) 输入，且 $r^{\pm1}\le\omega^{C}$，角图给每个所用点半径 $r/P$ 的内球，球上 $\zeta\ge P^{-1}$。这时直接给每一所需中心恢复下述 (18)。
* 若有 R8-I §14.5 一类的角投影，则用上述固定 $m$ 即可。无需每点内球的统一界，只检验实际用到的盒。为恢复 $\log q$ 随 $u$ 的上确界，在 $v=0$ 假设 $\mathcal D^i(X\log q)$ 对 $1\le i\le N+3$ 以 $P$ 有界。**不要求** $X\log q$ 的负部有界。如果该边用只依 $u$ 的仿射重参数并另乘一初点常数，这些导数恰好全为零。

设 $u=u(w)$ 增，$u(0)=0,\ u(W)=U,\ f=du/dw>0$，$W\le P,\ \int_0^W f^2dw\le P$。目标面上沿 $X$ 选与实际初球配对归一的仿射长 $x$。记
\[
 \rho(w,y)=\partial_w x=f(w)q(u(w),V,y)/c(y),
 \quad R(w)=R_0e^{-w/2},\quad h(w)=H e^{-w},\quad
       Y'=(y-y_*)/R(w).                                          \tag{17}
\]
$c(y)>0$ 来自初球，$\log c$ 的正次角导要求有 $P$ 界。$R_0^{\pm1},H^{\pm1}\le P$，$R/r(u,V)\le P$，需要 $\rho/h$ 及倒数至多 $P$。本节 $Y'$ 只为区别光线场 $Y$；后面回到 R7-I 的 $Y$ 记号。要求中心的所用帽 $|Y'|<5$ 在目标域内且 $\zeta\ge P^{-1}$，从现在到较早 $w$ 时角标不动，仍在更早的帽内。令 $G_0$ 为该面在原 $y$ 标的矩阵，$\chi_0=G_0^{-1}\partial_wG_0/2$（固定 $y$）。结论为 $|Y'|<4$ 上
\[
 \sup_w\|(G_0,G_0^{-1},\rho/h,h/\rho)\|_{C^N_{Y'}}
       +\int_0^W\big(1+\|\chi_0\|_{C^N_{Y'}}\big)^2\,dw\le P.     \tag{18}
\]
固定阶版的结论在删去一个可任意次幂压小的角测度集后成立，精确量词见下。$G_0$ 与 $\chi_0$ 全程用初标矩阵，未把角尺度乘进物理度量。

### 3.2 不删中心的版本

在 (8) 上用 (9)–(10)，取 $m$ 任意大而先固定，得 $W=(\chi,\lambda,A,D)$ 各分量的 $\mathcal D^i W$ 在 $L^{2(m-1)/i}$ 中至多 $P$（$i\le m-1$，这里 $W$ 临时指张量组）。$\mathcal D^i\log q$ 用 $\mathcal D^{i-1}(A+D)$。取角球半径 $r/P$，对模长用 Kato 不等式及二维固定指数 $p>2$ 的内点 Sobolev，可取 $p=2(m-1)/(i+1)$。度量与坐标可比，故目标点有
\[
          |\mathcal D^i W|\le P(1+r^{-(i+1)/(m-1)}).
\]
对每个固定 $i$ 先取 $\log_\omega^+$ 上极限再让 $m$ 趋无穷，上界为零。这就给全部所需的点态 $P$。坐标恢复见 3.4。该版本不求任何 $\kappa_X=X\log q$ 的初边角导。

### 3.3 固定阶版的角平均

给定 (8) 的固定 $m$，令 $p_i=2(m-1)/i$。以下 $i\le N+3$，对 $\mathcal D^i\chi,\mathcal D^i\lambda$ 仍有 $L^{p_i}$ 界 $P$。所有估计可限制于 $\zeta\ge P^{-1}$，该域沿 $X,Y$ 向过去不离开；体积比至多 $P$，含纵向积分的常数至多 $P$。

要点是用交叉零方程恢复 **$\log q$ 的角导上确界**。由 R4-I (12) 交换方向，
\[
          Y\kappa_X=Q(H+2A\cdot D-|A|^2)+\theta\mu-\chi:\lambda. \tag{19}
\]
每项右端取 $i$ 阶 $\mathcal D$，用 (9) 可得 $L^{p_{i+1}}$ 界 $P$。这里宁可留出两阶，用不带 $Q$ 的 $H$，$\mathcal D^j Q$ 的展开保留有界 $Q$。沿 $Y$ 积分得
\[
                \|\mathcal D^i\kappa_X\|_{p_{i+1}}\le P
                  \qquad(1\le i\le N+3).                         \tag{20}
\]
具体 $Y$ 与一阶标量导数交换恰为零，除 $iY\log r$ 有利项，$i$ 阶时只多出
$\sum_{l=1}^{i-1}\mathcal D^l\lambda*\mathcal D^{i-l}\kappa_X$，
指数 $p_l,p_{i-l+1}$ 正好配成 $p_{i+1}$。按 $i$ 递推，零阶 $\kappa_X$ 从不出现。**没有**在 Gronwall 指数中放进任何高阶 $P$。

在目标 $v=V$ 上直接沿 $X$ 对 $\mathcal D^i\log q$ 积分，源为 $\mathcal D^i\kappa_X$ 加相同交换项，初面 $u=0$ 的纯角阶用 (6) 和 $A+D$ 即可。张量模长变化和非增 $r$ 的费用与上述相同。因而
\[
 \left\|\sup_{w:\,\zeta\ge P^{-1}}|\mathcal D^i\log q|
       \right\|_{L^{p_{i+1}}(dy)}\le P.                           \tag{21}
\]
具体先把张量沿 $X$ 拉到初标，取模上确界后由初值加各源的绝对积分乘 $P$ 控制，最后用 Minkowski。不同角片只在其各自存在的前缀上取上确界。

取 (21) 的四次方函数之和，记 $M(y)$。另令
$B(w,y)=1+\sum_{i\le N+2}|\mathcal D^i\chi|^4$，仅在真实内域取值，别处置零。将二维 Hardy–Littlewood 极大算子记为 $\mathscr M_y$，则
\[
 \int\left(\mathscr M_y M
       +\int_0^W f(w)^2\mathscr M_y B(w,\cdot)\,dw\right)dy
                      \le P.                                     \tag{22}
\]
这里可在略大初图上延零再限回有限面积图，用 $L^{3/2}$ 强型即可，因为 $p_{N+4}\ge8$。故删去角测度至多 $\varepsilon$ 的初标后，所有余下中心的括号至多 $P/\varepsilon$，其中任取 $\varepsilon^{-1}\le P'$ 仍为次幂。若另有图时和有限个分支，在其常数、总量同为 $P$ 或已有相应积分界时先作 Fubini。只要接收者投影的拉回代价至多 $P$，可先按这个代价选择 $\varepsilon$ 使所删相量为 $o(1)$。**不**对每一初标单独选择一张不同桥再用 (22)，必须是同一张桥给一族中心，或在桥的参数上有可用的投影估计。

在 $y_*+R(w)B_5$ 作二维 $W^{1,4}$ 内点嵌入，使用模长的 Kato 不等式，得
\[
 \sup_{w,\,|Y'|<4.5}|\mathcal D^i\log q|\le P,\quad
 \int_0^W f^2\sup_{|Y'|<4.5}|\mathcal D^i\chi|^2\,dw\le P,
       \qquad i\le N+1
\]
（第一式 $i\ge1$）。这是因为缩放后的归一积分恰由 (22) 中的极大函数控制，导数费用 $R/r\le P$。此处没有 $r^{-1}$ 的无条件面积损失。

### 3.4 从内禀回初标

$\partial_w G_0=2f\chi$（$\chi$ 降指标），$\partial_w\Gamma_0$ 是 $f\nabla\chi$ 的固定线性组合，指标按 $G_0$ 升降。归一角导作用在角坐标联络上采用 $R^{l+1}\partial_y^l\Gamma_0$。从 $l=0$ 起递推：$R^{l+1}\partial_y^l(f\nabla\chi)$ 在 $L^2_wL^\infty_{Y'}$ 有 $P$ 界，因为化协变为普通导仅求到 $l-1$ 阶联络，且 $R/r\le P$。沿固定 $y$ 积分，$R$ 非增，早期所需点始终在原较大帽中，故上式联络各阶有 $P$ 界。$\partial_y G_0=\Gamma_0*G_0$ 恢复 (18) 的矩阵项，$f\chi$ 恢复混合项，$\log q$ 用 (17) 恢复 $\rho/h$ 的纯角项。**从未按 $x$ 切片去求复合后的高阶角导。** 这正是要改下一节标定的原因。



## 4. 光学标出的长边与同一份短仿射实验

### 4.1 一般 $\rho(w,y)$ 的精确体系

原 R7-I (1) 取 $x=H(1-e^{-w})$，从而 $\partial_w x=h$。这里**不作**这个同一化，只取 (17) 的比例和 (18)。$y$ 是实际初球角标，$w=0$ 为其截面。$K_x$ 是沿前沿按原球归一的仿射向量。自前沿各 $w$ 截面沿另一零法向发出短仿射 $t$，配对 $-g(K_x,\partial_t)=s$。于是 $w,t,y$ 图中的度量为
\[
 g=-2q\,dw(dt+T_b\,dw)+G(dy-Bdw)^2,\quad
         q=s\rho(w,y),\qquad k=\partial_w+B\partial_y-T_b\partial_t.
\]
从此处起 $q$ 为该新度量系数；旧双零区已只通过 (18) 使用。$K_x=k/\rho$ 是前沿以外的定义，不要求在带内仍仿射。记 $L=\partial_t$。用原 $y$ 角基，未重标的扭量记为 $a^p,d^p$。直接从 Koszul 公式有
\[
\begin{split}
 &\nabla_i k=\chi_i{}^j\partial_j+a^p_i k,\qquad
       \nabla_iL=\lambda_i{}^j\partial_j+d^p_i L,\\
 &\nabla_L k=q(d^p)^\sharp,\qquad
       \nabla_k L=q(a^p)^\sharp+(T_b)_t L,\qquad
       \nabla_k k=(k\log q-(T_b)_t)k+q\nabla T_b .
\end{split}                                                       \tag{23}
\]
在 $t=0$，$B=T_b=(T_b)_t=0$，最后等式用 $k=\rho K_x$ 与 $\partial_w x=\rho$。于 $w=0$ 发出的 $L$ 是原归一外零向的 $s$ 倍，故在所有这样的不同 $w$ 标定上，**初球的短自由脉冲与短参数完全相同**。

沿用 R7-I (3) 重标 $Y=(y-y_*)/R,\ a=Ra^p,\ d=Rd^p,\ \ell=\nabla_Y\log\rho=a+d,\ b=B/R,\ \delta=s\rho/R^2,\ K=R^2 K_G$；$G,\chi,\lambda$ 仍为初标矩阵，其他未变记号同 R7-I。$\delta$ 不依 $t$，$\delta/s,s/\delta$ 纯角阶均有 $P$ 界。用 (23) 求真空方程，R7-I (4)–(5) 改为
\[
\begin{split}
 G_t&=2G\lambda,\qquad b_t=\delta(d-a)^\sharp,\quad
 a_t=\operatorname{div}\tau-\tfrac12\nabla\mu+\mu d,\quad
 \mu_t=-|\lambda|^2,\\
 \theta_t&=\delta(\operatorname{div}d+|d|^2-K)-\mu\theta,\qquad
 D_t\sigma=\delta\,{\rm tf}(\nabla d+d^2)-\tfrac12(\mu\sigma+\theta\tau),\\
 (T_b)_{tt}&=-\delta K-\theta\mu+\chi:\lambda
                              -\delta(2a\cdot d-|d|^2),\\
 \partial_t(\operatorname{div}a-K)&=-\mu(\operatorname{div}a-K)
 -2\lambda:\nabla a-2a\cdot a_t+2\mu a\cdot d\\
       &\hspace{26mm} +(\ell-2a)\cdot\nabla\mu+\mu\operatorname{div}\ell .
\end{split}                                                       \tag{24}
\]
例如 $g(R(k,L)L,k)=q(T_b)_{tt}+q^2(2a^p\cdot d^p-|d^p|^2)$ 与 Gauss 方程给第三行；最后一式把 (15) 的短向散度展开，并代 $\operatorname{div}\lambda=a_t-\mu d+\nabla\mu$，故仍不需求 $\nabla\lambda$ 的最高导。R7-I (6) **原式保持**，只需把 $\delta$ 作变系数。其原因是求 $k\lambda$ 时用 $\nabla_k L$ 而非 $\nabla_k k$，自系数仍为 $(T_b)_t$。此处不含 $\partial_w\rho$。

前沿初扭量用 $d_0$ 恢复。令 $\mathcal L=\partial_w+Y\cdot\partial_Y/2$，$C_0=\operatorname{div}\chi_0-\nabla\theta_0$。则
\[
 \mathcal L(J_0 d_0)=-J_0 d_0/2+J_0(C_0+\theta_0\ell),\qquad
 a_0=\ell-d_0,\qquad
 \mathcal L(J_0\mu_0)=\delta J_0(\operatorname{div}a_0+|a_0|^2-K_0).
                                                                    \tag{25}
\]
第一式是前沿 $k d^p=\operatorname{div}\chi_0-\nabla\theta_0+\theta_0 a^p$ 的重标，或用 $\operatorname{Ric}(k,\partial_i)=0$。$d_0$ 的初球值由短向初法向给定。如此先解 $d_0$，避免在 $a_0$ 方程求 $\partial_w\ell$。由 (18) 和角导交换好项 $+j/2$ 可沿固定原角标积分得 $a_0,d_0\le P,\ \mu_0\le Ps$，含一切所需角导。短初 jets 依 R7-I §2.1 和 (24) 递推，$\ell$ 已知且 $t$ 导为零。角阶数留足余量即可，取 $N=2000$ 及 R8-I §2 的 $m=100$。

### 4.2 对最高阶修正逐项核对

用 R8-I §§2–3 的混合版。仍令 $A=a-a_0$，短约束的差源多一项 $\mu\ell$，在最高阶只需 $\mu,\ell$ 的普通 $m$ 阶。$b_t$、$D_t\sigma,\theta_t,(T_b)_{tt}$、$\operatorname{div}a-K$ 的变化均为 $\ell,\partial_Y\ell$ 与已有低因子的乘积，唯一新增含未知导数的 $\ell\cdot\nabla\mu$ 由原 $M$ 项支付，$\partial_Y\ell$ 至 $m$ 阶完全已知。提取 R8-I (11) 的最高 $\partial_i A$ 后，在 $t$ 中分部不会求 $\ell$ 或 $\delta$ 的长导。$b_t/\delta$ 在 $t=0$ 可以是 $P$ 量，原来就有此项。以下三处需单独说清。

1. 在 R8-I 引理 1 的纯短消去中，按 $\widetilde P^i=\delta P^i$ 交换整个主符号。$\widetilde P(p)D(p)=c\,{\rm Id}$，$c=\delta G^{-1}(p,p)/2$。一次切向交换产生的系数改为 $X_i(\widetilde P(p))-(p_i)_t\widetilde P(p)$，**包括** $(X_i\delta)P(p)$。代 $A_l=B_0^*-D(p)u_l$，由 $R_i=-X_i c+c(p_i)_t$，第一行仍只余 $-\widetilde P(p)\rho_i u_l$，$\rho_i=X_i(D(p))$；第二行未变。原修正 $\mathcal B_i=B_i+\rho_i u_{l-1}$ 同时消去两项。高阶分配中击中 $\delta$ 的纯角导均有 $P\delta$ 界。
2. 低阶光学方程 $kz=z_t c$ 微分至所需 $t,Y$ 阶只增加 $\partial^j\delta$ 乘两个倾斜因子或其导数，原连续性估计不变。新解中 $\Xi$ 的标架只取长边平移，$\rho$ 在前沿 $e_0$ 的导数中不出现。引理的高阶能量对 $u$ 的 $k$ 方程用平内积，对短约束才乘 $\delta J_0G^{-1}$，故长向分部**不对 $\delta$ 求导**。
3. R8-I (7) 的 $\delta\|\mathcal B_\alpha\|^2$ 读作 $\|\sqrt\delta\,\mathcal B_\alpha\|^2$。在乘积估计中 $\sqrt\delta$ 和 $\sqrt s$ 互换至多付 $P$。R8-I (10) 的 $\delta\partial_i V^i$ 在角分部时多出 $\partial_i\delta$，由 $P\delta$ 支付；若先把 $\delta/s$ 并入核，也只产生同样的余项。R7-I §2.4 角符号处理用 $t$ 分部，仍无长导。其余有主项配对的地方只需 $\partial_i\delta/\delta$。原 (7) 的左侧正项下界至多损 $P$，而小量 $\sqrt s$ 或 $s^{.75}$ 在此使用的固定幂余量版均吸收它。

因此 R8-I §§2–3 的存在、差估计和共同前缀在 (18) 下仍成立。共同前缀的几何识别只用入射面为实际首达且所用帽严格割前。若改用 R8-I §14.3 的初球仿射倾斜，需先照该处调短面脉冲轮廓并检验适配后的 (18)，不能由旧倾斜前的纯角界直接代用。



### 4.3 观察者与实际成本

用 R7-I §5 的 $T^{-2}g$ 版本，$T$ 为初球尺度，入口余量
\[
       h(W)\ge(PT\omega)^{-1},\qquad
       x(W,y_*)-x(w_*,y_*)\ge s^{1/2}/\omega^2 .
\]
入口中心 $w=w_*,y=y_*$，角动量 $P$，$\mathfrak h(0)=\omega$。设
\[
 V=\alpha K_x+\zeta L+Z,\quad \alpha=\rho w_\tau,\quad
 p=GZ,\quad\mathfrak h=s\zeta=s(t_\tau+T_b w_\tau).
\]
这里 $K_x$ 为向量场，不再取 $x$ 为坐标。由 (23)
\[
 \nabla_{K_x}K_x=-\frac{(T_b)_t}{\rho}K_x
                             +\frac{s}{\rho}\nabla T_b,\quad
 \nabla_i K_x=\chi_i{}^j\partial_j/\rho-d^p_i K_x,\quad
 \nabla_L K_x=s(d^p)^\sharp .
\]
所以
\[
 \begin{split}
 2\alpha\mathfrak h&=1+|Z|^2,\quad
 p_\tau=\tfrac12\partial_y g(V,V),\\
 (\log\mathfrak h)_\tau&=-\alpha(T_b)_t/\rho-2d^p(Z)
       -\frac{G(\chi Z,Z)+\alpha s\,\partial_yT_b(Z)}
                    {\mathfrak h\rho}.
 \end{split}                                                       \tag{26}
\]
即使 $\partial_w\log\rho$ 不受控也已消去。在 $p_\tau$ 式按坐标速度固定求角导，新增项为 $-\alpha\mathfrak h\,\partial_y\log\rho$；继续求二阶时新增的最大项由
$P[R^{-2}+s^2\varphi/(h R^2\omega^2)]$ 控制。这里 $\varphi=1+\|\chi_0\|_{C^N_Y}$。其余项因 $R^2/h$、$\rho/h$ 及倒数至多 $P$ 与 R7-I §5 同阶。

在 $\mathfrak h/\omega\in[1/2,2]$、$p$ 尚未变一个单位且未出帽时，
$dx(w,y_*)/d\tau=\rho(w,y_*)w_\tau\le P/\omega$。于是中心余量足够，且
$\Delta w\le PTs/\omega,\ |\Delta Y|\le Ps\sqrt{T/\omega}$。对
$\mathfrak e=1/R+\varphi/(h\omega)+s^2\varphi/(hR\omega^2)$，
用 $d\tau\le P\omega h\,dw$ 得 $\|\mathfrak e\|_2\le P\sqrt T$。由 (26)、$T_b w_\tau=O(Ps\mathfrak e)$，三项连续性假设均改进，$|t-\omega\tau/s|\le P\sqrt{Ts/\omega}$。沿固定 $y$ 用 (24)、原长方程和 $k\mu=(T_b)_t\mu+\delta(\operatorname{div}a+|a|^2-K)-\theta\mu$，得
\[
    |\partial_w G|\le P\varphi,\qquad
    |\partial_w(G\lambda)|\le Ps\varphi.
\]
这两个偏导在固定 $t,y$ 求；$b,T_b$ 漂移已算入右端。于是 R7-I (21) 在 $P\sqrt{Ts/\omega}$ 的精度成立。

最后角二阶变分的矩阵
\[
     M=\zeta G\lambda+\alpha G\chi/\rho-\Gamma p
\]
仍满足 R7-I (22)（$L^2_\tau$ 误差 $P\sqrt T$）。事实上角一阶系数仅用 $B$、$G$，$\mathfrak h^{-1}|g(\partial_A,\nabla_VK_x)|$ 由 (26) 前的联络式给出，角二阶系数由前述 $R^{-2}$ 等控制。R7-I 的法标架分部不使用 $K_x$ 的坐标性。于是两实验若都保有固定的物理潮汐原函数预算，则对参考短曲线上的 $D_C=\Delta(G\lambda)$ 仍有
\[
           \|D_C-c_*\|_{L^2(0,1)}
            \le Ps\|D_C\|_{L^2(0,1)}+P\sqrt{Ts/\omega},           \tag{27}
\]
$c_*$ 为任意待定的常矩阵之一。与共同空白锚段和主峰差下界相较，$A\sqrt{\omega/(Ts)}$ 有固定幂余量时矛盾。**没有另换观察者或对两份资料分选入口。**

### 4.4 条件性原 $X$ 结论

因此 R8-I §§12–14 的固定幂余量结论中，原 (53) 或 (39) 的高角阶输入可改为 §§2–3 的**原发展低阶桥条件加两初边的已知纯角通量**。要逐标签且不收缩相量取 §3.2，要只用有限纯角阶并有共同投影则取 §3.3，余量和频率仍取上述条件。对固定正相量的 $X$ 内密度实验可直接用 R7-I 命题 A 的选脉冲和连续点步骤。对逐线贪心的“几乎每条好线无穷子列”结论，如用 §3.3 删角标，须使各批删去的拉回相量**可和**，例如批号 $i$ 满足 $i^2\le P$，投影代价先按 $P$ 计，再取 $\varepsilon_i\ll i^{-2}/P$ 即可。不满足时只对未删的好子列下结论。此处不把固定阶大 $O$ 的紧前缀极限自动列入原 $X$，两种树仍依 R8-I 的区别。



## 5. 再去掉零阶形算子的上确界。允许平方可积尖峰

10:39 UTC。若直接按形算子上确界重标 $u,v$，会在 $\kappa_X,\kappa_Y$ 中引进原函数包络的导数，窄尖峰时无法支付。以下把同向输运的量与两向交换的量分开，避免这个代价。

**命题 2。** (4) 保留 $Q,A,D$ 及曲率原函数（可用 (16)），把 $\chi,\lambda,\kappa_X,\kappa_Y$ 的点态条件替换为
\[
 |\chi|\le F(u),\quad |\lambda|\le L(v),\quad F,L\ge1,\qquad
 \kappa_X\le k_1(u),\quad \kappa_Y\le k_2(v),\qquad k_i\ge0, 
 \quad
 I=\int_0^U(F^2+k_1)du+\int_0^V(L^2+k_2)dv=o(\log\omega).
                                                                    \tag{28}
\]
这里 $F,L$ 只须可测，允许任意陡尖峰。沿用 (6) 中 $e=0$ 的全部量，
* $P_X^2$ 收 $2|\mathcal D^j\beta|^2$ 和 $Q|\mathcal D^j(H,S,N_d)|^2$ 各层积分；
* $Z_X^2=E_X-P_X^2$ 收面积、常数、$D,T$ 和不带 $Q$ 的低一层 $H,S$；
* $P_Y^2,Z_Y^2$ 同理，$Z^2=Z_X^2+Z_Y^2$。

初边只需
\[
 \sup_v Z_X^2(0,v)+\int_0^V P_X^2(0,v)\,dv+
 \sup_u Z_Y^2(u,0)+\int_0^U P_Y^2(u,0)\,du\le P.                 \tag{29}
\]
则在全域
\[
 \sup_{u,v}Z^2+\sup_u\int_0^V P_X^2\,dv+
                       \sup_v\int_0^U P_Y^2\,du\le P .            \tag{30}
\]
若需 §3 的恢复，另取目标面 $v=V$ 上 $\int_0^W f^2 F(u(w))^2dw\le P$，及 $v=0$ 上 $\|\mathcal D^i\kappa_X\|_{p_{i+1}}\le PF(u)$，$1\le i\le N+3$（逐中心无限固定阶版可按需取高阶）。(18) 与 §4 仍成立，恢复细节见 5.3。

### 5.1 次数估计的方向性

以下常数只依赖 (4) 剩余常数及阶数，用 $B=P_X,\ C=P_Y$ 暂记两通量的平方根，$L$ 表 (28) 的函数，角权幂次改写 $l$。有对 $j\le m,\ l=j+2$ 的替代 (10)
\[
 \begin{split}
 \|\mathcal D^{j+1}\theta\|_{1,l}
       &\lesssim F Z,\qquad
 \|\mathcal D^{j+1}\chi\|_{1,l}\lesssim C+F Z,\\
 \|\mathcal D^{j+1}\mu\|_{1,l}
       &\lesssim L Z,\qquad
 \|\mathcal D^{j+1}\lambda\|_{1,l}\lesssim B+L Z,\\
 \|\mathcal D^{j+1} A\|_{Q,l}
       &\lesssim C+Z,\qquad \|\mathcal D^{j+1}D\|_{Q,l}\lesssim B+Z .
 \end{split}                                                       \tag{31}
\]
证明在一张屏上把 $\theta,\chi,\gamma$ 同除以常数 $F$，把 $\mu,\lambda,\beta$ 同除以 $L$。规范迹公式 (12) 对 $\theta/F$ 只涉及自身和 $A,D$，递推后其最高界为 $Z$，**没有** $B$ 或 $C$。Hodge (11) 对 $\chi/F$ 使用 (9) 及 $\mathcal D^{j-1}H$ 的 $Z$ 界，右边至多 $Z+C/F$，另一方向同理。$A,D$ 各自只需本身散旋。相同的做法给出一般乘积估计。若含 $i$ 个 $\theta,\chi,\gamma$ 族和 $h$ 个 $\mu,\lambda,\beta$ 族因子，先提出 $F^i L^h$，再按 (9) 使用每个归一化因子的最高界之**和**。总次数 $j+1$ 时，只要最高度的量全有界，即可按此估，低次数时可按实际次数取 $p$。

置 $a_1=F^2+k_1,\ a_2=L^2+k_2$。声称
\[
 \begin{split}
   \partial_u Z_X^2&\lesssim a_1 Z^2+C^2,\qquad
   \partial_v Z_Y^2\lesssim a_2 Z^2+B^2,\\
   \partial_u B^2+\partial_v C^2
              &\lesssim a_1 B^2+a_2 C^2+(a_1+a_2) Z^2.          \tag{32}
 \end{split}
\]
检查第一行。$T$ 方程最高乘积为两份 $\chi$，由 (31) 至多 $F C+F^2 Z$；较低部分及交换项也至多此数。与 $Z_X$ 配对后 $(FC)Z_X$ 用 $C^2+F^2 Z^2$。$D$ 方程至多 $C+F Z$，包括 $\mathcal D^i\chi*\mathcal D^{j-i}D$ 的低一阶情形。$H,S$ 的不带 $Q$ 层主项给 $C$，余项只含一个 $\chi$ 族因子，用 (31) 同样至多 $C+F Z$。另一方向对称。

第二行仍按 (13) 消主项。对 $X\beta$ 经 $\mathcal D^j$ 后所有不带 $Q$ 的乘积是两族各一个，包括 $[\mathcal D^j,X]\beta$；故至多
\[
                    F B+L C+F L Z .
\]
带 $Q$ 的余项只含 $A,D,H,S$ 及其导数，至多 $B+C+Z$。$X(H,S,N_d)$ 带 $Q$ 的余项和主项交换误差，至多 $F(B+C+Z)+C$。确实 $XN_d$ 中 $\theta\,\mathcal D A$ 或 $\chi*\mathcal D D$ 用归一化的估计，$\mathcal D\theta*A$、$\gamma*D$ 同理；$XH$ 散度交换来自 $H*\gamma$。$Q$ 的变系数已在 §2.4 核过，$X\log q$ 只贡献 $k_1 B^2$。因此同 $B$ 配对用
$FLZ B\le(F^2 B^2+L^2 Z^2)/2$ 等即可。另一方向同理。特别不能把 $Z_X$ 诸项随意换成 $B$，否则会留下 $L(v)B^2$ 这类无法按 $u$ 积分的项。

### 5.2 小矩形拼接

将 $u,v$ 轴分别依 $a_1du,a_2dv$ 分成质量至多 $\eta_m$ 的段，$\eta_m$ 充分小。在每一格以 $\mathcal Z$ 记 $Z^2$ 的上确界，$\mathcal E$ 记两个通量积分上确界之和，初边对应量为 $\mathcal Z_0,\mathcal E_0$，只取各自流入者。由 (32)
\[
 \mathcal Z\lesssim\mathcal Z_0+\eta_m\mathcal Z+\mathcal E,\qquad
 \mathcal E\lesssim\mathcal E_0+\eta_m\mathcal E+\eta_m^2\mathcal Z.
\]
第二式用 $a_i\ge1$ 也控制区间长度。吸收后每格只花固定 $C_m$。依两个格号之和递推，最深仅 $O_m(1+I)$，而非两轴格数的乘积。一次边界可取两前格的最大值乘二，故最终代价至多 $\exp(C_m(1+I))$，合并整条通量只多线性段数。由 (28) 得 (30)。



### 5.3 目标帽恢复与 (28) 的重标例

先明确 §5 命题 2 后一句的 $w$ 参数。取 $f=du/dw\le P$，这在下例中自动成立。若不设该上界，除前述 $f F$ 条件外还要 $\int f^2 P_Y(u(w),0)^2dw\le P$ 或下面的相应初始形算子条件。仅 $\int f^2 F^2dw\le P$ 尚未控制初边上没有 $F$ 权的高角通量。$F,L$ 可任意选取，若在 $F$ 中预先列入 $P_Y(u,0)/P_1$，其中 $P_1$ 是由 (29) 选的足够大次幂，(28) 仍成立，后一附带项即由 $fF$ 条件给出。

由于 (30)，$A,D$ 到 $m$ 阶在内域逐屏 $L^2$ 至多 $P$。$\chi$ 到 $m+1$ 阶由 (31) 逐屏至多 $P(C+F)$，$\lambda$ 同理 $P(B+L)$。$f\le P$ 时在目标面取 $J_\chi(u)=C(u,V)+F(u)$，可知 $\int f^2 J_\chi^2\,dw\le P$。在 §3.2 的每个固定阶 $m$ 上把 $\chi$ 除以该 $J_\chi$ 再用 (9)，可得
\[
   \int_0^W f^2 \sup_{|Y'|<4.5}|\mathcal D^i\chi|^2dw
            \le P\,\sup_{w}(1+r^{-2(i+1)/(m-1)}) .
\]
对左边直接取 $\log_\omega^+$ 上极限再放大 $m$ 即可，毋须先在所有 $m$ 同时选一个 $J_\chi$。$\log q$ 仍由 $A+D$ 恢复。该逐中心版**不需**初边 $\kappa_X$ 导数条件。

固定阶平均版证明 (21) 时，(19) 的源取 $i$ 个角导，$L^{p_{i+1}}$ 代价由 (31) 和归一化乘积估计至多
$P(FL+FB+LC)$。交换项中 $\|\mathcal D^l\lambda\|_{p_l}\le P(B+L)$，其 $v$ 积分在每个 $u$ 至多 $P$。由 (20) 的同一递推得
\[
 \sup_{v}\|\mathcal D^i\kappa_X(u,v)\|_{p_{i+1}}
        \le P\left(F(u)+\int_0^V L(v)C(u,v)\,dv\right).
\]
只需该式在 $u$ 上的积分，右端由 (30)、Cauchy 至多 $P$。再沿目标面 $X$ 积分，$\int_0^U\|\mathcal D^l\chi\|_{p_l}du\le P$，故 (21) 照旧。取 (22) 中的角函数由 $\chi/J_\chi$ 代 $\chi$，同时将 $f^2$ 改成 $f^2 J_\chi^2$，极大算子论证不变。初边 $\mathcal D^i\kappa_X$ 的假设实际只需这些范数沿 $u$ 积分至多 $P$。

若 $f$ 无上确界而有上述初始条件，对 $j\le m$ 用 (1) 的 $Y\chi$ 求 $\mathcal D^j$，注意 $\mathcal D^{j+1}D$ 只需 $B+Z$ 的 $Q$ 层。令
$K_j(u,v)=\|\mathcal D^j\chi\|_{1,j+2}$，按 (9) 同时对 $\chi/F,\lambda/L$ 作乘积估计，得
\[
       \partial_v K_j\lesssim L K_j+F B+FLZ .
\]
具体 $Y$ 与角导交换时 $\mathcal D^i\lambda*\mathcal D^{j-i}\chi$ 只需两者 $j$ 阶，后者保留 $K_j$ 本身，**不**用 (31) 换成 $C$。$Y\log r,Y\zeta$ 均有利。由 (28) 得 $\sup_v K_j\le P(K_j(u,0)+F)$。故可取
$J_\chi=F+\sum_{j\le m}K_j(u,0)$，只要求 $\int f^2 J_\chi^2dw\le P$。此即上面提及的初始形算子条件。

**例。** 原双零长标为 $w$，宽度 $W\asymp\log\omega$，另一方向 $z$ 宽度常数。若
\[
 \int \sup|\chi_w|^2dw=o(W),\qquad
 \int\sup|\lambda_z|^2dz=o(W),\qquad
 \int\sup(\kappa_w)_+dw+\int\sup(\kappa_z)_+dz=o(W)
\]
（上确界包含另一光向和屏），取 $\epsilon\downarrow0$ 充分慢，$u=\epsilon w,\ v=z/\epsilon$。$q,r$ 均未变，$f=\epsilon$。两方向形变平方积分变为旧量分别除以、乘以 $\epsilon$，长度为 $\epsilon W,O(1/\epsilon)$，正非仿射费用不变，故 (28) 成立。若 $\int|\lambda_z|dz$ 沿各线一致有界，(16) 也自动可用。$q\asymp e^{-w}$、$r\asymp e^{-w/2}$ 时，(17) 所需尺度恰与此相容。例中没有先设 $\chi_w$ 的整帽逐点界。



## 6. 在光学因子足够小的长尾上，只留两种形变和非仿射系数的正部

10:48 UTC。还能不用 (4) 的扭量和曲率原函数。这里先取**完整闭屏**。关键是把扭量算作一阶、屏曲率算作二阶，另随同输运这两种量的临界幂积分。这样无 $q$ 的所有项可以无条件用齐次估计。再用很小的 $q$ 支付多出一阶的少数项。结果给普通角导，连 $r^{-1}$ 损失也没有。

### 6.1 判据

用 (1)–(3)，取 $r=1,\ R_q=\sqrt q$。下面 $p\ge6$ 为固定**偶数**，角阶 $m=p-1$，$T_p=q\nabla^p(\theta/q)$。取
\[
\begin{split}
 Z_X^2={}&1+\operatorname{Area}+\|T_p,\nabla^{p-1}d,
                  \nabla^{p-2}(K,C)\|_2^2
           +\|d\|_{2p}^{2p}+\|(K,C)\|_p^p,\\
 B^2={}&2\|\nabla^{p-1}b\|_2^2+
             \|R_q\nabla^{p-1}(K,C,M_d)\|_2^2,\\
 Z_Y^2,\ E_c^2={}&\text{同式交换 } T\leftrightarrow\bar T,\
          d\leftrightarrow a,\ b\leftrightarrow c,\ M_d\leftrightarrow M_a .
\end{split}                                                       \tag{33}
\]
$C$ 仍指 $\operatorname{curl}a$，故将 (32) 中 $P_Y$ 改记 $E_c$。$Z^2=Z_X^2+Z_Y^2$。以 $\mathcal A\ge 1$ 界住 (29) 左端（改用本节变量），$\mathcal S\ge1$ 界住初屏 $S_{0,0}$ 上标量 $W^{1,4}\to L^\infty$ 和 $W^{1,2}\to L^4$ 的常数。仍用 (28)，在每个子矩形记
\[
                  I(u,v)=\int_0^u a_1+\int_0^v a_2 .
\]

**命题 3。** 存在只依赖 $p$ 的 $C_p$，若
\[
     \sup_{S_{u,v}} R_q\,
       (2\mathcal S\mathcal A)^{C_p}
             \exp(C_p(1+I(u,v)))\le1
                   \quad\text{对所有 }u,v,                        \tag{34}
\]
则在该矩形上每个子矩形均有
\[
  \sup Z^2+\sup_{u'}\int_0^v B^2(u',z)\,dz+
             \sup_{v'}\int_0^u E_c^2(z,v')\,dz
       \le \mathcal A\exp(C_p'(1+I(u,v))).                         \tag{35}
\]
既不假设扭量和 $\nabla\log q$ 的点态界，也不假设片内任何角导或曲率上界。$q$ 只需 (34) 的上界及 (28) 的非仿射正部。两种极端曲率均可很大。若 $\mathcal A,\mathcal S\le P,\ I(U,V)=o(\log\omega)$，则取 $p$ 稍大于目标角阶即得 §3 对每个中心的结论（不再删任何初相），见 6.5。

### 6.2 重新计次数

赋 $\chi,\lambda,\theta,\mu$ 次数零，$a,d,b,c$ 次数一，$K,C$ 次数二。$\nabla$ 加一次。使用
\[
 \begin{array}{lll}
 \chi/F,\lambda/L&\text{的起始范数为 } L^\infty,&
                    \text{最高范数为 }\nabla^p\text{ 的 }L^2;\\
 a,d& L^{2p},&\nabla^{p-1}\text{ 的 }L^2;\\
 K,C& L^p,&\nabla^{p-2}\text{ 的 }L^2 .
 \end{array}
\]
一个起始次数 $h$ 的张量 $U$，中间阶 $i$ 的指数为 $2p/(i+h)$，由分部积分的对数凸性
\[
 \|\nabla^i U\|_{2p/(i+h)}
 \lesssim_p
  \|U\|_{2p/h}^{1-i/(p-h)}\,
       \|\nabla^{p-h}U\|_2^{i/(p-h)} .                             \tag{36}
\]
同 (9)，不交换顺序，闭屏上没有角权。对 $a,d,K,C$ 右侧至多 $C_p Z^{(i+h)/p}$。对 $\chi,\lambda$ 用原上界 $F,L$ 和各自最高范数。$b,c$ 视作 $\nabla\lambda,\nabla\chi$ 的收缩。

有
\[
 \begin{split}
 \|\nabla^p\theta\|_2&\lesssim F Z,\quad
       \|\nabla^p\chi\|_2\lesssim E_c+F Z,\\
 \|\nabla^p\mu\|_2&\lesssim L Z,\quad
       \|\nabla^p\lambda\|_2\lesssim B+L Z.                         \tag{37}
 \end{split}
\]
先展开 $T_p$，每项 $\nabla^i\theta$ 乘若干 $\nabla^{l} (a+d)$，总次数恰为 $p$。除首项外 $i<p$，故 (36) 及 Young 给
$\epsilon\|\nabla^p\theta\|_2+C_{p,\epsilon}F Z$。再在 $\nabla^{p-1}\widehat\chi$ 上用 2.3 的无迹散度。交换导数的低项
$\nabla^i K*\nabla^j\chi,\ i+j=p-2$
总次数 $p$，由 (36) 和 $j<p$ 亦可吸收。曲率项直接用
\[
 \int |K||\nabla^{p-1}\chi|^2
 \le \|K\|_p\|\nabla^{p-1}\chi\|_{2p/(p-1)}^2
 \le\epsilon\|\nabla^p\chi\|_2^2+C_{p,\epsilon}F^2 Z^2 .
\]
得到 (37)，故不必有 (4) 的曲率原函数。

### 6.3 不带 $q$ 的部分

由 (36)、(37)，总次数恰 $p$ 的任意乘积，若仅含一个 $\chi$ 族因子，$L^2$ 代价至多 $C_p(E_c+F Z)$。若该因子是 $\theta$ 或其导数，代价至多 $C_p F Z$。两 $\chi$ 因子则为 $C_p(F E_c+F^2 Z)$，一 $\chi$ 一 $\lambda$ 为 $C_p(FB+L E_c+FL Z)$。这只用 $i/p$ 加权几何均值不超过算术均值。无次数浪费时，即使扭量本身未知也无需 Sobolev 常数。

直接用于 (14) 的 $T_p$、$X\nabla^{p-1} d$、$X\nabla^{p-2}(K,C)$，含交换项的所有源总次数均恰为 $p$。例外的标量 $X\log q$ 自项已按 (28) 计入。$XK$ 的散度用 $E_c$，交换后是 $\nabla^i K*\nabla^{p-3-i}c$，总次数仍为 $p$。新加的幂积分也无损失：
\[
\begin{split}
 \|Xd\|_{2p}&\lesssim (E_c+F Z)^{1/p}F^{1-1/p}
                                    +F Z^{1/p},\\
 \|X(K,C)\|_p&\lesssim
  (E_c+F Z)^{2/p}F^{1-2/p}
  +(E_c+F Z)^{1/p}F^{1-1/p}Z^{1/p}+F Z^{2/p}.
\end{split}
\]
分别乘 $Z^{2-1/p}$ 和 $Z^{2-2/p}$，每项至多 $C_p(E_c^2+F^2 Z^2)$。故 (32) 第一行照旧成立。$X\nabla^{p-1}b$ 中不带 $q$ 的源均为一 $\chi$ 一 $\lambda$ 的 $p$ 次项，仍合 (32) 第二行。对称方向亦然。



### 6.4 带 $q$ 的部分和闭合

当前屏的标量 Sobolev 常数至多 $S_*=\mathcal S\exp(C I(u,v))$。沿两流从初屏传标量即可，长度比与面积比只用 $\int F,\int L$。由 Kato 和 (36)，有以下粗估计，指数 $n_p$ 只依 $p$：
\[
 \|\nabla^i(a,d,K,C)\|_\infty\le (2S_*Z)^{n_p}
      \ (i\le p-4),\qquad
 \|\nabla^i\chi\|_\infty
       \le (2S_*Z)^{n_p}(E_c+F Z)\ (i\le p-2),                    \tag{38}
\]
以及 $\lambda$ 方向对称式。为说明从 $L^2$ 最高阶到 (38) 的常数，可将标量 $W^{1,4}$ 界换成 $W^{1,2}\to L^4$ 和 $W^{1,4}\to L^\infty$ 两者的最大值，初屏 $\mathcal S$ **以下按此定义**。两个不等式各沿流拉回，连用两次即得 (38)，$L^2$ 中间阶可由 (36) 和面积界。若初屏与固定角图一致可比，两者本来都可由同一可比常数支付。对 $a,d$，(38) 可再多一阶至 $p-3$。

先假设
\[
            \|R_q\|_\infty(2S_* Z)^{N_p}\le1                     \tag{39}
\]
对足够大的固定 $N_p$。可任意使 $N_p$ 加大以支付下述有限项。用带 $q$ 的一形式散旋积分，得
\[
    \|R_q\nabla^p a\|_2\lesssim E_c+Z,\qquad
    \|R_q\nabla^p d\|_2\lesssim B+Z.                               \tag{40}
\]
事实上导权错误只用 $R_q|\ell|$ 和 $\nabla^{p-1}(a,d)$，曲率项只用 $q|K|$。交换项 $R_q\nabla^i K*\nabla^j a$，$i+j=p-2$，最高 $i=p-2$ 时用 (33) 的 $K$ 和 (38) 的 $a$，若 $i=p-3$ 用 (36) 给 $K$ 的 $L^2$ 加 (38) 的 $\nabla a$，其余用 $K$ 的 (38)。均由 (39) 支付。其后是 $R_q\nabla^{p-1}(M_a+K,C)$ 或 $d$ 对向，正好在 (33) 中。

检查 (13)。仍在第一列用 $B$ 配对 $Xb$，$E_c$ 配对 $Y(K,C)$，另一列交换符号。带 $q$ 的主项照 §2.4 消去，余一 $R_q\ell$ 的导权费用。下列逐类列出最高导，确保 (39) **没有**先用 $B,E_c$ 的逐屏上界。

* $Xb$ 的 $q$ 源除主项外为 $q$ 乘 $a,d,K,C$ 及其角导的乘积，总次数 $p+2$。若有 $\nabla^p a,\nabla^{p-1}K,\nabla^{p-1}C$ 之一，取走一份 $R_q$ 与此最高项，用 (33)、(40)；余下次数一，由另一份 $R_q$ 及 (39) 支付。含 $\nabla^p d$ 的对称情形同理。否则全是 (33) 的不带 $q$ 导数，至多一个因子超过 (38) 上界（超过即次数至少 $p-1$，而 $2p-2>p+2$），用 $L^2$ 及 (39)。$\nabla^i q$ 一律作 $q$ 乘 $\ell$ 及其导数的总次数 $i$ 展开。
* $X$ 作用在 $(K,C,M_d)$ 的源扣除主项后乘 $R_q$，总次数 $p+1$，且至多一个 $\chi$ 族因子。若有 (40) 或 $R_q\nabla^{p-1}(K,C,M_d)$ 的顶阶，余下因子仅为未求导的 $\chi$ 或 $\theta$，至多 $F$。其余展开 $M_d=\operatorname{div}d-K$，$\nabla^i\chi$ 至多 $p$ 阶，若超过 (38) 最高阶则用 (37)；如别的因子需要 $L^2$，用 (38) 控形算子。仍至多一个因子须用 $L^2$。全体至多 $C_p[F(B+E_c+Z)+E_c]$。$Y$ 方向同理。
* 权 $q$ 的零向导与内积导仍仅花 $k_1+F,k_2+L$。

从而 (32) 第二行也成立。§5.2 的小矩形给出 (35)，常数 $C_p'$ 与 (34) 中尚未选定的 $C_p$ 无关。在任意 (39) 保持的过去子矩形上，代入 $S_*,Z$，只要 $C_p$ 相比 $N_p,C_p'$ 足够大，(34) 使 (39) 右边可改为 $1/2$。从初角点沿矩形的过去封闭前缀连续延伸，即得 (35)。这是原来已给的光滑桥内的先验估计，未宣称仅凭 (34) 自动存在一张全宽光学图。

### 6.5 供给含义

(35) 直接给 (38) 中 $\nabla^i(a,d,K,C)$ 的 $P$ 界。沿 $v=V$ 若 $f\le P$，由 (37)、(38) 及 (35)
\[
  \int_0^W f^2\sup_{S_{u(w),V}}|\nabla^i\chi|^2dw\le P
       \qquad(i\le p-2).
\]
只要 $p\ge N+6$，(18) 即由 §3.4 的恢复成立。现在不需要任何 $r(u,V)$ 与 $R(w)$ 的比较，$R_0\le P$ 即可。若已有适配的 $\rho/h$ 比例，甚至可用未缩的初标图恢复 (18)，再限到所需的帽。对任一极端曲率均不作逐点约束；这里只看 (28)、(29)、(34) 与真实域几何。

**一个使用方式。** 设原 $w$ 长度 $W\to\infty$，在 $w\ge w_0\to\infty$ 旧双零区有 $q\le C e^{-c w}$。若起边的 $\log(2\mathcal S\mathcal A)=o(w_0)$，且重标后每个前缀 $I(w,v)=o(w)$ 一致，则 (34) 自动成立。§5.3 末的 $\epsilon$ 可令其趋零充分慢，使 $1/\epsilon=o(w_0)$，长形变平方积分按每个前缀均为 $o(w)$ 即可；短方向的全部费用需为 $o(w_0)$。旧的早段 $w\le w_0$ 若已知有 $P$ 角阶即与长尾拼接。若早段只到一个固定而很大的 $w_0$，亦可直接按 (34) 的数值不等式使用，不能仅由光滑性推出。这里接收面的高阶已由已知两条初边以及旧解的两形变、光学因子零阶和正非仿射费用产生。



## 7. 更进一步。闭屏旧桥的整个内部零阶也可由两条初边产生

10:56 UTC。下面的条件只在**两条原特征初边**检验，且只在一条初边上容许长光学尾。假定旧双零区作为光滑真空图存在，但不再输入片内任何范数。利用真空中两向无迹部的特殊耦合，长边的剪切总变差只需 $o(\sqrt w)$，不必可积。

### 7.1 版本及输入

原变量 $w_0\le w\le W,\ 0\le z\le1$，$w_0\to\infty,\ W\le C\log\omega$。$X$ 对应 $w$，$Y$ 对应 $z$。以下 $o(w)$ 指对每个前缀 $[w_0,w]\times[0,1]$ 一致，允许一族不同的旧发展。沿用命题 3 中固定 $p$。在两条初边设

1. $q(w,0)\le e^{-c w}$，$c>0$ 固定，且
\[
    \int_{w_0}^w\sup(\kappa_X(s,0))_+\,ds=o(w),\qquad
    \int_0^1\sup|\kappa_Y(w_0,z)|\,dz=o(w_0).
                                                                    \tag{41}
\]
2. 用原 $w,z$ 计量的 (33)、(29) 的初边费用 $\mathcal A(w)$ 截止到 $w$，及初角点 Sobolev 常数 $\mathcal S$，满足
$\log(2\mathcal S\mathcal A(w))=o(w)$。
3. 写
\[
 \begin{array}{lll}
   a_0(w)=\sup|\chi(w,0)|,& b_0(w)=\sup|\theta(w,0)|,&
          b_-(w)=\sup(-\theta(w,0))_+,\\
   c_0(z)=\sup|\lambda(w_0,z)|,& d_0(z)=\sup|\mu(w_0,z)|,&
          d_-(z)=\sup(-\mu(w_0,z))_+.
 \end{array}
\]
在这里上确界只沿对应一张初边屏。要求
\[
 \int_{w_0}^w a_0^2=o(w),\qquad
 \int_{w_0}^w a_0=o(\sqrt w),\qquad
 \int_{w_0}^W b_0+\int_0^1 c_0^2\le C,\qquad
         e^{-\int b_-}+e^{-\int d_-}\ge1+\eta,\quad\eta>0.       \tag{42}
\]
例如一条固定长初边的 $a_0\in L^2,b_0\in L^1$，另一边 $c_0$ 一致 $L^2$，在 $w_0$ 大时即满足。最后一式是两族面积收缩都不至于已用尽同一份面积的充分条件。这里只用上界，不要求正膨胀。

**命题 4。** 在上述输入下，随着 $w_0$ 足够大，对所有前缀有
\[
 \begin{split}
 \sup_{S_{w,z}}|\log q-\log q_{\rm start}|&=o(w),
      \qquad q_{\rm start}=q(w,0)\text{ 沿 }Y\text{ 携带},\\
 \sup Z^2+\sup_{w'}\int_0^1 B^2(w',z)\,dz+
            \sup_z\int_{w_0}^w E_c^2(s,z)\,ds&\le e^{o(w)} .
 \end{split}                                                       \tag{43}
\]
初标的 $G_0^{\pm}$ 若在 $w=w_0,z=1$ 有 $P$ 界，且 $q(w,0)$ 与 $h(w)$ 比值有 $P^{\pm1}$ 界，则除 (17) 中由初法向预先决定的 $c(y)$ 外，(18) 所需的尾部尺度和角导由 (43) 给出。具体还需早段 $[0,w_0]$ 与终端初标相接时有 (18)、$c(y)^{\pm1}$ 与所需角导有 $P$ 界。结论可直接用于 §4 的真空扰动。旧区为一族已知的光滑双零矩形，这是命题的**几何前提**。

### 7.2 引导及迹比较

在向过去封闭的前缀，先设 $q\le e^{-cw/2}$，且 (39) 成立。为免循环，(39) 先用原 $w,z$ 的 $Z$，$S_*$ 取沿 $z$ 初边再沿 $w$ 线以实际形变拉回的初屏 Sobolev 界。可用 $\mathcal S$ 乘
$\exp(C\int_0^1 c_0+C\int_{w_0}^{w}\sup_{S_{s,z}}|\chi|\,ds)$。
由 (38) 和 (39)，(1)、(19) 及对向式中乘 $q$ 的所有项，除 (1) 中的 $YB$ 可直接在内禀范数计外，均有点态界
$\varepsilon(w)=C e^{-cw/4}$。其实 $YB$ 以下不使用。故
\[
       |Y\theta+\mu\theta|+|X\mu+\theta\mu|\le\varepsilon(w).
\]
沿各线只比较标量。负部 $t=(-\theta)_+,\ n=(-\mu)_+$ 满足 $Yt\le n t+\varepsilon,\ Xn\le t n+\varepsilon$。取
\[
 P_0(w)=b_-(w)+\varepsilon(w),\quad
 Q_0(z)=d_-(z)+\int_{w_0}^W\varepsilon,\quad
 A_0(w)=e^{-\int_{w_0}^w P_0},\quad D_0(z)=e^{-\int_0^z Q_0}.
\]
由 (42)，$J_*=A_0+D_0-1\ge\eta/2$。有
\[
           t\le \frac{P_0 A_0}{J_*},\qquad
           n\le \frac{Q_0 D_0}{J_*}.                              \tag{44}
\]
确实先沿各方向积分有 $t\le P_0\exp\int n,\ n\le Q_0\exp\int t$，右边两比较函数恰给等号。用初值严格增大的比较函数作首次相交，再取极限即可，角标沿真实流移动不影响比较。于是两种负膨胀积分均有常数界，回到带符号的原迹方程即有
\[
 |\theta(w,z)|\lesssim b_0(w)+\varepsilon(w)=:b_1(w),\qquad
 |\mu(w,z)|\lesssim d_0(z)+\int_{w_0}^W\varepsilon=:d_1(z)
\]
（冒号指右边未乘隐常数的量）。

### 7.3 两无迹部的非指数估计

(1) 的屏协变导无迹式为
\[
 \begin{split}
 D_Y\widehat\chi+\mu\widehat\chi/2
    &=-\theta\widehat\lambda/2+q\,\operatorname{tf}(\nabla d+d\otimes d),\\
 D_X\widehat\lambda+\theta\widehat\lambda/2
    &=-\mu\widehat\chi/2+q\,\operatorname{tf}(\nabla a+a\otimes a).
 \end{split}                                                       \tag{45}
\]
特别没有两无迹部相乘的系数。沿任意一线用 (44) 控积分因子，在每屏取最大值 $F_0(w,z),L_0(w,z)$ 表示 $|\chi|,|\lambda|$，有
\[
 \begin{split}
 F_0(w,z)&\lesssim a_0(w)+\varepsilon(w)
                    + b_1(w)\int_0^z L_0(w,\xi)\,d\xi,\\
 L_0(w,z)&\lesssim c_0(z)+\int\varepsilon+
                        d_1(z)\int_{w_0}^w F_0(s,z)\,ds .
 \end{split}
\]
代回第一式，写 $A(w)=1+\int_{w_0}^w (a_0+\varepsilon)$。因 $\int b_1+\int d_1\lesssim1$，单向 Gronwall 给
\[
  \sup_z F_0(w,z)\lesssim a_0(w)+\varepsilon(w)+b_1(w)A(w),\qquad
  \sup_{s\le w}L_0(s,z)\lesssim (c_0(z)+\int\varepsilon) A(w).
                                                                    \tag{46}
\]
所以两方向的全屏加对向上确界函数分别有 $L^1$ 积分 $o(\sqrt w)$、平方积分 $o(w)$。对第一项要用 $\int b_1^2\lesssim\int a_0^2+1$，若后者无界，**还须核对 $b_1^2 A^2$**。见下段。

对这里的平方积分，最简单的充分输入是 (42) 再加 $\int_{w_0}^W b_0^2\le C$，例如上述一条固定 $L^2$ 初边的例子。更一般只须
\[
                \int_{w_0}^w b_0(s)^2 A(s)^2 ds=o(w).             \tag{47}
\]
以下命题 4 暂按加 (47) 的版本。若初边用 $q(w,0)=h(w)$ 或其角标倍数，初迹满足 $\partial_w\theta=-\theta-|\chi|^2$，在有固定光学余长且未割前时负部一致有界，正部由初球和非增仿射膨胀控制。此时 $\int b_0^2\le\sup b_0\int b_0$ 即可。纯从任意尖峰的 (42) 不能直接把两积分相乘当成 $o(w)$。

由 (19) 与对向式，再用 (46) 的 $L^1$ 结论，
\[
 \begin{split}
 \int_{w_0}^w \sup_{z,y}(\kappa_X)_+\,ds+
          \int_0^1 \sup_{s\le w,y}|\kappa_Y|\,dz
  &\le o(w)+C\!\iint(\varepsilon+F_0 L_0)\\
  &\le o(w)+C\,o(\sqrt w)\,o(\sqrt w)=o(w).
 \end{split}                                                       \tag{48}
\]
初边用 (41)。沿 $Y$ 积分即得 (43) 第一式并改进 $q$ 的引导上界。



### 7.4 每个前缀单独选包络并闭合

为应用命题 3 的证明，在 7.2 的引导中从开始将 (39) 加强成
\[
       \|R_q\|_\infty(2S_* Z)^{2N_p}\le e^{-cw/16}.                \tag{49}
\]
初角点由 (41) 和初值费用成立。用 $u=\delta(w-w_0),\ v=z/\delta$，$\delta\downarrow0$ 充分慢且 $\log(1/\delta)=o(w_0)$。$q$ 不变，$\chi,\theta,c,T_p$ 乘 $\delta^{-1}$，$\lambda,\mu,b,\bar T_p$ 乘 $\delta$，$a,d$ 及内禀屏曲率不变。$Z$ 与重标后 $Z$ 的比值两向至多 $\delta^{-1}$，所以 (49) 在新标定上足够使用 (39)。每一**单独**的终点 $(w,z)$ 用 (46) 的上确界只取到 $w$，令 $F,L$ 为各相应上界重标后加一；正非仿射费用重标后积分不变。于是
\[
 I(u,v)\lesssim
 \delta(w-w_0)+\delta^{-1}+
 \delta^{-1}\int_{w_0}^w \sup_\xi F_0(s,\xi)^2ds+
 \delta\int_0^1\sup_{s\le w}L_0(s,\xi)^2d\xi+o(w)=o(w).
\]
可选择同一个 $\delta$ 使这对所有前缀成立。若当前只到 $z$，上式只积到 $z$，初边输入仍用整段。不能在早期小矩形套用最终 $W$ 的 $L$ 包络。

§6.2–6.4 的微分估计及小矩形拼接给 (43) 第二式（重标还原最多再乘 $\delta^{-C_p}$）。这里直接用了 (39) 成立时的局部估计，不要求让当前终点的 $I(u,v)$ 去检查所有早期的 (34)。由 (46) 又有 $S_*\le e^{o(w)}$。连同 (48) 后 $q\le e^{-cw+o(w)}$，严格改进 (49)。由连续性得全域结论。这证明了条件如上加 (47) 的命题 4。

### 7.5 两初边的角通量可只看自由资料

给出一项便于核实的充分条件。在 $z=0$ 取 $X$ 流标，在 $w=w_0$ 取 $Y$ 流标。原共同角点给定角度量、两迹和一扭量的 $C^{p+4}$ 与度量逆的上界均为 $e^{o(w_0)}$。假定到任一前缀 $w$：

* 在两初边的流标下，$G^{\pm1}$ 及 $\nabla_y\log q$ 的坐标分量至 $p+4$ 阶纯角导（包括零阶）均为 $e^{o(w)}$。$w=w_0$ 边取 $e^{o(w_0)}$。
* 两初边分别沿该边的 $\chi,\lambda$ 在上述角标下到 $p+3$ 阶坐标角导的 $L^2_{\rm long}L^\infty_y$、$L^2_zL^\infty_y$ 分别为 $e^{o(w)}$、$e^{o(w_0)}$，且 (41)、(42)、(47) 成立。

则 $\mathcal A(w),\mathcal S$ 条件可删。确实在 $z=0$ 先用
$X(Jd)=J(c+\theta\ell)$，$a=\ell-d$，再用
$X(J\mu)=qJ(\operatorname{div}a+|a|^2-K)$。角导移入积分，无 $w$ 导打在 $\ell$ 上。因 $J^{\pm1}$ 同阶为 $e^{o(w)}$，Cauchy 最多添 $\sqrt w$，故 $d,a$ 至 $p+2$ 阶、$\mu$ 至 $p+1$ 阶均为 $e^{o(w)}$，$\bar T_p$ 用展开式避免 $q^{-1}$。$K$ 由两阶 $G$ 恢复，$M_a,C$ 由 $a,K$ 恢复，$c$ 的 $L^2_w$ 由 $\chi$ 直接给出。另一条边交换方向。闭屏用固定有限图，度量与标准图的可比常数同时给出 $\mathcal S$。所以假设只涉及沿边诱导角矩阵（含其一次沿边导）、光学标定及共同角点资料，**不需在两初边指定横向高阶自由量**。

7.5 中 $G$ 的高角导也可由沿边形算子的上述高角导与初角点推出。按 $XG=2G\chi$ 看作端同态线性方程，原基本解范数由 $\int|\chi|=o(\sqrt w)$ 控制，或直接由两端 $G$ 的零阶可比控制。角导从小到大每阶用同一零阶基本解，余项至多为前一层界和上述角导积分的有限乘积，因而仍为 $e^{o(w)}$。另一方向相同。


## 8. 逐线面积条件和接近抛物尺度的真空角传播

重启后于 11:07:05 UTC 接续 R9 原稿。组内实停按 11:00:53–11:05:16 记，本席重启接令前的空段不另计。按 11:33:34 UTC 主攻停点。总计十五轮。指定 Max Fast，实际平台档位未另核实。

§7 的长初边有两个过强的地方。一是把整屏上确界放在沿生成线的积分里面，二是原角标每高一阶仍只许 $e^{o(w)}$ 损失。这里同时解除两点。适用的是**过去两条特征初边**，不是在结论将用的真实接收面上重述角正则性。仍需真实光学区。用 [R9-B §7](R9-B.md) 时要注意，该处的点锥只有局部无割和真实相遇，未给本节的双零区。

### 8.1 输入和结论

沿用 §7 的 $w_0\to\infty,\ w_0\le w\le W\le C\log\omega,\ 0\le z\le1$ 及闭屏。所有 $e^{o(w)}$ 都指每个前缀的一致上界。用 (1) 的规范
$Y=\partial_z,\ X=\partial_w+B^i\partial_i$，使 $B(w,0)=0$。角坐标由共同角点沿两初边的流确定，再沿 $Y$ 携带。以固定光滑紧面及有限图定义坐标范数，沿用 $G$ 定义内禀张量范数。取 $0<\alpha<1/2$，$r(s)=e^{-\alpha s}$，$p$ 为固定偶数，$p\ge N+8$。下列是一种明确版本。

* 标定 $q(w,0,y)=q_*(y)e^{-w},\ q(w_0,z,y)=q_*(y)e^{-w_0}$。$q_*^{\pm1}$ 至 $p+5$ 阶 $(r(w_0)\partial_y)$ 导数、共同角点的 $r(w_0)d$ 同阶导数，均以 $e^{o(w_0)}$ 为界。$d$ 在这里是 (1) 的一形式。
* 两初边的 $G,G^{-1}$ 至 $p+5$ 阶 $(r(w)\partial_y)$ 导数均为 $e^{o(w)}$。两初边形算子以初标端同态写，要求
\[
 \int_{w_0}^w\sum_{i\le p+4}
       \|(r(s)\partial_y)^i\chi(s,0)\|_\infty^2 ds\le e^{o(w)},
 \qquad
 \int_0^1\sum_{i\le p+4}
       \|(r(w_0)\partial_y)^i\lambda(w_0,z)\|_\infty^2 dz\le e^{o(w_0)}.
                                                                    \tag{50}
\]
此项有次幂余量，稍后给出进一步局部化。一次沿边导之外没有更高径向导数。
* 在**同一**角标 $y$ 上比较两条初边，积分先于角上确界。对每一 $y$ 一致地，
\[
 \begin{split}
 &\int_{w_0}^W (|\chi|^2+|\theta|)(s,0,y)\,ds
            +\int_0^1|\lambda|^2(w_0,\xi,y)\,d\xi\le C,\quad
     \int_{w_0}^w|\chi|(s,0,y)\,ds=o(\sqrt w),\\
 & \exp\!\left[-\int_{w_0}^W\theta_-(s,0,y)\,ds\right]
   +\exp\!\left[-\int_0^1\mu_-(w_0,\xi,y)\,d\xi\right]\ge1+\eta ,
 \end{split}                                                       \tag{51}
\]
$\theta_-=(-\theta)_+$ 等，$\eta>0$ 固定。只有长边剪切的一次积分要比 Cauchy 上界多出小 $o$。不必先找一对与角标无关的负膨胀包络。

**命题 5。** 在以上条件下，片内
\[
 q=e^{-w+o(w)},\qquad G^{\pm1}=O(e^{o(w)}),\qquad
 |B|_{\rm coord}\le e^{-(1-\alpha)w+o(w)}.                          \tag{52}
\]
第一式是双边界。把 $z=1$ 面换成 $X$ 流的角标，在此标中必有 (18) 所需的尾段角估计。这里假定起始 $w_0$ 屏与实际前段角标相接时，度量及逆的零阶、所需 $(R(w_0)\partial_y)$ 角阶有 $P$ 界，$R(w)=R_0 e^{-w/2}$，而要让以下一个固定坐标帽覆盖从 $w_0$ 开始的整个尾段，要求 $R_0$、起始双向长度比至多 $e^{o(w_0)}$。$q_*$、$c(y)$ 等的归一按 (17)，$h=H e^{-w}$，$H^{\pm1},c^{\pm1}$ 与所需 $c$ 角阶至多 $P$。若直接以 $w_0$ 屏的 $Y$ 流标作 $X$ 初标，长度比条件已经包含。设定中 $G^{\pm1}$ 的界均在原坐标分量上，绝不表示它们乘上了缩小角球的面积因子。

### 8.2 选择帽，一次积分只跟一根标线比较

可取非降光滑 $H_1(w)=o(w)$，使
\[
                 l(w)=e^{-\alpha w-H_1(w)}
\]
满足下述要求。对每个中心 $y_*$ 及每个 $w$，在 $|y-y_*|\le 4l(w)$ 的初边角球内，$|\chi|, \theta,\theta_-$ 与中心值之最大差所成函数，在 $[w_0,W]$ 上的 $L^1$ 和 $L^2$ 均为 $o(1)$，一致于中心。另一条边以 $l(w_0)$ 作半径，对 $|\lambda|,\mu,\mu_-$ 也一样。证明为按整数段用 (50) 一阶和度量比较，未乘 $l/r$ 之前上述差的相应积分在 $[j,j+1]$ 至多 $e^{o(j)}$。模长变分用 $G$ 的一阶与 $\chi$ 的零、一阶，零点可直接用差三角不等式。令 $H_1$ 盖住这些上界的对数、再加 $5\log(2+w)$，取非降上包络并平滑。可用统一于整族的包络，或逐成员选择，余项均一致。两种初边分别用相应半径。

取光滑截断 $\zeta=\psi(|y-y_*|/(l(w)e^{-z}))$，$\psi$ 非增，半径比 $\le1/2$ 为一，$\ge1$ 为零。各中心用有限个固定稍大图，或固定参考度量的距离。设暂有
\[
        q\le e^{-(1-\epsilon)w},\quad
        G^{\pm1}\le e^{\epsilon w},\quad
        |B|_{\rm coord}\le l(w)e^{-\epsilon w}                   \tag{53}
\]
（选 $\epsilon$ 充分小于 $1-2\alpha$），且下文局部能量的 $Z$ 部分在所有中心均 $\le e^{\epsilon w}$。在 $\psi$ 的过渡环，$-X\zeta\gtrsim\alpha|\psi'|$，$-Y\zeta\gtrsim|\psi'|$，而
$\sqrt q|\nabla\zeta|\le e^{-(1/2-\alpha-O(\epsilon))w+o(w)}|\psi'|$。
因而 (5) 的前三个方向条件成立。两个向过去的流均留在原较大的各时刻球内。这是在固定角标上工作，不对沿两方向依次平移的未知角标作统一性假设。

### 8.3 一种没有角面积损失的局部能量

对 (33) 中的**每一个**二次或幂次积分改用同一个测度
\[
               d\nu=l(w)^{2p-2}\zeta^{2p}\,dA_G .                \tag{54}
\]
不保留其中的原面积项。先说 $Z$ 不含原常数，把所有局部 $Z$ 加一后的和或最大值纳入 (53) 引导。当前局部 $Z$ 控制 $a,d,K,C$ 的高阶和起始幂次。一个量若次数为 $h=1,2$，则 $\nabla^{p-h}$ 的平方和 $|U|^{2p/h}$ 在 (54) 中，正好是 $l^h U$ 在 $l^{-2}dA_G$ 上用 $l\nabla$ 计的最高平方和最低幂次。故在每个核心小球上，$l^h U$ 的低阶 $l\nabla$ 导数由 $Z$ 及度量可比常数的固定次幂控制。这里先不用任何形算子或通量。

具体地，缩放坐标为 $(y-y_*)/l$，用同分量度量 $G$，即物理角度量再除 $l^2$。标量局部 Sobolev 常数至多为坐标可比常数的固定幂。对 $U$ 作带紧支截断的 (36) 证明，或用下段的 (55)，以 (53) 的粗界控制截断误差。由 Kato 和两次 Sobolev，在中心及固定较小内球内有
\[
     \sum_{h=1,2}\sum_{i\le p-h-2}
       l^{h+i}|\nabla^i U_h|\le e^{C_p\epsilon w+o(w)},
                \qquad U_1=(a,d),\quad U_2=(K,C).
\]
$C_p$ 与 $\epsilon$ 无关。因各点自身可作中心，结论在整屏成立。取 $\epsilon$ 足够小，则 (1)、(19)、(45) 的所有 $q$ 源有 $O(e^{-\gamma w})$ 点态界，$\gamma>0$ 只依 $1-2\alpha$。又 $|B|\le e^{-(1-\alpha-C_p\epsilon)w+o(w)}$，直接沿 $YB$ 积分，严格改进 (53) 最后一项。

因此可用 §7.2–7.3 的标量比较，但每次把 $a_0,b_0,b_-,c_0,d_0,d_-$ 取为当前中心的上述**小球内**初边包络。由 8.2 和 (51)，(42)、(47) 在各小球一致成立，面积条件可取 $\eta/2$。先沿 $X,Y$ 的实际流积分，再在当前支集上取上确界即可，向过去不离开相应支集。遂得 (44)–(46)，在每个中心和任一前缀分别有
\[
 \int \sup_{z,\,\mathrm{帽}}|\chi|+
 \int \sup_{s,\,\mathrm{帽}}|\lambda|=o(\sqrt w),\qquad
 \int \sup_{z,\,\mathrm{帽}}|\chi|^2+
 \int \sup_{s,\,\mathrm{帽}}|\lambda|^2=o(w).
\]
各积分只到当前前缀，帽按当前 $(s,z)$ 取。由 (48) 两种非仿射费用为 $o(w)$，$q=e^{-w+o(w)}$；沿 $Y$ 从长边逐角标积分，$G^{\pm1}\le e^{o(w)}$，改进 (53) 前两项。**并未得出**把这里的帽放大为整屏的平方积分也有同样上界。


### 8.4 有截断时的乘积与带小系数的最高导数

用
\[
 \mathcal D=l\nabla,\quad A=l a,\quad D=l d,\quad
 U_1=(A,D),\quad U_2=(H,S)=l^2(K,C),\qquad Q=q/l^2,\qquad
 d\nu_0=\zeta^{2p}l^{-2}dA_G .
\]
(54) 换到此记法，即把 (33) 全部改成无量纲量，度数 $p$ 的导数变为 $\mathcal D$ 及相应缩放项，带 $q$ 的次高层改带 $Q$，测度取 $\nu_0$。例如 $b$ 变为 $lb$，$M_d$ 变为 $l^2M_d$，$T_p$ 变为 $l^p T_p$。**全部项**回到原记号都只有同一个 $l^{2p-2}$，故沿 $X$ 求导时标尺贡献非正。

以下范数取 $\nu_0$。对当前所证的前缀 $[w_0,w]$，在两个 $Z^2$ 内各加同一个静态常数
\[
 C_*(w)=1+\sup_{s\le w,z,y_*}\int_{\mathrm{帽}}
             (1+|\mathcal D\zeta|^{2p})l^{-2}\,dA_G
                       \le e^{o(w)} .
\]
只在积分前固定它，**不沿方程求导**。即使在 8.3 的粗引导阶段，该量也只要把右端改成 $e^{C_p\epsilon w+o(w)}$。核心是不必有整球的 $l^{-2}$ 面积上界。对 $U_h$ 及 $0\le i\le p-h$，
\[
       \|\mathcal D^i U_h\|_{2p/(i+h)}\lesssim_p Z^{(i+h)/p}.
                                                                    \tag{55}
\]
对 $\chi,\lambda$ 取 $h=0$，起始范数分别为 $F,L$，代价另计最高阶，见下。证明同 (36)，现在分部多出
$\|\mathcal D\zeta/\zeta\|_{2p}\le C_*^{1/(2p)}$。精确地若 $x_i$ 为各阶对应范数，$m=p-h$，$D_*\ge1$ 界住上述导权系数，则
\[
 x_i^2\lesssim_p x_{i-1}(x_{i+1}+D_* x_i),\quad
 x_i\lesssim_p x_0^{1-i/m}x_m^{i/m}+D_*^i x_0
                      \qquad(0<i<m).                             \tag{56}
\]
可令 $D'=\max(D_*,(x_m/x_0)^{1/m})$，用 $x_0(D')^i$ 归一，这样两端至多一。若内点最大，向左递推的每一步均给同一最大值乘只依赖 $p$ 的正下界，直到零点。$x_0=0$ 用极限。由 $C_*\le Z^2$ 得 (55)。

用 (55)–(56) 重做 (37)，结果是
\[
 \|\mathcal D^p\theta\|_2\lesssim F Z,\quad
 \|\mathcal D^p\chi\|_2\lesssim E_c+F Z,\qquad
 \|\mathcal D^p\mu\|_2\lesssim L Z,\quad
 \|\mathcal D^p\lambda\|_2\lesssim B+L Z .                          \tag{57}
\]
这里 $B$ 在范数中为通量，向量 $B$ 另写 $B_{\rm shift}$。在无迹散度 Hodge 中唯一新的低阶量
$\|(\mathcal D\zeta/\zeta)\mathcal D^{p-1}\chi\|_2$
由 (56)、Hölder 和 Young 给
$\epsilon'\|\mathcal D^p\chi\|_2+C_{p,\epsilon'} F Z$，可任意吸收。曲率项和交换项沿用 §6.2，所有角乘积在同一 $\nu_0$ 上用 Hölder，不丢截断次数。$T_p$、$\bar T_p$ 亦按原展开。下文可始终取 $F,L\ge1$。

带 $Q$ 的 Hodge 在截断处需要单独处理。结论为
\[
 \|\sqrt Q\,\mathcal D^p A\|_2\lesssim E_c+1,\qquad
             \|\sqrt Q\,\mathcal D^p D\|_2\lesssim B+1.           \tag{58}
\]
散度、旋度即相应的 $E_c,B$。其余每项至多使用 $U_h$ 的 $p-h$ 阶，乘 $\sqrt Q$。在原帽上去掉截断的这一阶平方积分（仍用 $l^{-2}dA_G$）至多 $C e^{2\epsilon s}$，因为它可由固定有限个相邻中心的核心帽覆盖，按 (53) 的**逐屏 $Z$** 引导估计。较低阶用 (55) 及 8.3 的粗界。于是曲率项、散旋交换项及
$\sqrt Q(\mathcal D\zeta/\zeta,\mathcal D\log Q)\mathcal D^{p-1}(A,D)$
全可由常数支付。最后一式中 $\zeta^{-1}$ 与范数中已有的 $\zeta^p$ 相消后有余。这里 $Q\le e^{-(1-2\alpha-\epsilon)s+o(s)}$，争取的指数只需压过固定 $C_p\epsilon$。**没有**跨中心对 $E_c,B$ 的逐屏上界作假设。

有了 (58)，有一项避免在截断外沿求 $\chi,\lambda$ 的点态角导的改进。把 $\sqrt Q$ 配给一个 $U_h$，它的有效次数减一。具体对 $0\le i\le p+1-h$ 有
\[
 \|\sqrt Q\,\mathcal D^i U_h\|_{2p/(i+h-1)}
                \lesssim_p (1+B+E_c)^{(i+h-1)/p}.                \tag{59}
\]
分母为零用上确界。确实末项 $m=p+1-h$ 正由 (58) 或原通量给出，初项 $\|\sqrt Q\,U_h\|_{2p/(h-1)}\le e^{-\gamma' s}$ 用 8.3 粗界，某个 $\gamma'>0$。对 $x_i=\|\sqrt Q\,\mathcal D^i U_h\|_{2p/(i+h-1)}$ 再用 (56)。分部时 $\sqrt Q$ 不必与 $\mathcal D$ 交换到底，只多
$\|\mathcal D\log Q\|_{2p}\le e^{C_p\epsilon s+o(s)}$
进入 $D_*$。此处取**当前屏**的导权上界而非末屏 $C_*(w)$，取 $\epsilon$ 小有 $D_*^m x_0\le C$。用 $i/m\le(i+h-1)/p$ 即得 (59)。

### 8.5 各中心局部通量的闭合

用 (55)、(57)，(32) 中不带 $Q$ 的部分照 §6.3 成立。为说明这点，$\chi$ 的 $i$ 阶可取
$C F^{1-i/p}(E_c+F Z)^{i/p}$，$\theta$ 用 $C F Z^{i/p}$；$\lambda,\mu$ 对称。任意一 $\chi$ 一 $\lambda$ 总次数 $p$ 的乘积遂至多
$C(FB+L E_c+FLZ)$，其余同原式。$U_h$ 起始幂次积分的方程还带有 $\mathcal D\log l=0$ 及 $X\log l$ 的非正贡献，按 (54) 的统一缩放看最直接。

带 $Q$ 的项现在可简短验证。

* 对 (13) 首行取 $p-1$ 阶角导。主项外，有 $Q$ 的每项总次数 $p+2$，且至少有两个 $U_h$ 族因子。这里 $A,D,H,S$ 的次数为 $1,1,2,2$，每一角导加一。导 $Q$ 后的 $\mathcal D\log Q=A+D$ 计入因子。给其中两个因子各配一个 $\sqrt Q$，即可用 (59)、(55) 及 Hölder，结果为 $C(B+E_c+Z)$。若有超过 (55) 的顶阶，先给它配权。唯一真正多一个导数的单因子已在主项中。
* 对 $X(H,S,l^2M_d)$ 除散度主项外的源，总次数 $p+1$，有一个 $\chi$ 族因子和至少一个 $U_h$ 因子，先展开 $M_d$。给一个 $U_h$ 因子配通量已有的 $\sqrt Q$，其余照 (55)、(57)，至多 $C[F(B+E_c+Z)+E_c]$。$\mathcal D^p\chi$ 本身已有 (57)，不需在 $\zeta$ 变小处另作嵌入。$Y$ 方向对称。
* (13) 主项配对后 $\mathcal D Q$ 费用按 $\sqrt Q|A+D|$ 付，截断费用由 8.2 的锥条件吸收。由 (54) 一次看清全部标尺导数，$X\log q,Y\log q$ 仍只需上界。

故 (32) 仍成立，常数只依 $p$。每个中心和每个终点分别用 §7.4 的常数重标 $u=\delta(w-w_0),v=z/\delta$，$\delta$ 取充分慢。初边估计见下段。注意 $l$ 及 $\zeta$ 按原坐标作函数，锥条件和 $Q$ 均不变。重标时 $Z$ 粗界可多一个 $\delta^{-1}$，由 $\log(1/\delta)=o(w_0)$ 吸收，(58)–(59) 一致成立。于是
\[
 \sup Z^2+\sup_{s\le w}\int_0^1 B^2(s,z)\,dz
        +\sup_z\int_{w_0}^w E_c^2(s,z)\,ds\le e^{o(w)}           \tag{60}
\]
对每个中心的一族**随 $w$ 收缩的帽**成立。上界一致，不能在积分内把中心改成任意快变的函数。

核对初边。沿 $z=0$ 取 $X=\partial_w$，用 §7.5 的 $X(Jd)$ 及 $X(J\mu)$ 两式求角导，在积分终点给每个导数 $r(w)$，给 $d,\ell$ 本身再给一个 $r(w)$。因 $r(w)\le r(s)$，前者给出 $r(w)d,r(w)a$ 至 $p+2$ 阶的 $e^{o(w)}$ 界，后者有 $q/r(s)^2\le e^{-(1-2\alpha)s+o(s)}$，给 $\mu$ 至 $p+1$ 阶。$r^2K,r^2 C,r^2M_a$ 同理。于是 $Z_Y$ 的各项有界于 $e^{o(w)}$，$E_c$ 需积分的 $r c$ 及其导数由 (50) 直接给出。对 $w=w_0$ 交换方向，$l\le r$ 且 $l^{-2}dA_G$ 在每帽的质量至多 $e^{o(w)}$。这就是 (29) 在 (54) 记法下的输入。由 (60) 改进所有中心的 $Z$ 引导。初角点条件均严格，向未来按过去封闭前缀作连续性论证，得 (52)、(60)。


初边核对中补充一个端点。共同角点 $\theta,\mu$ 至 $p+1$ 阶的重标角导，在 $W-w_0\ge1$ 时自动为 $e^{o(w_0)}$。对长边用 $\partial_w(e^{w-w_0}\theta)=-e^{w-w_0}|\chi|^2$，从单位段任一内点回积再在该段平均，$r(s)/r(w_0)$ 在该段可比，(50) 适用。短边同理用 $\partial_z\mu=-|\lambda|^2$。若 $W-w_0<1$，命题 5 另加这一共同角点条件，不能从任意短段的平方积分直接估出初值。

### 8.6 沿目标面还原和实际用途

在 $z=1$ 从 $w_0$ 取 $X$ 流的初标。由沿任一线的 $|\chi|$ 一次积分及两端度量比较，流在坐标中的微分和逆至多 $e^{o(w)}$。具体可先取任一终点的 $Y$ 标作中心，因 8.2 向过去保持在同一族帽内，故用 8.3 的帽内积分即可。由 (52) 从 $w$ 至 $W$ 的坐标位移至多 $e^{-(1-\alpha)w+o(w)}=o(l(w))$。对所需的任一中心 $X$ 线，**始终取它在 $W$ 的 $Y$ 标作固定帽心**。从初标半径 $5R(w)$ 的各点流到 $w$ 的像均在该帽的核心内，因为
\[
       e^{o(w)}R(w)=o(l(w)),\qquad \alpha<1/2.
\]
由 (55)、(57)、(60)，在该固定中心的核心帽上
\[
 \sup_{s\le w}\sum_{i=1}^{N+2}
     \|l^i\nabla^i\log q\|_\infty\le e^{o(w)},\qquad
 \int_{w_0}^w\sum_{i=0}^{N+2}
      \|l^i\nabla^i\chi\|_\infty^2\,ds\le e^{o(w)} .              \tag{61}
\]
第二式的逐屏代价至多 $e^{o(w)}(F+E_c)$ 再平方，与 8.3 的缩放内点嵌入相同。随后用 §3.4 的 $\partial_w\Gamma_0$ 恢复初标的普通角导，$R/l$ 有余量，全程固定的是同一个初标帽心。$q$ 在该面按 (17) 给出 $\rho$。故 (18) 的尾段成立，命题 5 得证。

这个命题可以把接收光面之前的旧真空区域看成一段一般传递。它尚未把 (50) 替换为任意 $W^{1,2}$ 出口。给定上述条件、实际初球与前段连接、严格首达和余量等，§4 的两解试验仍可使用同一短自由资料。尤其 (61) 是一条**先于真实扰动**的局部结论，没有把未来新解的几何控制假设成旧解的控制。

### 8.7 从面积非塌缩得到 (51) 的一个来源

假定一张固定闭屏的长初边延至所有充分大的 $w$，$\kappa_X=-1$，膨胀非正。负膨胀 $t=-\theta$ 满足 $t'+t=|\chi|^2$。若相对一个早期截面的面积密度 $J(w,y)$ 有连续严格正的极限 $J_*(y)$，则单调收敛在紧屏上一致，且
\[
 \sup_y \int_{w_0}^\infty t\,ds=o(1),\qquad
 \int_{w_0}^\infty t(s,y)\,ds
      =t(w_0,y)+\int_{w_0}^\infty|\chi(s,y)|^2 ds .
\]
第二式由非负卷积和 Tonelli。故长初边的 (51) 成立，$\int|\chi|=o(\sqrt w)$ 由尾段平方积分直接给出。短边一致逐线 $L^2$ 给另一项负膨胀指数的固定正下界，面积余量亦自动成立。若只有点态正极限，则这些结论在任意损失小测度后可对某个固定紧集一致，但将该紧集代替本命题中的整屏仍要处理角球边界，不能只把例外线删掉。


## 9. 不预设整座桥，也不预设整片真实入射帽

11:25:56 UTC 续记。上一读数间隔按组内自然时间计。以下把 §8 用于原发展内**两条局部初边**。先处理特征方程，后单列物理识别。二者不可混作一次局部唯一性。

### 9.1 只需一条中心线上的 (51)

初边资料现在只在长侧 $|y|<r(w)$、短侧 $|y|<r(w_0)$ 有定义，均已按命题 5 的规范给出，且角球半径留有任一固定比例余量。保留相应局部版本 (50)、$G^{\pm1}$、$q_*$、角点扭量及两初迹的重标界。只在**中心 $y=0$** 要求 (51)。也只需这些域上的初边是真空特征资料。以下沿用 $p$ 充分大，例如 $p\ge\max(100,N+8)$。

把角球中心放在一个固定坐标二环面的小图中。取如 8.2 的 $d_0(w)=r(w)e^{-H_0(w)}$。可令 $H_0$ 光滑非降，$0\le H_0'\le1$，$H_0=o(w)$，使得以下各个固定次幂损失乘 $e^{-H_0}$ 后在第 $j$ 个整数段上均 $\le (1+j)^{-5}$。具体对所需各逐单位段范数的对数取最大，加 $10\log(2+j)$；先取向过去的非降上包络 $b$，再取 $\sup_t[b(t)-|t-w|]$，仍非降、次线性且 Lipschitz，平滑并略增即可。下文只要求 $H_0'$ 的固定上界。

取
\[
 \Phi_w(y)=y\,\psi(|y|/d_0(w)),
\]
在图外设为零，$\psi=1$ 于半球，$\psi=0$ 于单位球外；这里指半径比例。对任意 $w$，其像在原域内，$|\partial_w\Phi_w|\le C d_0(w)$。短侧的 $G(w_0,z)$、角点的 $q_*,d,\theta$ 以**分量**复合 $\Phi_{w_0}$，短侧光学因子仍为复合后的 $q_*e^{-w_0}$。前述角点 $d$ 是一形式，用环面平行坐标标出其分量。长侧不能直接复合整张 $G$，因为 $\Phi_w$ 随 $w$ 变。写
\[
   J=\sqrt{\det G},\quad S=J^{-1}G,\quad
       \bar S(w,y)=S(w,\Phi_w(y)),\qquad
       \bar\sigma=\bar S^{-1}\partial_w\bar S/2 .
\]
$\bar S$ 正定行列式一。长侧令 $\bar G=\bar J_0\,u^2\bar S$，$\bar J_0=J(w_0,\Phi_{w_0})$，并解
\[
 u''+u'=-\tfrac12\operatorname{tr}(\bar\sigma^2)u,\qquad
 u(w_0)=1,\quad u'(w_0)=\tfrac12\theta(w_0,\Phi_{w_0}(y)).
                                                                    \tag{62}
\]
此即 $\kappa_X=-1$ 的精确 Raychaudhuri，$\bar\theta=2u'/u$。两侧面积约束都满足，重算其余角约束，绝不复合它们的旧值。对 $|y|\le d_0(w)/2$，$\Phi_s(y)=y$ 对所有 $s\le w$ 成立，(62) 由唯一性给回原始长侧资料。

核对这个延拓的估计。记 $\sigma_c=S^{-1}\partial_w S(w,0)/2$（两因子都在中心）。端同态在同一坐标基写。$\bar\sigma-\sigma_c$ 的一项来自 $\sigma(w,\Phi_w)-\sigma_c$，另一项为
$S^{-1}(\partial_y S)\partial_w\Phi_w/2$。由 (50)、初边度量界及 $H_0$ 的选择，它们在每一整数段上的坐标 $L^2_wL^\infty_y$ 范数，连乘所需的有限个 $e^{o(w)}$ 因子后仍可取 $\le C(1+j)^{-4}$。于是 $\operatorname{tr}(\bar\sigma^2)$ 与中心量之差在 $L^1_wL^\infty_y$ 为 $o(1)$，剪切模长差的 $L^1,L^2$ 也为 $o(1)$，模长可直接用点态度量比较。两初迹及短侧全部同类变化由 $d_0(w_0)/r(w_0)$ 支付。

中心 $u_c=\sqrt{J(w,0)/J(w_0,0)}$ 由 (51) 有双向固定正界。(62) 积分核为 $1-e^{-(w-s)}$，绝对值不超过一，系数沿各角的 $L^1$ 一致有界。Gronwall 给 $\sup|u-u_c|=o(1)$，故 $u$ 不消失；再用导数核 $e^{-(w-s)}$ 得 $\sup_y\|u'-u_c'\|_{L^1\cap L^\infty_w}=o(1)$，亦得 $\bar\theta$ 与中心迹的同类界。初始中心迹一致有界由单位段方程及 (51) 给出，短于单位长时可直接要求有界。故延拓后所有角标均满足 (51)，$\eta$ 可改为 $\eta/2$。

对固定阶角导，$(r\partial_y)^j\Phi_w$ 的大小至多 $C_j r e^{(j-1)H_0}$（$j\ge1$），$\partial_w\Phi_w$ 有同样的上界。于是复合的纯角阶及一次混合阶均保有次幂上界。对 (62) 在每个终点取角导用该 $r(w)$，过去有 $r(w)\le r(s)$，同阶 $u$ 的系数仍是原来一致 $L^1$ 的 $\operatorname{tr}(\bar\sigma^2)$。依阶递推得 $u$ 及 $u'$ 的重标上界。此处若需 $p+5$ 阶 $G$，(62) 也要用 $p+5$ 阶剪切，故**本节输入把 (50) 加高两阶、共形矩阵纯角加高两阶**，角点两迹同步。只增加固定阶，不增加径向阶数。故所得闭屏初值满足 §8。

### 9.2 由先验界得到存在

固定该组有限参数，先不追求对 $\omega$ 一致的普通光滑延拓宽度。两初边各有光滑解领。可用 [Luk §2.5 定理 2 与 §3](https://arxiv.org/pdf/1107.0898#page=9)，其长边陈述在二球上。对每根初线取一个首尾都在其内的角盘，以 [R5-I §10](R5-I.md) 的仿射截断法延为球资料。即先在共同角点归一配对，若有角依赖的 $q_*$，把其中一个初法向按角点重标；再在两边都用仿射参数，盘外过渡把线数据改作 $G(\xi\zeta(y),y)$，外圈沿线恒定，角点度量延为球上的正定矩阵，扭量在角点延拓，余约束重算。Raychaudhuri 两侧都乘同一 $\zeta^2$。随角变化的仿射终值可先稍延自由资料并在更小盘上取同一个常数长度。固定参数下皆有足够多的有限阶界及正的非退化下界。可对较短的另一边取小正长，必要时用互逆常数重标两仿射参数。所得条宽可极小，因果角位移随横宽趋零，在内盘由局部唯一性拼合。原 $w,z$ 是初面上给定的标号，解两光学方程和角输运即可恢复，零向归一只在**临时存在证明**中使用。

在任一已存在的过去封闭前缀用 §8，得 (52)、(60)。固定参数下 $l$ 有正下界，有限个核心帽使 $a,d,K,C$ 的所需有限低阶角导有逐屏界。$\chi,\lambda$ 零阶由 (46) 及固定参数的光滑初边有逐点界。对 (1) 中 $Y\chi,X\lambda$ 同时求至 $p-8$ 阶角导，沿互补方向积分。最高未知只成线性，系数有界，$q(\nabla a,\nabla d,K)$ 的这些角阶已给定。按阶递升并在短小双零格中相互吸收，得两者的逐屏低角阶界。$Y\kappa_X,X\kappa_Y$ 用 (19) 及对称式。沿 $Y$ 由 $\partial_z\Gamma_G=G^{-1}*\nabla\lambda$ 恢复坐标角导，$YB$ 恢复移速。

所需普通零向导按 [R4-I §10.1](R4-I.md) 恢复。具体 $X\chi$ 沿 $Y$ 解线性方程，因 $X\lambda,Xd,XK$ 已知，$Xa=X\ell-Xd$ 由 $\kappa_X$ 和交换式已知，$[Y,X]=q(d-a)^\sharp$。$Y\lambda$ 交换两方向。$X\kappa_X,Y\kappa_Y$ 在其后沿互补方向解，$B$ 可始终用 $YB$ 在 $B(w,0)=0$ 上积分。高阶按同一次序重复，每级预留若干角阶即可。初面纯径向高导只在这里用到，固定参数下有界。故若 $w+z$ 有首次停点，可在邻近较早的类空叶上用普通光滑 Cauchy 局部存在和光学常微分方程恢复，得到统一于该固定参数内的继续时间。两初边用已有领，另两边是出流，端部可先取稍长的光滑初资料再取内片，估计只在所需前缀使用。这与 [Luk §6 的延拓步骤](https://arxiv.org/pdf/1107.0898#page=39) 相同。于是所需的整个有限矩形存在。

### 9.3 有效内域

在闭屏解中取
\[
          |y|< c\,d_0(w)e^{-z},\qquad 0<c<1/4 .                  \tag{63}
\]
其角侧严格向未来出流。确实在边上 $F=c\,d_0(w)e^{-z}-|y|$ 满足 $XF\le-c'\alpha d_0,\ YF\le-c'd_0$，而 $q|\nabla F|^2=o(d_0^2)$，由 (52)。所以向过去的因果线不能穿出，初边都在未改动处。还可把常数略放大保留余量。目标 $z=1$ 上从 $w_0$ 角标 $0$ 发出的 $X$ 中心线的**总**偏移一般只有 $O(e^{-(1-\alpha)w_0+o(w_0)})$，不能因此就断言它在所有后时都留于 (63)。正确做法是从 $W$ 角标 $0$ 反向走，该线每个 $w$ 的偏移至多 $e^{-(1-\alpha)w+o(w)}$，满足 (63)。允许在 $W$ 处取 $o(d_0(W))$ 的偏移。8.6 的 $X$ 初标收缩帽随之全部有余量地在 (63) 内。若指定的接收线是从 $w_0$ 出发的某条预选线，则还要对齐这个中心，见下文。这里未先找接收线再偷换它。


### 9.4 真初边的因果拼合和新首达片

**引理 6。** 设 $M$ 为原光滑初值 $\Sigma$ 的 MGHD。两张初面是 $M$ 中实际嵌入的、沿共同角点横截相交的未来两零半面。要求本次用的两面连同角点，扩大一点后有一个**紧的无时序并集** $S$，且 $S$ 严格位于 $\Sigma$ 的未来。无时序指其中任意两点间都没有原时空的类时路。允许生成线上的零关系。所用零面无自交或额外交叠。两臂向未来出发，因此整个内侧接缝为一张局部无时序 Lipschitz 图。设特征解有 (63) 一类严格出流的角侧，初边内缩于 $S$，参数有界，实际所用的末截面在出流端的内侧。

则此特征解的所用内域确实等距进入 $M$，原来两条初边保持不动。再设 $A\subset\Sigma$ 为所选 AF 球的闭外部，$z=z_1$ 是短边内部某个固定截面。若
\[
 \begin{array}{ll}
 z=0\text{ 的整条所用长边和 } w=w_0,\ z<z_1\text{ 的所用短边}
           &\text{均避开 } J^+_M(A),\\
 w=w_0,\ z=z_1\text{ 的所用角截面}
           &\text{在 }J^+_M(A),
 \end{array}                                                       \tag{64}
\]
则所造内域的 $z=z_1$ 是 $A$ 的真实首达面，未到端部的生成线严格割前。只需这些条件在所用过去的内域和预留侧余量内成立。为免端点问题，§8–9 可在短侧 $[0,1+\eta_0]$ 上做，$0<\eta_0\le1$，取 $z_1=1$，即对短边作有界常数重标。亦可在 $[0,1]$ 取 $z_1\in(0,1)$，(60)–(61) 在任意此面都成立。

**证明。** 取 $M$ 中一张光滑 Cauchy 面 $\Sigma'$ 在 $\Sigma$ 的严格未来而在 $S$ 的严格过去，用以 $\Sigma$ 为零叶的光滑 Cauchy 时间取足够小正叶即可。只保留
\[
                   O=I^-_M(S)\ \cup\ I^-_M(\Sigma').
\]
这是包含 $\Sigma$ 邻域的开过去集。在 $S$ 的任一所用内点附近，$O$ 恰为接缝的开过去侧。沿一族局部严格类时竖线，在图下可直接到图，在图上方若还在 $I^-(S)$ 即与无时序冲突。角点的两未来半臂同样作一张折起的图处理。

将新解所用内域以其两初面补入，沿这些相同的接缝与 $O$ 拼成时空。说明光滑性。角点处用局部特征唯一性。任一臂上可在原 $M$ 中沿其可用生成线取光学坐标的局部领，两组标号在该臂及角点处按同一规范给定。另一片标号的初始切面来自该臂各截面的横零法向，短距内正规；本片光学函数从角点附近的已定数据沿各生成线继续，固定紧的无焦内段有正领宽。这亦可由 eikonal 特征流在该臂上的横向雅可比非零及局部唯一性分段取得。沿一条给定生成线，(1)、(19) 与同方向互换的方程按另一参数逐次求导，各次横向导数是低阶已知源和本阶线性输运，初值在共同角点，故两边全部横向 jets 一致。举例，长臂本身给 $\chi$，$Xd,X\lambda,X\kappa_Y$ 及 $YB$ 依次给横向一阶数据，$Ya,Y\chi$ 给可直接横求者；后续用 $a+d=\nabla\log q$ 以及 $[Y,X]=q(d-a)^\sharp$ 递推。也可用紧内盘的相交特征唯一性逐段识别小的未来领。两侧遂可在接缝上光滑接合，Ricci 在接缝上由连续性为零。拓扑上只补入内点，接缝自身是嵌入图，未纳入的端边不在 $O$ 内，不会出现同一极限点的两份。具体任一接缝点有图两侧组成的坐标邻域，两个不同接缝点在 $S$ 和对应的新域边界上均可取分离的这种邻域，内部点用各侧开拓扑。由此得 Hausdorff 光滑时空。

从新域向过去的因果曲线不能穿出角侧，两个零参数非增。在固定有限参数下，角速度按 $w+z$ 有界，未先入 $O$ 必在接缝处有极限，并可继续。贴着接缝只能沿其某根生成线向过去走到角点至迟入 $O$。进入 $O$ 后向过去留在那里。$O$ 的过去集性质以及它含整个 $I^-(\Sigma')$ 保证所拼时空中每条不可延因果线恰见 $\Sigma$ 一次。因而它是 $\Sigma$ 的发展，按最大性嵌入 $M$，在 $O$ 上就是原嵌入（相同的等距映射在初面邻域一致，然后沿连通分支一致）。此外像的未来初值侧对回到 $\Sigma$ 的过去因果段封闭。若原 $M$ 中一条这样的段先离开像，取首次离开的内前缀，它在所拼发展内即为不到 $\Sigma$ 的过去不可延段，矛盾。

这最后一句允许用**整个原时空**的首达关系。从 $z<z_1$ 回到 $A$ 会先在 $z<z_1$ 命中两初边之一，违反 (64)。在 $z=z_1$ 可沿 $X$ 从短边同标号的生成线抵达，故确在 $J^+(A)$；若有严格类时路，则离开该点向过去会立刻减小 $z$，同样不行。任何达到的零段必须保持 $z$ 不变直到进入短边，且仅沿此 $X$ 生成线。任一在出流端以前的点可再向未来走一小段仍在 $\partial J^+(A)$，故它没有先发生割或焦，亦不可能有另一支抵达。引理得证。

**适用界限。** $S$ 的无时序条件只在两条旧初边上，不要求未知未来解已有首达帽。若这两条初边在同一条全局无时序界面上，此条件立即可查。任意两张无焦浸入光面远不足以使用此引理。尤其不能将 B 的局部点锥和另一张实际光面直接凑成 $S$，两臂必须从同一截面向未来，且在 $M$ 中联合无时序。


## 10. 本席交接

11:33:09 UTC 读数，按负责人派单在 11:33:34 左右交接。前段 10:29:11–11:00:53，重启接令后 11:07:05 至此，约 58 分钟自然主攻，另有提前接续。读数间隔全计，无追加。最强结果为 §§8–9 的单中心、可收缩旧初边条件下构造真空区并保证真实首达，随后可接 §4 共同物理脉冲。引用仅核 Luk 局部定理的适用形式，未查本推导优先权。首缺口仍是任意坏开球能否提供满足 (50)、(51)、(64) 的实际两初边以及同一出口接收者与频率余量。未解原题。下步优先尝试由更早的一张真实外端首达面和某个内点未来锥截取 $S$，再用同一族参数的角覆盖去掉 §9.3 中心对齐要求。
