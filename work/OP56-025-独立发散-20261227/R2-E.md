# R2-E　带割迹入射面上真实屏幕的角联络代价

2026-12-27 UTC。独立发散组第二轮，负责人时段 13:32:14–14:02:14，13:33:48 接续，读数间隔全计。题目按 [原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)。先处理未来。上一轮 [R1-E](R1-E.md) 的近焦相位仍有明显代价，参见 [主组 R11-A §5](../OP56-025-GPT标准轮-20261227/R11-A.md)。本轮转向实际角传播量，尤其 [主组 R11-B (7)](../OP56-025-GPT标准轮-20261227/R11-B.md) 与 [R11-R (3)](../OP56-025-GPT标准轮-20261227/R11-R.md)。以下针对真实背景。未自动取得新解上的控制。

## 1　目标和计量

把初端半径 $T$ 缩放至一。取初端光滑强凸球或适用 [R1-J §§5–6](../OP56-025-GPT标准轮-20261227/R1-J.md) 的球，外法 $\nu$，初始未来内零法 $K=n_\Sigma-\nu$，仿射参数 $s$。入射前沿在一组任意正则角标上直至末图 $s=f(y)>0$ 无焦无割，$c\le f\le C$。各角标可先限于开片的紧子片，其他角可以已割。$D$ 是平行屏幕中的 Jacobi 矩阵，初值 $I$，$J=\det D$，$\Theta=D'D^{-1}$，$b=-\frac12\operatorname{tr}\Theta$，初始 $c\le b(0)\le C$。使用初始正交标号算余向量

$$
 M=J D^{-1}D^{-\top},\qquad \chi=D'^\top D^{-\top},\qquad
 |v|_M^2=v^\top Mv,\qquad
 \Lambda=1+\int_0^f b\,ds=1+\log(1/\sqrt{J(f)}).                 \tag{1}
$$

$\Lambda$ 逐角变化，与 R11-R 的 Laplace 参数无关。记 $\gamma_s$ 为屏幕度量，$X_v$ 为角标变分场。沿每根线取初始屏幕架的平行延伸 $e_i$，允许它在 $s>0$ 不切于截面。写

$$
      X_v=(Dv)^i e_i+(h\cdot v)K,\qquad h(0)=0 .
$$

对任意图 $s=F(y)$，切标变为 $X_v+dF(v)K$，其正交架是 $E_i=e_i+(D^{-\top}(h+dF))_i K$。令 $\Omega_F=\langle\nabla E_1,E_2\rangle$ 为**真实截面**沿角标的旋转联络，$\Omega_0$ 为初架联络。每个读数都从同一初架沿线平行延伸。以 $F_\tau(y)=\tau f(y)$，$0\le\tau\le1$ 取实际截面。此后对固定 y 写 $s=\tau f(y)$。另一量为

$$
    \xi=h'-\chi(h+df),\qquad e_f=\int_0^f |\xi|_M^2 ds .       \tag{2}
$$

这是 [R2-J (11)](../OP56-025-GPT标准轮-20261227/R2-J.md) 中的扭量和积分，见 [R1-E (15)](R1-E.md)。该表达用的是等剩余仿射长截面。下文在换成 $F_\tau$ 时明确计入改切的代价。

**命题 1。** 采用 R1-J 的两枚常旋量投影结论，存在同一非负初端函数 $\epsilon^2$，$\int\epsilon^2dA_0\le C/T$，对几乎每根真实正则线上的所有这类末图，有

$$
 \boxed{\quad
  \int_0^f |\Omega_{F_\tau}-\Omega_0|_M^2 ds
       \le C\Lambda\big(|df|^2+e_f+\Lambda^2\epsilon^2\big).
       \quad}                                                   \tag{3}
$$

所有常数只依给定初端界。任意 $0<j<1$ 时，$J(f)\ge j$ 的线上上式只损 $O(1+|\log j|)$ 的固定次幂。没有角盘直径和曲率角导数的损失。下游若需联络的角上确界，本式不够。

## 2　证明

### 2.1　逐线矩阵估计

记 $u=f-s$，$r=\log(f/u)$，$\beta=ub$。Raychaudhuri 给 $0\le\beta\le1$，$b'=|\Theta|^2/2$，$\int_0^\infty\beta\,dr=\Lambda-1$。对非零固定余向量 $a$，$m=M[a]$，同 [R1-E (14)](R1-E.md) 的实算，有

$$
 |\partial_r\log m|\le 2\sqrt{\dot\beta+\beta(1-\beta)}
      \le \min(1+2\dot\beta,\;1/2+2\dot\beta+2\beta).
$$

此处用 $\beta$ 的积分，上一轮顶点用 $1-\beta$ 的积分。将上式从零积到 $r$，得 $m(r)/m(0)\le C\min(e^r,e^{r/2+2\Lambda})$。故

$$
 \int_0^f M(s)ds\le C f\Lambda I .                              \tag{4}
$$

另一条二维恒等式是 $(b M)'=\chi^\top M\chi$，由 $\Theta$ 的 Cayley–Hamilton 和 Raychaudhuri 得。对变余向量 $V$，令 $q=b|V|_M^2$，则

$$
 q'=|\chi V|_M^2+2 b M[V,V'],\qquad
 \sup q\le 2q(0)+2\int|\chi V|_M^2+4\Lambda\int|V'|_M^2 .       \tag{5}
$$

后一式直接用 Cauchy–Schwarz 及 Young。设 $\mathsf R(a_1,a_2)=(-a_2,a_1)$，由 $\Theta\mathsf R=-\mathsf R\Theta-2b\mathsf R$，

$$
 \int |D'^\top\mathsf R D^{-\top}V|_M^2 ds
 \le 2\int|\chi V|_M^2ds+8\Lambda\sup q .                      \tag{6}
$$

这里不能把 $\Theta\mathsf R$ 误作 $\mathsf R\Theta$，无迹剪切并无点值上界。另对固定 $a$，由分部

$$
 \int u^2 |\chi a|_M^2ds
   =-f^2 b(0)|a|^2+2\int u b |a|_M^2ds\le C f\Lambda |a|^2 .
$$

用 $ub\le1$ 和 (4)，同样给 $\int u^2|D'^\top\mathsf R D^{-\top}a|_M^2\le C f\Lambda |a|^2$。

### 2.2　两枚常旋量的另一行

沿线用平行旋标架 $(o,\iota)$，$K=\iota\bar\iota$，$m=o\bar\iota=(e_1+i e_2)/\sqrt2$。设 $\nabla_X o=A o+C\iota$，$\nabla_X\iota=B o-A\iota$，$X=X_v$。那么

$$
 h'=-2\Re A,\qquad (D'v)_1=\sqrt2\Re B_v,\qquad
 (D'v)_2=-\sqrt2\Im B_v,\qquad
 \alpha:=\langle\nabla_X e_1,e_2\rangle=-2\Im A .
$$

最后一式由 $\nabla_Xm=(A-\bar A)m+C K+\bar B\,o\bar o$ 给出。转成真正截面架时

$$
              \Omega_F=\alpha+D'^\top\mathsf R D^{-\top}(h+dF).  \tag{7}
$$

这是把 $E_i$ 代入并用 $\nabla_X K=D'v\cdot e+h'(v)K$ 直接得到的。$dF$ 的二阶导数没有出现。

用 R1-J §6 的两个投影 $(\phi_j,q_j)$，$\phi_j$ 为初端常旋量分量，另一初端分量记作 $Q_j$。角微分完成后选一致有界的复系数 $c_j$，$\sum c_j\phi_j=1,\ \sum c_jQ_j=0$。固定标号后保持系数不动。置 $q_* =\sum c_jq_j$，$w=\sqrt2(\Re q_*,\Im q_*)$。由

$$
 2\Re(Bq_*)=D'^\top w,\qquad
 2\Im(Bq_*)=-D'^\top\mathsf R w
$$

及 R1-J (9a) 的改进边界式，存在同一 $\epsilon^2$ 如命题 1，满足

$$
 \begin{split}
 |w(0)|^2+\int_0^f J|w'|^2 ds&\le C\epsilon^2,\\
 \int_0^f\left(
     |h'-D'^\top w|_M^2+
     |\alpha-\Omega_0+D'^\top\mathsf R w|_M^2\right)ds
      &\le C\Lambda\epsilon^2 .                               \tag{8}
 \end{split}
$$

为核对初端常数项，$\sum c_j d\phi_j=-A(0)+O(T^{-\sigma})$，因为初端常旋量的缩放协变导数为 $O(T^{-\sigma})$。$h'(0)=O(T^{-\sigma})$，$\alpha(0)=\Omega_0$。故组合 $-2\sum c_j(d\phi_j+A\phi_j+Bq_j)$ 正好给第二行两余量加常余向量 $O(T^{-\sigma})$，后者用 (4) 并把 $T^{-2\sigma}$ 加入 $\epsilon^2$。$2\sigma>1$ 保持总预算。可直接把原投影的积分取至每条线的首割前全部，再对任意 $f$ 截取，故 $\epsilon^2$ 与末图无关。

### 2.3　合并

置 $V=h+df-D^\top w$。由 (8)、$|D^\top w'|_M^2=J|w'|^2$ 及 $\chi D^\top=D'^\top$，

$$
 \int |V'|_M^2\le C\Lambda\epsilon^2,\qquad
 \int |\chi V|_M^2\le C(e_f+\Lambda\epsilon^2),\qquad
 q(0)\le C(|df|^2+\epsilon^2).
$$

先用 (5)(6)，再将 $h+dF_\tau$ 写作 $D^\top w+V-(u/f)df$。最后一项用 §2.1 末式，(7)(8) 即得 (3)。此证明没有对 $V(f)$ 施加任何条件。相同计算对 $\tau f$ 截面的法丛联络 $\zeta_\tau$ 给

$$
          \int_0^f |\zeta_\tau|_M^2ds
                      \le C(e_f+\Lambda|df|^2),                \tag{9}
$$

因为改切只加 $(u/f)\chi df$，把生成向量改作 $fK$ 又加 $d\log f$。证毕。


## 3　用真实接收零面支付扭量和角梯度

在任一光滑正则开角集 $U$ 取 $0\le\eta\le1$ 光滑内支截断。$\vartheta_f$ 为 $s=f$ 的另一未来零法膨胀，该法向同初始归一的 $K$ 配成 $-1$。写 $P_\eta=\int\eta^2 J(f)(\vartheta_f)_+dA_0$。有

$$
   \int_U\eta^2\left(e_f+|df|^2\right)dA_0
     \le C\left[P_\eta+\int_U (|d\eta|^2+T^{-2\sigma}\eta^2)dA_0
                    + \left|\int_U\eta^2 f \operatorname{Ric}_h(\nu,\nu)dA_0\right|\right].
                                                                  \tag{10}
$$

这是 [主组 R2-J (11)](../OP56-025-GPT标准轮-20261227/R2-J.md) 的局部用法。初始 Gauss 项如 [R1-E §2](R1-E.md)，写 $B=-\Theta(0)$，
$d=b(0)-f\det B\ge c(1-fb(0)+|\widehat B|^2)$，则 $\vartheta_0-f\mathcal K_0=d+f\operatorname{Ric}_h(\nu,\nu)+O(T^{-\sigma}\sqrt d+T^{-2\sigma})$。乘 $\eta^2$ 分部，$|1-2fb(0)|\le1,\ |Z_f|\le C\sqrt{e_f}$，初端扭量 $O(T^{-\sigma})$，Young 吸收即 (10)。直接使用最后一项 $\le CT^{-\sigma}\int\eta^2$ 足够。该估计常数与角支集的形状无关，代价是实在的角 Dirichlet 积分。

设 $\lambda\ge1$，在 $U$ 有 $\Lambda\le\lambda$。初架在固定角图上取得 $\Omega_0$ 及其外微分一致有界。令 $0\le d_0\le1$ 为另一角截断，$\eta=1$ 于其支集。则由 (3)(4)(9)(10) 及 $dA_\tau=J(\tau f)dA_0$，

$$
\begin{split}
 \int_0^1\!\left[
 \int_{\mathrm{supp}\,d_0}(|\Omega_{F_\tau}|^2+|\zeta_\tau|^2)\,dA_\tau
       +\int|d d_0|^2\,dA_\tau\right]d\tau
 \le C\lambda\left(1+P_\eta+
       \int(|d\eta|^2+|d d_0|^2)dA_0 +\lambda^2/T\right).             \tag{11}
\end{split}
$$

左边全部范数相对于真实截面，右边全部角导数在固定初端。初端曲率二形式若按坐标积分有统一总变差。若将 $2\Omega_{F_\tau}$ 与初架参照联络相减，(11) 仍成立。故这直接给出 [R11-B (7)](../OP56-025-GPT标准轮-20261227/R11-B.md) 中屏幕旋转及截断项，时间参数取 $\tau$。这是角积分量，不是 [R11-R (3)](../OP56-025-GPT标准轮-20261227/R11-R.md) 所用逐层上确界。角片可有任意许多分支，只要右侧截断费已支付。若闭屏全域正则，可用有限张初端角图，无边缘损失。

### 3.1　接在实际固定内点的出射锥

取物理内部点 $y$，向未来用初频一的零锥 $N_y$，仿射参数 $t$、角标 $\omega$。只需一族正则真首达交点，各条入射生成线上第一相遇，两侧均无割无焦且横截。记出射切向为 $\ell$，入射物理切向为 $K_{\rm ph}$，$w=-g(K_{\rm ph},\ell)>0$。则交面上 $\vartheta_f$ 是物理 $\theta_\ell$ 乘 $T/w$，因切面在 $N_y$ 内而缩放度量为 $T^{-2}g$。若 $t\le N$ 则 $\theta_\ell\le 2/t$，出射面积元至多 $t^2d\omega$。所以

$$
                 P_\eta\le {2N\over T}\int_{\rm 所用角} {d\omega\over w}.       \tag{12}
$$

对原初半径 $R\in[T,2T]$ 的首达族，在每条固定出射线上有 $\partial_R t=N_0/w$，$N_0=|\nabla_\Sigma r|^{-1}\asymp1$。这由初端相位法向和首达图微分得。$t$ 单调，含非正则交点时只在正则参数取导并积分，故

$$
         \int_T^{2T}P_\eta(R)\,dR\le C N^2/T .                    \tag{13}
$$

对任意所选分支和全部截断有效，所用角可以随 $R$ 移动，所求相遇在每条出射线上须是先后有序的首次相遇。无需出射全天球均通到出口；若为局部无焦浸入，则按出射角计重，并只取每标签一条首达。(11) 的边缘代价与 (13) 无关，单由面积大并不能控制它。

### 3.2　严格区分相位标签和真正角传播

若所用入射初角含固定圆盘、全盘至出射接缝正则、$J(f)\ge T^{-m}$，并且 $P_\eta\le1$，(11) 为 $O_m(\log T)$。若只有尾角半径 $T^{-k}$，把截断以该尺度缩小，二维 Dirichlet 代价仍为常数；但 [R11-B (9)](../OP56-025-GPT标准轮-20261227/R11-B.md) 的主项是末截面**实际面积**，损失不能删。若截断仅能在所有互不交的小盘上分别建立，右侧也不能在不计盘数时直接相加。$F_\tau=\tau f$ 改了仿射标定。若与真实双零初值改动相接，必须相应核对短向厚度、法向归一、角标和真实双侧发展的共同范围。


## 4　锥顶改进。去掉上一轮局部版本的近焦对数条件

13:53 UTC 回查主组最新稿，发现 [R11-B §5](../OP56-025-GPT标准轮-20261227/R11-B.md) 的实际屏幕积分界与本稿 (11) 同类，并已由该组纯几何极小值去掉部分对数损失。以下改用其上游 [R10-B §§7–8](../OP56-025-GPT标准轮-20261227/R10-B.md) 的 (27)(31)，得到对**真实顶点**的加强。目的是恢复 [R1-E §5](R1-E.md) 中的未知初影。仍在初端半径缩放为一的单位下。

在真实过去锥的一张光滑初始开片 $S$ 上，每条线到同一内点 $q$，$s=f(y)$。各线在 $f$ 前无割无焦，且从初始点到 $q$ 无点共轭。初始 $c\le b(0)\le C$。使用 R10-B 的符号时以本稿 $\mathsf R$ 表其九十度旋转，以 $J$ 表其面积倍率。初始正交角标下，$S_0=2b(0)$。取初始参考角联络 $A$，使未改切的 $\mathfrak t_0^0=O(T^{-\sigma})$，如用初始真屏幕的联络。对固定初始余向量 $\beta$，写

$$
 u_\beta=D^{-\top}(h+\beta),\quad
 \mathfrak a_\beta=u_\beta',\quad
 \varkappa_\beta=D^{-\top}(\alpha-A)+\Theta\mathsf R u_\beta,\quad
 \mathfrak t_\beta=\mathfrak a_\beta+\mathsf R\varkappa_\beta .
$$

在 R10-B 使用常旋量参考架时，若 $A$ 与上述初架有 $O(T^{-\sigma})$ 差，仍可原样保留其 $A$。以下仅需其初始小量。逐线有

$$
 {\cal W}(s,\beta)
 =\int_0^s J|\mathfrak a_\beta|^2 d\lambda
       +b(0)\left|\beta+{\mathfrak t_0^0\over 2b(0)}\right|^2
 ={\cal W}_*(s)+{J(s)\over4b(s)}|\mathfrak t_\beta(s)|^2 .            \tag{14}
$$

确实 $\mathfrak t_\beta=\mathfrak t_0+2bD^{-\top}\beta$（第一项指该时刻未改切），而 R10-B (27) 给 $\partial_\beta{\cal W}=JD^{-1}\mathfrak t_\beta$，直接完成平方即可。极小值随 $s$ 非减，因每个固定 $\beta$ 的能量非减。以上代数只用单条线。极小值的角积分才使用两枚常旋量预算。沿用 [R1-J §11.1](../OP56-025-GPT标准轮-20261227/R1-J.md) 真强凸支撑片时，可先在完整光滑强凸逼近球上用 R10-B (33)，再在任意紧子片和距终点有正余量的段取极限。这里初始二基形在所用片有统一界，逼近面全域需统一向内负膨胀、面积 $O(1)$、位于固定 AF 缩放环带。R1-J 的初端常旋量完成平方及 (33) 在所用片积分只需这些条件，其他片的能量为非负。保留 Witten 方程第二行只需各固定紧片的光面极限，如 R10-B §1。也可以把 $\int_S{\cal W}_*(f-)\,dA_0\le C/T$ 直接作为下式的明确上游输入。

**命题 4。** 在每条上述顶点线，

$$
 \boxed{\quad e_f+b(0)\left|df+{\mathfrak t_0^0\over2b(0)}\right|^2
                              ={\cal W}_*(f-).\quad}              \tag{15}
$$

**证明。** 取 $\beta=df$。末端 $D(f)=0$，$D'(f)$ 可逆，$h(f)=-df$，故 $u_{df}$ 光滑有界直至端点，常数可依单线。记 $d=f-s$，则 $J=O(d^2)$，$b=1/d+O(1)$，$\Theta=-I/d+O(1)$；平行架联络 $\alpha$ 用初始标号读出至 $f$ 仍光滑，故 $\varkappa_{df}=O(1/d)$。因此 (14) 末项是 $O(d)$，趋零。左侧积分由 $\mathfrak a_{df}=D^{-\top}(h'-\chi(h+df))$ 恰为 (2)。逐线先取极限即可，无需控制 $D'(f)$ 或其条件数。证毕。

所以只要已取得上述角积分预算，便有

$$
                  \int_S(e_f+|df|^2)\,dA_0\le C/T .               \tag{16}
$$

不要求整张过去锥的闭性，也不要求点面积的下界。与 R1-E §5 中的 $\int(H+|\widehat B|^2)\le C/T$ 配合，局部版本的 $B_*$ 可直接置为 1，删去该节第三条假设，物理摆幅只需 $a\gg\sqrt{\log T}$。这同时规避了极小点面积处的角积分问题。未由此得到角盘的统一内径，也没有把随顶点变化的局部调和修正当作一份共同初值。


## 5　有光滑接收零管时，无需初角截止的实际倾斜估计

现取 [R9-O §§1、3](../OP56-025-GPT标准轮-20261227/R9-O.md) 的外零管 $N$ 和其全部假设。用 AF 端初球 $S_T$，不必假定 $N$ 仿射完备。$Y_T$ 为全部从初球割前正则抵达的角，$f$ 是按 $T$ 缩放后的实际入射仿射长，$P(T)$ 仍为**物理量**，按 R9-O 规定的归一取接缝处另一未来向膨胀正部的面积积分。初角取缩放初始实球的面积 $dA_0$，沿线一切量按 §4 的缩放。则有

$$
 \boxed{\quad
 \int_{Y_T}\big(e_f+|df|^2\big)\,dA_0\le {C\over T}(1+P(T)).
 \quad}                                                       \tag{17}
$$

这里 $df$ 为正则片上的真实分支导数，未声称可以将 $f$ 零延拓后取分布导数。$Y_T$ 的分支数、角内径和此集合的边缘长度均不入右端。

**证明。** 凡旋量二行记号以下完全照 R10-B §§1、7，特别 $w$ 的正负按该文。取 R9-O §3.3 在接缝内壁上规定零投影、在初球规定常旋量第一行的两列解。其 (13) 的交叉项用 Young 吸收，能量和初始第二行偏差平方在缩放单位下合计至多 $C(1+P(T))/T$。在每个正则内段压图极限同时保留 R10-B (1)，因 R9-O §3.1 的压图在该段有同样严格类空余量及 $C^1$ 误差，故 R10-B (29) 的实二行恒等式适用。终迹按 R9-O (10) 后的末段条带估计取极限，内壁留下的直线可明确写出如下。

用平行标架中 $K=(1,0,0,1)$ 和 Pauli 表示，写 $u=u_{df}(f)$，$u_{\mathbb C}=u_1+i u_2$。接缝另一未来法向正是 $N$ 的生成方向，按与 $K$ 配对 $-1$ 标定为
$$
 L=\tfrac12(1+|u|^2,2u_1,2u_2,|u|^2-1),\qquad
 P(L)=\tfrac12
 \begin{pmatrix}|u|^2&\overline{u_{\mathbb C}}\\u_{\mathbb C}&1\end{pmatrix}.
$$
这里 $P(X)=(X^0I+\alpha(X^{\rm sp}))/2$。边界条件 $P(L)\Psi=0$ 因而给第二行 $v(f)=-u_{\mathbb C}\,u_0$，$u_0$ 为第一行，$|u_0|=1$。所以 $\mathbf w=(\Re(vu_0^*),\Im(vu_0^*))$ 满足 $q(f)=u_{df}(f)+\mathbf w(f)=0$。代 R10-B (29)，即
$$
 {\cal W}(f,df)
 =\tfrac12\int_0^f J\big(|\mathbf w'|^2+|\epsilon|^2+|R_{\rm rot}|^2\big)ds
   +b(0)\left|\mathbf w(0)-{\mathfrak t_0^0\over2b(0)}\right|^2 . \tag{18}
$$
右侧是 R10-B (2) 中二行能量的一部分，加初端 $O(T^{-2\sigma})$ 误差。对正则紧集耗尽即可，因由同一批解取弱极限，所有片的总能量只算一次。由 (14) 的左式即得 (17)。证毕。

若 $N$ 仅能在一侧局部选取，R9-O 的类空有界域和内壁耗尽仍需另外构造。(17) 没有给出这样的 $N$。也没有仅由分支梯度预算推出零间隙的全角光滑化。

## 6　真正双支自割。初角三阶矩及带初始开角的实际切口

以下取 [R3-J §§4、5、8](../OP56-025-GPT标准轮-20261227/R3-J.md) 允许的每个半径 $T$ 的初球，全部位于尺度 $T$ 的固定 AF 环带。令 $Y$ 为正则双支初割角，要求恰有两支抵达且两支均未焦；$f$ 为相应本支仿射长除以 $T$。每个交点的两个原像均计。令 $\delta=(1-f)_+$，$\alpha_0$ 为这两条线在初端渐近标架所读两空间单位方向之间的角。置 $\lambda=\sin(\alpha_0/2)$。这两个初方向位于不同初点，比较用同一渐近标架规约。则

$$
 \int_Y\delta^3 dA_0\le C/T,\qquad
 \int_Y \lambda^2 (e_f+|df|^2)\,dA_0\le C T^{-1/3}.              \tag{19}
$$
另有
$$
 \int_Y \delta^2\lambda^2(e_f+|df|^2)\,dA_0\le C/T .              \tag{20}
$$

### 6.1　初角三阶矩

回到 R3-J §4.2 (14)，取该稿 §8 的初球精确投影。由 $\sqrt J$ 凹，$\int_0^f J^{-1}dt\le f/\sqrt{J(f)}$。保留 Cauchy–Schwarz 中的整个权，原稿 (15) 的两项误差平方之和 $E_{\rm pos}^2$ 实际满足
$$
 \int_Y E_{\rm pos}^2 \sqrt{J(f)}\,dA_0\le C/T .
$$
这里 $E_{\rm pos}$ 对**单支**读出，含该支两矩阵 $P_i,\Phi_i$ 对各自平直行进矩阵的误差。在 $E_{\rm pos}$ 小于固定小数时，R3-J (37)(38) 和 $\det P_i$ 离零给 $\delta\le C(E_{\rm pos}+T^{-\sigma})$。因为该文的 $Z_C$ 用任一本支矩阵即可计算，故此处无需另一支的 $J(f)$ 作权。大误差时用 $0\le\delta\le1$。因而
$$
                  \int_Y\delta^2\sqrt{J(f)}\,dA_0\le C/T .         \tag{21}
$$

为换到初始面积，需要写清 R3-J (20) 中的常数。取该段的矩阵 $P,H,F$ 和逐线能量 $\epsilon_0^2$，满足 $\int\epsilon_0^2 dA_0\le C/T$；$P$ 为二维相似矩阵，此处与上段旋量矩阵 $P_i$ 区分。若 $d=1-t>0$，在 $\|D-dI\|\le d/2$ 的连续起始区上，$\sqrt J\asymp d$。故
$$
 \|P-I\|\le C\epsilon_0/\sqrt d,\qquad
 \int_0^t |F D|\,du\le C\epsilon_0 .
$$
对 $\delta>A(\epsilon_0+T^{-\sigma})$ 的线，$0\le t\le f$ 时第一式右端可由取大常数 $A$ 压到 $1/2$ 以下。用 $D'=P^{-1}(H+FD)$、$|H+I|\le C(\epsilon_0+T^{-\sigma})$ 和 $\int_0^t(1-u)^{-1/2}du\le2$，得到整个起始区上
$$
               \|D-(1-t)I\|\le C(\epsilon_0+T^{-\sigma}) .
$$
再增大 $A$，闭合至 $f$，故 $\sqrt{J(f)}\ge c\delta$。其余线 $\delta^3\le\delta^2\le C(\epsilon_0^2+T^{-2\sigma})$。代入 (21) 得 (19) 第一式。对 $f>1$ 的超出部分，初始膨胀的 Raychaudhuri 上界已给 $f-1\le CT^{-\sigma}$。
