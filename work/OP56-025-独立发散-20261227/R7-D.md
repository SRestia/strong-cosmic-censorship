# R7 D　把真实相位的无权端点移到有漂移的双 Lipschitz 流盒

UTC 2026-12-27 18:14 起。按 [原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)，只在物理内侧用真空。接 [R6-D §§6–7](R6-D.md)。本轮发现 [主攻 R15-P §§1–4](../OP56-025-GPT标准轮-20261227/R15-P.md) 已从真实负膨胀相位得到直顶端点。下面取相同的真实相位，在漂移图上同时拿掉时钟和度量的所有对数。与 R15-P §§5、7 在不同条件下适用。这里不假定物理顶面积散度是测度，也不要求流盒能作二阶变换。

## 1　结论和条件

沿用 [R13-P §5](../OP56-025-GPT标准轮-20261227/R13-P.md) 的一般类时横截、记号和 (17)。零顶 $r=0$，正深内侧 $C^0\cap W^{1,2}$ 至顶，$G=\sqrt{|\det g|}g^{-1}$，$A=G^{ij}$ 一致正定，$B=G^{ri}$，$C=G^{rr}$，底坐标 $x=(v,y^1,y^2)$。令
\[
 B_0=\mu Y,\qquad \mu=B_0^v>0,\qquad Y=(1,\alpha),
 \quad \Xi(v,z)=(v,\varphi_v(z)),\quad \partial_v\varphi_v=\alpha(v,\varphi_v).
\]
方向和密度连续，$\Xi$ 双 Lipschitz，$q=\operatorname{div}Y\in L^1$。本稿先加一项
\[
 k(z)=\int_I q_-(v,\varphi_v(z))\,dv,\qquad
                      \mathcal M_z k\in L^1_{\rm loc}.             \tag{1}
\]
$\mathcal M$ 为局部球极大算子。取稍大内时间窗 $I$，在角盘留余量。(1) 例如允许 $k\in L\log L$，特别包括 $q_-\in L^p$，$p>1$。这里测的是归一方向的二维速度散度，$\operatorname{div}(\mu Y)$ 不在条件内。甚至也可在本稿 §6 所给更弱的组合条件下使用。

设 $T$ 为 R15-P §1 的有界时钟，真迹 $h$ 按标号几乎处处时间非减，令 $e=-T_r$，$E=1+\int e^2 dr\in L^1$。各所用阈值取真实正深 $R$，低侧填零。保留该稿 (1) 和真实零面条件，即
\[
 D=\{R>0\},\quad
 X_R=B(R)-A(R)D_xR,\quad
 \operatorname{div}(\mathbf1_D X_R)\le0,\qquad
 2B(R)D_xR=C(R)+A(R)[D_xR,D_xR]                               \tag{2}
\]
后式在 $D$ 上几乎处处。$R$ 一致 Lipschitz。未遇下截口，照 R15-P §1 缩盘和取阈值即可。一切空间导数和散度均在原底计算，标号仅用来搬运有界资料、积分和选球。

**定理。** R15-P 命题 P15.1 在上述条件下成立，高低集与连通性都在 $z$ 标号读取。即若 $b_0<b_1$，则对几乎每个在 $I$ 内几乎处处满足 $h(v,\varphi_v(z_0))\le b_0$ 的 $z_0$，不能有逼近该点的开高支序列，各支直径有统一正下界，且各支上同一时间窗内 $h\ge b_1$ 几乎处处。

在普通全回返、有共同负盘和连续搬运面积的情形，按 R13-P §9 及 R15-P §4 的条件，若有严格面积增加，则该稿 (12) 的实初相无权积分发散。这里没有证明任意时钟版的 [R4-L 定理 1](R4-L.md)。真实相位的非正膨胀是 (2) 的来源。

## 2　两组可以跨角尺度一次付清的误差

以下内盒可缩小，固定足够小的 $s_0$，角尺度 $s$ 走几何列 $s_i=s_0 L^{-i}$，$L$ 为下文固定大常数。所有资料先在稍大内盘作局部延拓或限制。令 $Z_0=(A_0,\mu,\alpha)$。由迹定理和取值的统一紧性，$Z_0\in H^{1/2}$。置
\[
 b(x,r)=C_*\int_0^r |\partial g(u,x)|\,du,\qquad
 P_s(x)=\sup_{0\le r\le r_*}
                 \left(\frac{b(x,r)}s-\varepsilon\frac{r}{s^2}\right)_+ .
\]
常数 $C_*$ 可统一控制度量系数误差，$\varepsilon>0$ 稍后取小。则
\[
    \sum_s P_s(x)\lesssim_\varepsilon \int_0^{r_*}|\partial g|^2\,dr .
                                                                    \tag{3}
\]
事实上对二进深度 $d$ 记 $b_d=b(x,d)$，在 $d/2<r\le d$ 只需算 $s>\varepsilon d/(2b_d)$ 的 $b_d/s$ 之和，至多 $C_\varepsilon b_d^2/d$。再分带作一维 Cauchy 和几何卷积即可。端深不是二幂时用截平的积分。此处避免了将同一径向平方积分按角球面积除过以后再取极大函数。

取足够大的固定整数 $N$，可用 24 或更大。令
\[
 H_d(x)=d^{-1}\dashint_{|x-x'|<C d}|Z_0(x)-Z_0(x')|^2 dx',\qquad
 V_s(x)=\sum_{j\ge0} 2^{-j} H_{2^j s}(x).
\]
用紧支半阶延拓，$\sum_s\int V_s\lesssim\|Z_0\|_{H^{1/2}}^2$，直接由差商积分和几何和。固定标号中心 $p$，记 $c(v)=\varphi_v(p)$，$w_s(y)=(1+|y-c(v)|^2/s^2)^{-N/2}$，$Z_s(v)$ 为在 $(v,c(v))$ 的三维尺度 $s$ 光滑平均。记 $u_s=|Z_0(v,y)-Z_s(v)|$。在固定内管中有
\[
 \int w_s\left(\frac{u_s^2}s+s|Z_s'|^2\right)dy
 \lesssim \int (1+|y-c|/s)^{-N+6} V_s(v,y)dy .                 \tag{4}
\]
为看此式，在 $|y-c|\le 2^j s$，两项均由 $C2^{4j}H_{2^j s}(v,y)$ 控制。导核均值为零，沿 $c$ 微分只用速度有界。称右侧的较缓尾权为 $w_s^+$。下文的 $O(s^{N-4})$ 远处误差可以统一放宽到 $O(s^4)$。

## 3　运动测试和一个有界时间乘子

取时间段 $J$ 长 $\ell$，$\eta(v)=\ell^{-1}\eta_0((v-t)/\ell)$，$\eta_0\ge0$ 光滑内支、积分一。设在 $J$ 内 $D$ 按标号递增，且最晚层在标号 $B_{L s}(p)$ 占比至多 $\epsilon_0$。此处允许用一共同标号可测集包含几乎所有层的 $D$，该集占比满足同一界。$L$ 先按双 Lipschitz 常数选大。再假定 $B_s(p)$ 在各层有一共同正测活动标号子集，不要求比例下界与 $s$ 无关。记
\[
       U_s=s^{-2}\int\eta\int_{\varphi_v B_s(p)} R(v,y)\,dy\,dv.
\]
低占比和 $R$ 的 Lipschitz 性给 $R(v,y)\lesssim s+|y-c(v)|$。写 $Z_s=(A_s,\mu_s,\alpha_s)$，$H_s^{\rm ang}=P(\alpha_s)^t A_sP(\alpha_s)$，其中 $P(\alpha)\xi=(-\alpha\cdot\xi,\xi)$。此矩阵在固定正定紧集内。

### 3.1　不微分流盒的空间测试

选 $a$ 大于流盒的 Lipschitz 常数的两倍，取 $L>4a$。令 $S\subset B_{a s}(p)$ 为包含这些标号中全部活动部分的末层集合，$|S|\le C_L\epsilon_0 s^2$。可用时间本质并按非减代表读取。定义
\[
 \psi(v,y)=\delta w_s(y)+
  s^{-2}\int_S K_{H_s^{\rm ang}(v)}
             \left(\frac{y-\varphi_v(z)}s\right)dz .              \tag{5}
\]
$K_H$ 为二维 $-H:D^2$ 基本解加常数后乘固定内球帽，截前在帽支撑上非负。取伸缩使 $-H:D^2 K_H=\delta_0+e_H$，$e_H$ 光滑一致有界且在固定环内。核、参数导数至多对数，空间一阶至多 $C/|x|$，全部紧支。注意 $K_H$ 的参数与上文 $H_d$ 差商函数没有关系。给定固定小 $\delta>0$，再选 $\epsilon_0$ 足够小，则
\[
 \begin{split}
 &\delta w_s\le\psi\le2\delta w_s,\quad
     |D_y\psi|+|Y\psi|\lesssim w_s/s,\\
 & H_s^{\rm ang}:D_y^2\psi\le
    -c s^{-2}\mathbf1_D\mathbf1_{\varphi_v B_s(p)}
                           +C\delta s^{-2} w_s.                   \tag{6}
 \end{split}
\]
确实，标号推前密度一致双界，核的正卷积由 $C\epsilon_0(1+|\log\epsilon_0|)$ 控制，支在固定倍角球，故可被 $\delta w_s$ 控制；最后一式只取 $S$ 上推前密度的下界。常数 $c,C$ 与 $\delta$ 无关。一阶导数由局部可积核直接给出，时间微分沿每个搬运点进行，弱式可先平滑核再取极限。

权 $w_s$ 自己的运动导数含 $\alpha(v,c(v))$，不能靠单点速度作平方估计。因此在 (5) **实际取帽中心**
\[
         c_*(v)=\dashint_{B_s(p)}\varphi_v(z)\,dz
\]
代替 $c(v)$，在 (4) 的平滑中心、下文所有权中也作此替换。$|c_*-c|\lesssim s$，相应的尾权和常数可比，(4)、(6) 不变。这样
\[
    \int\frac{|Y\psi|^2}{w_s}\,dy
       \lesssim s^{-2}\int w_s u_s^2\,dy+s^2 |Z_s'|^2 .           \tag{7}
\]
权项用 $c_*'$ 是速度的标号平均。核项的速度差为 $\alpha(v,y)-\alpha(v,\varphi_v z)$，两端各减 $\alpha_s(v)$，用紧支可积核的 $L^2$ 卷积估计和标号变换。右端角积分取稍大固定管。以后实际测试另乘空间光滑帽 $\zeta$，在固定内标号管 $\Xi(J\times W)$ 上为一，支在稍大实际内盘，$W$ 是包含全部小球、外边离中心有定距的固定标号盘。正尾在管外均为 $O(s^N)$。

### 3.2　归一乘子

在该内标号管置
\[
    m(v)=\int_{\varphi_v W}\mathbf1_D\psi\,dy,\qquad
    f(v)=\int_{\varphi_v W}\mathbf1_D Y\psi\,dy .
\]
$m$ 对固定测试有正下界，由共同活动子集及尾权正性。$|f|/m\le C_\delta/s$。按时间用右连续代表，有
\[
 m'=f+\beta,\quad
  m(u)\le D_* m(v)\ (u<v),\quad
 |\beta|(J)\lesssim s^2+\int_W w_s^0(z)\int_J q_-(v,\varphi_v z)\,dv\,dz ,
                                                                    \tag{8}
\]
其中 $w_s^0=(1+|z-p|^2/s^2)^{-N/2}$。$D_*$ 与 $\delta$ 无关。事实上，$J_v(z)=|\det D_z\varphi_v|$ 具有双界，并按分布 $\partial_v J_v=q(v,\varphi_v z)J_v$，这是将 $\operatorname{div}Y=q$ 作用在流盒逆像的 Lipschitz 测试后的普通换元。故几乎每线有绝对连续代表，其总变差按该线 $q_-$ 的积分加常数控制。在 $m$ 的标号表达中，活动指标各线最多增加一次，$\psi(v,\varphi_v z)\asymp\delta w_s^0(z)$。这就给 (8)。

存在 Lipschitz 函数 $1\le a(v)\le M_*=2D_*+2$，满足
\[
 |a'|\le M_* |f|/m,\qquad
 \int_J (a f+a' m)_+\,dv\lesssim s^2+|\beta|(J).               \tag{9}
\]
证明如下。取 $\log a$ 为速度 $-f/m$ 在区间 $[0,\log M_*]$ 的反射轨道。即内点照此速度，两端删去朝外部分。可从逐段常速度逼近取得，或每到一端后用单边运行极值至下一端，交替仅有限次，因为总路长有限。写 $a f+a'm=l-r$，$l,r\ge0$ 分别仅在 $a=1,M_*$ 活动。按测度
\[
                   d(am)=a\,d\beta+(l-r)dv .
\]
每次由最后下端到下一次首达上端的过渡内，$M_* m(v)-m(u)\ge (M_*-D_*)m(v)$，故 $m(v)$ 由该过渡的 $|\beta|$ 控制。首个上端若没有此前下端，直接用 $m\lesssim s^2$。在从首达上端到下一下端之间 $l=0$，$r$ 积分至多初值 $M_* m(v)$ 加这段的 $M_*|\beta|$。各段总计给 $\int r\lesssim s^2+|\beta|$，再整体计 $\int l$ 即得 (9)。端点原子计入相邻一段或两段都只改变常数。这一步不损失 $m$ 的下界倒数。

由 Cauchy，式 (9) 还给
\[
            |a'|^2 m\lesssim\int_{\varphi_v W}\mathbf1_D
                                       |Y\psi|^2/\psi\,dy .        \tag{10}
\]
该式使未知时间变速不会另要通量的时导数。

## 4　每个活动时间段上的收缩

### 4.1　斜率及测试导数

因 $Y R\ge c|D_xR|^2-C b(x,R)$，沿标号积分再把 $Y R$ 交给时间截断，
\[
 s^{-1}\int\eta w_s |D_xR|^2\,dy\,dv\lesssim
    s^2/\ell +\int\eta w_s b(x,R)/s\,dy\,dv .                    \tag{11}
\]
此处先用标号权 $w_s^0$ 和 $dv\,dz$，再由 Jacobian 双界换元。时间截断费用用 $R\lesssim s+|y-c|$。若在固定内标号管外需估计斜率，直接用一致 Lipschitz 界及远处 $w_s=O(s^N)$。还因 $C_0=0$（这里的 $C$ 是 $G^{rr}$），
\[
         |YR|\lesssim |D_xR|^2+b(x,R).
\]
令 $\Theta=a\psi$。在以下配对中，支在 $D$ 内的 $Y\Theta$ 满足
\[
   s\int_{\varphi_v W}\mathbf1_D |Y\Theta|^2/w_s\,dy
                          \lesssim_\delta\int w_s^+ V_s\,dy.       \tag{12}
\]
这正是 (4)、(7)、(10)。$|D_y\Theta|+|Y\Theta|\lesssim_\delta w_s/s$ 也成立。

### 4.2　主部

对 (2) 用 $\eta\zeta\Theta\ge0$ 测试。时间帽导数作用到有界的整个通量，费用 $O(s^2/\ell)$。固定空间帽导数或内标号管外所有项的绝对积分为 $O_\delta(s^{N-1})$。在管内有
\[
 \int\eta\mathbf1_D\mu_s Y\Theta\,dy\,dv
          =\int\eta\mu_s(af+a'm)\,dv
       \lesssim \ell^{-1}(s^2+|\beta|(J)).                       \tag{13}
\]
$\mu_s$ 与 $\mu$ 之差由 (4)、(12) 以 $C_\delta\int\eta w_s^+ V_s$ 支付。$B(R)-B_0$ 只付 $C_\delta\int\eta w_s b(x,R)/s$。

令 $P=P(\alpha)$，$e_v=(1,0,0)^t$，则 $D_x u=P D_yu+e_v Yu$。分解
\[
 A(R)[D_xR,D_x\Theta]
                =H_s^{\rm ang}[D_y R,D_y\Theta]+\mathcal E .
\]
这里和以下所有内管的 $\mathcal E$ 均只在 $D$ 中需要。由有界性有
\[
 |\mathcal E|\lesssim
       (u_s+b(x,R)) |D_xR|\,|D_y\Theta|
     + |Y R|\,|D_y\Theta|+|D_x R|\,|Y\Theta|.
\]
以 (4)、(11)、(12) 及 $|D_xR|\lesssim1$ 控制，积分的总费用至多
\[
 C_\delta\left(s^2/\ell+\int\eta(w_s b(x,R)/s+w_s^+ V_s)\,dy\,dv\right).
\]
在主部恢复固定帽 $\zeta$，用 $D_xR=0$ 几乎处处于零集，直接对角分量分部。$H_s^{\rm ang}$ 在该层与角变量无关。故
\[
 -\int \eta\zeta H_s^{\rm ang}[D_y R,D_y\Theta]
    \le -c U_s + C\delta s^{-2}\int\eta w_s R +O_\delta(s^{N-1})
\]
由 (6) 成立。$C,c$ 与 $\delta$ 无关，因为 $M_*$ 已取统一。分部对 (5) 可先在角变量平滑，以 $R$ 一致连续通过。这个计算没有对运动标签取空间二阶导，也没有把正深度度量的一阶导拉到光学图上。

用 $b(x,R)/s\le\varepsilon R/s^2+P_s$，先选 $\delta$，再选 $\varepsilon$。综上对任给 $\vartheta>0$ 有
\[
 U_s\le \vartheta s^{-2}\int\eta w_s R
      + C_\vartheta\left\{s^2/\ell+s^4+\int\eta w_s^+(P_s+V_s)\,dy\,dv
       +\frac1\ell\int_W w_s^0\int_J q_-(v,\varphi_v z)\,dv\,dz\right\}.
                                                                    \tag{14}
\]
$\epsilon_0$ 在 $\delta$ 之后取，(6) 的正尾核下界使反射区间长度与 $\vartheta$ 无关。$S$ 的占比越小也无损失。这个收缩只要最晚层占比小，未要求任一真实角平面上的时间并集稀薄。

## 5　祖先、时间和穿越支

### 5.1　运行分位数

与 R15-P §§2–3 相同，只改为标号球 $Q_i=B_{s_i}(p)$，$L$ 如上。取低值标号 $z_0$ 的密度点，$b_0<b'_0<b_1$。固定内时间窗 $I'\Subset I$，$s_0$ 充分小。沿用该稿的
\[
  \ell_j=s_j^{1/4},\qquad t_j=t+\sum_{i>j}\ell_i,\qquad
  m_j(u)=\max(b'_0,q_0(u),\ldots,q_j(u)),
\]
这里的 $q_i$ 为标号球内 $h$ 的上 $\epsilon_0$ 分位数，必要时截在 $b_1$。$m_j$ 与 §3 的 $m$ 不同。给定 $j\ge1$，若 $d=(m_j(t_j)-m_{j-1}(t_{j-1}))_+>0$，置 $\tau=m_{j-1}(t_{j-1})$。在 $J=(t_j,t_{j-1})$ 上，至少 $\epsilon_0$ 比例的 $Q_j$ 标号持续 $h\ge\tau+d$，而 $Q_i$，$i<j$ 的末层 $h>\tau$ 至多占 $\epsilon_0$。因而 (14) 在 $i=1,\ldots,j$ 均可用同一 $R$ 和时间帽 $\eta$。若 $b'_0$ 以上只需几乎处处阈值，可选 $\tau$ 在两个分位数间的中间三分之一，$d$ 换 $d/3$。真相位可用每个阈值。

令 $\bar E(z)=\int\eta(v) E(v,\varphi_v z)dv$，$[F]_{a,Q}=(\dashint_Q F^a)^{1/a}$。持续高标号上 $d^2\le(\int\eta R)\bar E$。由 Markov 在这些标号中留出共同正比例使 $\bar E\le C[\bar E]_{1/2,Q_j}$，于是
\[
                   d^2\le C U_{s_j}[\bar E]_{1/2,Q_j}.            \tag{15}
\]
这里不用 $R$ 的二阶矩。

### 5.2　收缩求和

将 (14) 中大括号记 $H_i$，另令 $H_0=C$ 固定，足以支付 $U_{s_0}$ 及盘外项。按角环分层，$s_i^{-2}\int\eta w_{s_i}R$ 至多
\[
              C\sum_{h=0}^{i}L^{-(N-2)h}U_{s_{i-h}}
                         +C L^{-(N-2)i}
\]
（远处可用 $R\le r_*$）。取 $\vartheta$ 足小，递推给出
\[
                       U_{s_j}\le C\sum_{i=0}^j L^{-4(j-i)}H_i.   \tag{16}
\]
即递推核乘 $L^{4h}$ 后总和小于 $1/2$ 再用几何展开。对 $d=0$ 不用上述 $R$，(15)–(16) 的合成右端只含资料。记
\[
    G_i(z)=\int_I(P_{s_i}+V_{s_i})(v,\varphi_v z)\,dv ,
    \quad G=\sum_{i\ge1} G_i,\qquad
    G_E=\mathcal M_z\left[(\int_I E(v,\varphi_v z)dv)^{1/2}\right]^2 .
\]
两者局部可积，前者由 (3)、(4)，后者由强 $(2,2)$。扩大盘外可用零延拓。对 $g\ge0$ 写
\[
         \mathcal B_s g(p)=s^{-2}\int
                (1+|z-p|/s)^{-N+6}\,g(z)dz .
\]
积分 $t\in I'$，$J$ 随 $t$ 平移，每个时间点被计至多 $\ell_j$。用 $\Xi$ 双界，$i\ge1$ 时
\[
      \int H_i\,dt\lesssim
       s_i^2\left(\ell_j^{-1}+1+\mathcal B_{s_i}(G_i+k)(p)\right).
\]
按反向 Minkowski 及球极大函数，对 $|x-p|\le2s_j$，
$\int[\bar E]_{1/2,Q_j}dt\lesssim G_E(x)$。以 (15)–(16) 和时间 Cauchy、Young，得
\[
 \int_{I'} d\,dt\lesssim
    s_j\left(G_E(x)+1+s_0^{-2}+s_j^{-1/4}
        +\sum_{i=1}^j L^{-2(j-i)}\mathcal B_{s_i}(G_i+k)(p)\right).
                                                                    \tag{17}
\]
$H_0$ 的费用因 $L^{-4j}/s_j^2\le s_0^{-2}$ 而成立。在 (1) 下，$k$ 的和可用 $C\mathcal M k(x)$ 代替。**不能**把 $G_i$ 的和简单用 $\mathcal M G$ 代替再按局部可积函数求和。

### 5.3　穿越支

现在取 $z_0$ 还为 $G,G_E,\mathcal M k$ 的有限 Lebesgue 点。令 $\rho\downarrow0$，$s_n\in[\rho,L\rho)$。低标号密度和 $s_0$ 的选择保证，对距 $z_0$ 至多 $\rho$ 的 $p$，$m_n(t_n)=b'_0$ 几乎处处。若 $p$ 在开高支内，充分细的分位数至少 $b_1$。对 $j>n$ 累加 (17)，左端至少 $|I'|(b_1-b'_0)$。

若存在穿越支，按 R15-P §3 取一紧路径在 $B_\rho(z_0)$ 内，向某一坐标轴的投影覆盖长 $c\rho$ 的区间。各投影值选路径上的一点 $p$，可取连续参数的首次命中。以轴长度推前为 $\sigma$，则总质量 $\gtrsim\rho$ 且 $\sigma(B_R)\lesssim R$。对 (17) 的 $x$ 取垂直投影轴的射线 $p+u\omega$，$s_j<u<2s_j$ 平均，再按 $\sigma$ 积分。$G_E,\mathcal M k$ 及常数部分按 Fubini 直接给 $O_{z_0}(\rho^2)+O_{s_0}(\rho^{7/4})$，因这些 $u$ 区间不交。

余下对 $i\le n$，$\mathcal B_{s_i}G_i(p)\lesssim\mathcal M G(z_0)$，总费用 $O_{z_0}(\rho^2)$。对 $i>n$ 先求和 $j\ge i$，费用至多
\[
 C\sum_{i>n}s_i\int \mathcal B_{s_i}G_i(p)\,d\sigma(p)
      \lesssim \int (1+|z-z_0|/\rho)^{-N+8} G(z)dz
      =O_{z_0}(\rho^2).
\]
中式对内区用 $\sigma(B_R)\lesssim R$ 积分核，远区再提取衰减。与左端下界 $c'\rho$ 矛盾。定理得证。

### 5.4　返回实际面积

若连续搬运面积严格增加，按 R13-P §§7、9 及 R15-P §4 选层和内盘。反设所测初相积分有限，则 [R4-F (21)](../OP56-025-GPT标准轮-20261227/R4-F.md) 给几乎每个真实相位的平方能量，平均相位一致陡峭。由 P13.5 平均相位在固定早、晚层严格增加，再由 Fubini 选单相位在正面积标号集有严格差。各上水平真实负膨胀给 (2)，真迹在标号上几乎处处非减。R13-P 引理 P13.6 及其 §9 的换标证明给早层开高支通到外圈，并在闭包中含有正面积低标号子集。高低所用时间带可严格夹在相应端层之间，按可数有理层和真实因果顺序传入。由定理矛盾。整个过程与 R15-P 推论 P15.3 相同，只将 P15.1 换成本稿定理。

## 6　按尺度删除高变差标签，只要二重对数

可以把 (1) 放宽为
\[
          \int k(z)\log\log(e^e+k(z))\,dz<\infty .               \tag{18}
\]
这里式内 $e$ 是自然常数。事实上更一般地，对几何列 $s_i$，只需有 $a_i\in(0,1]$ 使
\[
    \sum_i a_i<\infty,\qquad
    \int k(z)\,\#\{i:a_i/s_i< k(z)\le1/s_i\}\,dz<\infty .        \tag{19}
\]
在应用中只用从某一足够小且固定的 $s_0$ 出发的几何列，可再去掉有限前项。取 $a_i=(1+i)^{-2}$ 时，中间带指标满足 $i\ge \log_L(s_0 k)$ 和
$i-2\log_L(1+i)<\log_L(s_0 k)$，其个数至多 $C(1+\log\log(e^e+k))$。

**证明。** 在 (8) 的 $m,f$ 中只积标号 $W_i=W\cap\{k\le1/s_i\}$。流动区域仍按同一标号读取，允许没有内点。$m$ 可为零，定义 $f/m=0$ 于此处，因为 $f=0$。由 $|Y\psi|\lesssim\psi/s_i$，反射速度始终有同一上界，(8)–(10) 的证明照旧，$m(u)\le D_*m(v)$ 亦包括零端。$\beta$ 的右端只积 $W_i$ 上的 $q_-$。在 §4.2 对 **整个** $D$ 继续用 (2)，不将其乘以任何标签指标。仅估计主方向项和 (12) 中 $a'$ 时将积分分开。未纳入 $m$ 的部分直接用 $|a'|\lesssim1/s_i$、$|Y\psi|\lesssim w_{s_i}/s_i$，额外付至多
\[
           C s_i^{-1}\int_{W\setminus W_i}w_{s_i}^0(z)\,dz .
\]
此处用全部一阶通量的有界性即可，主角二阶项仍覆盖整个 $D$。所以 (17) 中 $\mathcal B_{s_i}(G_i+k)$ 可以换成
\[
 \mathcal B_{s_i}(G_i+K_i)(p)+C a_i/s_i,\quad
 K_i=s_i^{-1}\mathbf1_{k>1/s_i}
              + k\mathbf1_{a_i/s_i<k\le1/s_i}.                    \tag{20}
\]
第一项按所有 $i$ 的几何和逐点至多 $Ck$，第二项正用 (19)，故 $\sum_iK_i\in L^1$。将 $G_i+K_i$ 一起按 §5.3 处理。最后的纯数余项在一条射线上总费用至多
\[
             C\sum_{j>n}\sum_{i=1}^j L^{-3(j-i)} a_i=o(1).
\]
这证明 (19) 及 (18)。没有把 $q_-$ 的每点原始密度要求为带权函数，只对整条时间线上的变差作一次角积分。

另有一个完全绕过 $q$ 大小的充分条件。若在内管有正、上下有界的标号质量密度 $b(v,y)$ 满足
\[
         b(v,\varphi_v z)J_v(z)=b_0(z),\qquad
                      b\in L^2_v H^{1/2}_y,                      \tag{21}
\]
则也不需要 (1)、(18)。确实将 $m,f$ 换成以 $b\,dy$ 测量，(8) 中仅有指标第一次增加的费用，$|\beta|\lesssim s^2$。在 (13) 的系数换成 $\mu_s/\bar b_s$，$\bar b_s$ 是 $b$ 的同层空间局部圆盘均值。遗漏项为 $\mu-\mu_s b/\bar b_s$，由 (12) 和
\[
     s^{-1}\int w_s |b-\bar b_s|^2 dy
\]
控制。其估计只用 (4) 的第一项，把三维差商改成二维同层差商，故仍有求和后局部可积的 $G$。全部空间测试保持原样。这个条款不要求 $b$ 有任何时间导数或连续代表，若已知 $D$ 沿标号几乎处处递增，则连 $q$ 本身也不需要用于穿越排除。对实际回返的使用仍核对 P13.5 所需的流和传递假设。

### 6.1　可将二重对数全放到时钟，或两者分摊

取 $0\le\lambda\le1$，$L_2(t)=\log\log(\exp(\exp(1))+t)$。还可只要求
\[
             e^2 L_2(e)^\lambda\in L^1,\qquad
              k L_2(k)^{1-\lambda}\in L^1.                       \tag{22}
\]
度量平方能量仍无额外权。$\lambda=1$ 时方向散度只保留 (17)。实际频率版中同样换成 $\mathfrak e^2 L_2(\mathfrak e)^\lambda$ 即可，按 R4-F (21) 的换元及局部共同常数，平均相位的平方可积仍由无权部分给出。

具体令 $w_j=\log(2+j)^\lambda$，在 (15)、(16) 之后用带权 Young，将 (17) 的 $G_E$ 替换为对 $E_*=1+\int e^2 L_2(e)^\lambda dr$ 作同一运算的 $G_{E_*}$，再加 $C w_j s_j^{-1/2}$，将 (20) 中 $K_i$ 换成 $K_i/w_i$。这是因为 $e<s_j^{-1/4}$ 的部分在 $w_j\bar E$ 中只花 $Cw_j s_j^{-1/2}$，其它部分 $w_j\lesssim L_2(e)^\lambda$。反向 Minkowski 和 $1/2$ 次准范数的带常数三角不等式仍适用。时间 Cauchy 后两项相乘分别配 $w_j$ 和 $1/w_j$，后者不超过 $1/w_i$，对 $G_i$ 及其它已可和项则仅取常数上界。新纯数项乘 $s_j$ 后可和。取 (19) 中 $a_i=(1+i)^{-2}$，每个大 $k$ 在中间带被计至多 $C L_2(k)$ 次，每次有 $w_i\gtrsim L_2(k)^\lambda$，故 $\sum K_i/w_i$ 局部可积。§5.3 不变。

### 6.2　方向散度容许测度

可将 (17) 中的方向散度放宽到 [R13-P 命题 P13.9](../OP56-025-GPT标准轮-20261227/R13-P.md) 的 (39)。令 $J_z(v)=|\det D_z\varphi_v|$ 取 BV 切片，改记
\[
              k(z)=(d_vJ_z)_-(I).
\]
该 $k$ 局部可积，$q\in L^1$ 时与原定义在统一常数下可比。按 P13.9 的切片及流上分部，(8) 中最后一项改用 $(d_vJ_z)_-(J)$ 即可。$J_z$ 与活动指标同时有跃点时，乘积的变差直接按两项各自的变差上界支付，不给测度指定任意指标值。随 $t$ 移动时间窗时，测度的 Fubini 计时仍至多 $\ell_j$。相应的 (18)、(19)、(21)、(22) 及真实回返推论都保持。只在 (21) 单独用来证明穿越排除时，$D$ 的单调传递若已另有来源，则本节的 BV 切片可免。

## 7　无权且不测方向散度大小。仅用 Jacobian 的角或时间平均振荡

这里穿越命题仍须 $D$ 标号单调，(2) 不变。记流的正 Jacobian 为 $J(v,z)$，$J,J^{-1}$ 均本质有界。为免与时间段混淆，本节时间段记为 $I_j(t)=(t_j,t_{j-1})$。在稍大内角盘定义
\[
 \begin{split}
 D_s^y(p)&=\int_I \dashint_{B_s(p)}
          |J(v,z)-J_{B_s(p)}(v)|^2 dz\,dv ,\\
 D_s^t(p)&=\dashint_{B_s(p)}\int_{I_0}
          \dashint_{|v-u|<2s^{1/4}}|J(v,z)-J(u,z)|^2 du\,dv\,dz .
 \end{split}                                                       \tag{23}
\]
$I_0$ 为含移动时间段的内窗，外窗稍大。若 $D=D^y$ 或 $D^t$ 之一在每个所用内盘满足
\[
        \lim_{n\to\infty}\sup_p\sum_{i\ge n} D_{s_i}(p)=0,          \tag{24}
\]
则 §1 定理在双无权下成立。尺度列中有限前项可略，改 $s_0$ 为同一列的某一项无影响。特别若 $J$ 在单一变量上有一致的平方 Dini 连续模，即 $\int_0^1\omega(r)^2 dr/r<\infty$，另一变量仅需可测。例如任意 Hölder 指数、或 $\omega(r)\lesssim |\log r|^{-1/2-\epsilon}$ 即可，不用 $J$ 在两个变量同时连续。实际面积推论仍保留连续搬运面积及 P13.5 的传递假设。

**角振荡。** 在 (8) 的标号积分中把 $J(v,z)dz$ 改成 $dz$，即固定质量，正变差只剩活动指标，各线至多一次。(12) 仍按等价的测度使用。在 (13) 的标量系数取 $\mu_s(v) J_{B_s(p)}(v)$。遗漏项用 (12) 和 (4)，另付
\[
          C s^{-1}\int\eta\int_W w_s^0
                      |J(v,z)-J_{B_s(p)}(v)|^2 dz\,dv .
\]
如同 (4)，在角环 $L^{h-1}s\le|z-p|<L^h s$ 上扩大平均盘至 $B_{L^h s}$，均值误差至多损失面积比 $C L^{2h}$。因此在 (17) 中去掉 $k$，代价为给 $s_i\mathcal B_{s_i}k$ 所处位置加
\[
        C\sum_{h=0}^{i} L^{-(N-4)h} D_{s_{i-h}}^y(p)
                                     +C_{s_0}L^{-(N-2)i}.
\]
即此项入 (17) 先除 $s_i$，最外层乘 $s_j$。$i$ 至 $j$ 的几何卷积与 $h$ 的几何卷积都保持 (24) 的一致尾部，纯数代价从 $j>n$ 累加为 $o(1)$。§5.3 原样完成。

**时间振荡。** 在标号积分中把 $J(v,z)$ 换成在 $I_j(t)$ 的逐线均值 $J_*(z)$，各祖先统一。此时 (13) 仅用系数 $\mu_s(v)$，额外代价与上式相同，但差取 $J(v,z)-J_*(z)$。按 Jensen，在 $t$ 积分后以半径 $2\ell_j$ 的逐线时间双平均控制。对 $i\le j$，按空间环扩大到 $s_{i-h}$，同时放大时间双平均的半径，最多损失 $C(s_{i-h}/s_j)^{1/4}=C L^{(j-i+h)/4}$。这个损失仍由上式和 (17) 的两重几何卷积吸收。于是 $D^t$ 版本也成立。两个证明都没有微分 $J$。

### 7.1　可用短窗不变质量替换最坏的一部分标签

设还具 §6.2 的 BV 条件。若有一致时间模量 $\omega$，可在 (8) 对每个 $i\le j$ 的时间段只令
\[
           k(z)\le u_i/s_i\quad\text{的标号保留原 }J(v,z),
                \qquad u_i\ge \omega(s_i^{1/4})^2 ,
\]
其余用 $J_*(z)$。两者仍等价，(8) 的变差仅来自保留集及活动指标。于是 (20) 可替换成
\[
      K_i=(u_i/s_i)\mathbf1_{k>u_i/s_i}
                +k\mathbf1_{a_i/s_i< k\le u_i/s_i}.
                                                                    \tag{25}
\]
确实 (13) 的质量误差仅在替换集出现，刚证明的平方差上界为 $u_i$。取 $u_i\ge a_i$。若 $u_i/s_i$ 最终每级增长至少一个固定大于一的倍数，(25) 的第一项总和仍不超过 $Ck$。例如 $\omega(r)\lesssim |\log r|^{-1/2}$ 时，取 $u_i=C/(1+i)$、$a_i=1/((2+i)\log^2(2+i))$。对大 $k$，第二项中指标 $i\asymp \log k$，且满足
\[
      \log_L(s_0 k)+\log_L(1+i)-C'
        \le i\le \log_L(s_0 k)+\log_L(2+i)+2\log_L\log(2+i)+C'.
\]
故至多重复 $O(1+\log\log\log k)$ 次。此时 (18) 中的二重对数可再改为三重对数，在有界处照常将权取为一即可。

## 8　哪些条件确实没有从双 Lipschitz 流直接得到

这里仅给角流模型，不是时空。固定 $L>8$，$s_i=L^{-i}$，$z=(x,y)$，取 $\chi\in C_c^\infty((1,2))$，在一小内段 $\chi'=1$，在另一内段 $\chi'=0$。从充分大 $i$ 开始，令
\[
 a_i=i^{-1/2},\qquad
 c_i=\frac1{i\log i(\log\log i)^2},\qquad
 n_i=\frac{c_i}{s_i a_i},\qquad
 \varphi_v(x,y)=\left(x+\sum_i s_i a_i\chi(x/s_i)\sin(n_i v), y\right).
\]
在固定内时间段（参考时刻零）和角盘，流双 Lipschitz，Jacobian 连续且趋于一于 $x=0$。速度
$\alpha(v,\varphi_v z)=\sum_i(c_i\chi(x/s_i)\cos(n_i v),0)$ 连续且属三维半阶。确实在标号坐标单条带的 $L^2$ 范数至多 $C c_i\sqrt{s_i}$，一阶范数至多 $C c_i/\sqrt{s_i}$，因 $n_i s_i\le1$。故半阶范数至多 $C c_i$，求和及双 Lipschitz 换元即可。可先在稍大内盒乘光滑帽。

此时 $q=\operatorname{div}Y$ 局部可积，沿线变差 $k\lesssim c_i/s_i$ 于第 $i$ 条带，在 $\chi'=1$ 小段上可取双界。$\sum c_i<\infty$，但连三重对数矩都因 $\sum_i c_i\log\log i=\infty$ 而发散。$p$ 在 $x=0$ 时，两种 $D_{s_{i-1}}$ 均至少 $c a_i^2$。空间版比较同一球内 $\chi'=1$ 和 $\chi'=0$ 的固定比例小块，时间版用 $n_i s_{i-1}^{1/4}\to\infty$。所以 (24) 也不自动成立。

(21) 的正双界密度也不可能。若存在，将之拉回标号，应有 $b_0(z)/J(v,z)\in L^2_v H^{1/2}_z$。对第 $i$ 条带上 $\chi'=1$ 的点和同条带 $\chi'=0$、另一坐标相距小于 $s_i$ 的点，时间积分后的平方差至少 $c a_i^2$。确实第一点数值随 $v$ 的方差至少 $c a_i^2$，第二点恒定，不论两点 $b_0$ 如何选择。每条带的这批点对四维体积至少 $c s_i^3$，二维半阶核至少 $c' s_i^{-3}$，故半阶费用发散。该例可以同时具有实际角 Jacobian 的连续性和方向的半阶正则，未实现物理真空度量或真实相位，也不否定对这些结构另作利用。

**R7 停点。** 直顶主攻已用真实相位去掉两项权。本稿在同一路线保留一般漂移，主充分条件为 §6 (18)、(21)、(22) 或 §7 (24)，方向散度的测度版见 §6.2。纯 (17) 下任意时钟的双无权、纯 (17) 下真实相位的双无权均未由此取得。移动角测试中只剩 (8) 的受测标号质量在变化，特别是 Jacobian 的负变差还会重复进入多个角尺度。没有证明任意延拓提供全回返、双 Lipschitz 流盒、共同负盘或有限实频率；面积分支也没有提升为原题中全部允许拓扑上双向的 Baire 定理。反面未得到非贫乏延拓族。
