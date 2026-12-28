# OP56-025 第四轮 I 席。AF 可见点上的有限信号

2026-12-27 UTC 04:43:40 接本轮派单。按负责人 05:39 UTC 停点滚动交接。题面、全阶拓扑 $X$、延拓和泛型含义均同全局说明。R3-I 中 §11–12 的几何测度界与 §13 的平移局部计算作起点，实际目标为四维非对称真空资料。


## 1. 非对称观察者的有限时间判据

先把 R3-I §13 的平移对称去掉，提出可以和 R3-A §8、R2-E §14 并用的局部测量。这里**不要求**环境曲率的任何导数有界，也不以待测方向上的联络平方可积为前提。只需光滑内区。每条观察线可用自己的局部坐标。

### 1.1 角向作用量的恒等式

设 $\gamma(\tau)$ 是单位类时测地线，$0\le\tau\le l$，$V=\dot\gamma$。在一副平行法标架记录 $\mathcal T=R(\,\cdot\,,V)V$，使 Jacobi 方程为 $\ddot J+\mathcal T J=0$。令 $H$ 是任意一个原函数 $\dot H=\mathcal T$，允许来自更早的积分常数。坐标中取两条角向量 $K_A=\partial_{y^A}$，$A=1,2$。记
\[
 \begin{aligned}
 G_{AB}&=g(K_A,K_B),& p_A&=g(K_A,V),& W_A&=K_A+p_AV,\\
 C_{AB}&=(\partial_A g_{B\mu}) V^\mu,&
 N_{AB}&=\tfrac12(\partial_A\partial_B g_{\mu\nu})V^\mu V^\nu,&
 M_{AB}&=\tfrac12(\dot G_{AB}-C_{AB}-C_{BA}).
 \end{aligned}
\]
$W$ 也指两列在该平行架中的分量。取坐标偏导时 $V$ 的分量不随之求导。则
\[
 \dot p_A=\tfrac12(\partial_A g_{\mu\nu})V^\mu V^\nu,\qquad
 \boxed{\ \dot M=\dot W^t\dot W-\dot p\,\dot p^t-W^t\mathcal T W-N\ }.       \tag{1}
\]
证明。角动量式是测地线方程。对能量积分的两个紧支角变分 $a^A K_A,b^B K_B$ 写二阶变分，坐标形式为
\[
 \int [\dot a^tG\dot b+\dot a^t C^t b+a^t C\dot b+a^t N b]\,d\tau .
\]
协变形式是指标型。交叉项之差等于 $\dot a^t M b+a^t M\dot b$，因为
$g(K_A,D_V K_B)=M_{AB}+C_{BA}$。零阶差为 $a^t(\dot W^t\dot W-\dot p\dot p^t-W^t\mathcal T W-N)b$。分部积分得 (1)。这里 $W$ 不需是 Jacobi 场，$C,N$ 也不需对所有时空单位标架同时估计。

### 1.2 用单侧零法控制遗漏的一维

在入口处选定固定线性角坐标，以下范数用这些坐标。设 $c I\le G\le C I,\ |p|\le C$ 在测量段上成立。取任一与 $K_A$ 正交的未来零法 $k$，$\omega=-g(k,V)>0$。令
\[
  E=|C|+|\dot p|+\omega^{-1}|g(K_A,D_V k)| .
\]
最后一项在更改 $k$ 的归一化时不变。则
\[
                          |\dot W|\le C_1(|M|+E).                  \tag{2}
\]
事实上 $Z=V-k/\omega$ 是单位空间向量，$g(Z,W_A)=p_A$，$W^t W=G+pp^t$，故 $(W_1,W_2,Z)$ 的 Gram 矩阵及逆受控。$g(W_A,D_VW_B)=M_{AB}+C_{BA}+p_A\dot p_B$，$g(Z,D_V W_B)=\dot p_B+\omega^{-1}g(K_B,D_V k)$。直接得 (2)。

在双零坐标
\[
  g=-2q\,du\,dv+G_{AB}(dy^A-b^A dv)(dy^B-b^Bdv),\qquad k=\partial_u ,
\]
有 $2g(K_A,D_V k)=\dot v\,\partial_A q+(\partial_u g_{A\mu})V^\mu$。因而 (2) 完全不含 $\partial_v G$、$\partial_v b$、$\partial_v q$ 作为额外输入。$E$ 中的 $\dot p$ 同样仅需角导数。单侧遗漏量的消除使下列估计不必对待测强波作任何先验的二次控制。

### 1.3 短窗判据

**命题 1。** 假设上段的 $c,C$ 固定，在测量段有任一子区间 $I_0$，$|I_0|\ge\lambda l$，$0<\lambda<1$ 固定。置
\[
 K=\|M\|_{L^2(I_0)}+
     \sqrt l\big(\|E\|_{L^2}^2+\|N\|_{L^1}\big),\qquad
 d=\|H\|_{L^2}.
\]
若 $\sqrt l(K+d)\le c_0$，常数仅依赖 $c,C,\lambda$，则
\[
                    \|M\|_{L^2[0,l]}\le C_2(K+d).                 \tag{3}
\]
所以在一列 $l\to0$ 的短窗上，若 $\|M\|_2\to\infty$，$K=o(\|M\|_2)$ 且 $\sqrt l\,K=o(1)$，所有潮汐原函数的范数发散。大到 $\sqrt l\|M\|_2\gg1$ 的脉冲也不例外。

证明。任取 $I_0\subset I\subset[0,l]$，$I$ 为区间。由 (1) 把 $W^t H W$ 的微分移向左边，积分并用 (2)，得到
\[
 \inf_{M_0\ {\rm 常矩阵}}\|M-M_0\|_{L^2(I)}
 \le C_3\left\{d+\sqrt l\big[d(\|M\|_{2,I}+\|E\|_2)
                  +\|M\|_{2,I}^2+\|E\|_2^2+\|N\|_1\big]\right\}.
\]
以 $I_0$ 锚定常矩阵的范数，用 $d\|E\|_2\le d^2+\|E\|_2^2$ 等式型估计。设 $X_I=\|M\|_{2,I}$，可得
$X_I\le C_4[K+d+\sqrt l\,d^2+\sqrt l\,X_I^2]$。从 $I=I_0$ 连续扩大到全段，取 $c_0$ 足够小即得 (3)。$\square$

**用于相盒。** 对任意数据序列 $D_j\to D$，若在同一正份额的 $G_N(D)$ 初始类时相点上，$D_j$ 有上面的大信号短窗（标签可依 $j$ 改变），则与 R3-I §1 的剩余连续点结论矛盾。$G_N$ 中的 $N$ 是潮汐预算，与 (1) 的坐标误差矩阵不同。这里直接测一次真实脉冲即可，背景无需逐项扣除，量词是每个 $j$ 用同一份初值。若只达到常量级 $\|M\|_2$，还没有这样的矛盾。



## 2. 一个固定宏观信号。频率可不分盒

R3-I §13 每次要按 $\omega$ 选初幅。但一批真实相点的频率可能分散到任意多个倍频带，每带所占份额都趋零。这里在那个真空特征模型中直接用**一份**固定波宽 $T$ 的光滑资料，测量的位置和短窗各随观察者改变。还可把所需频率降到幂次，若入射面积压缩充分则只用 $\omega/T\to\infty$。

### 2.1 几何输入和强度

$\sigma\in(1/2,1)$ 为 $X$ 的权。取 $\sigma<\sigma_1<1$。设 $u$ 仿射、$v$ 指短向，$J_0$ 为 $v=0$ 上从 $u=0$ 起的面积倍率，$m_0=-\partial_u\log J_0$，$m_0(0)\asymp 1/T$。在 $u=u_*$、$v=0$ 观察，记 $J_*=J_0(u_*)$，$\dot v=\omega$。设
\[
  L=\omega/T\to\infty,\quad h=\log(e+L),\quad H=\log\omega,\quad
  J_*\ge cT^{-3/2}\omega^{-1/2},\quad
  \ell_*\ge c/(\omega h^2),                                      \tag{4}
\]
其中 $\ell_*$ 是 $v=0$ 上从 $u_*$ 向未来仍割前光滑的仿射长。假设入射强度满足
\[
              Q=T^{-\sigma_1}\sqrt{L/J_*}\ge T^\delta            \tag{5}
\]
某 $\delta>0$。例如 $J_*\le T^{-2\sigma-\epsilon}$ 时取 $\sigma_1$ 充分近 $\sigma$ 即可；无面积信息时 $\omega\ge T^{1+2\sigma+\epsilon}$ 也够。$\epsilon$ 为任意固定正常数。

(4) 的末条比 R3-I (38) 改进了对数。实际可见图卡内，沿 (36) 的 $t$ 和 $\omega=dt(k)$，在 $\omega/T\ge L_0\to\infty$ 时仍只删去 $O(1/\log L_0)$ 的投影测度即可得到。把那里的仿射余量换成 $\tilde\ell=T\ell$，频率换成 $L$，仍有 $dt=-L\,d\tilde\ell$，逐段证明完全相同，段数仍由面积加权。真观察速度若与图卡速度在固定紧类时范围内，对应频率统一可比。这里暂不从 (4) 推断角片或开管。

### 2.2 振幅和短窗的选法

设 $f\in C^\infty_c(\mathbb R)$，在 $0<x<c_0$ 等于 $e^{-1/x}$，在 $x\le0$ 为零。固定短边信号 $T^{-\sigma_1} f(v/T)$。本项在 AF 初片的任一固定阶半范代价为 $O(T^{\sigma-\sigma_1})$，具体约束修正另论。置
\[
 \begin{split}
   r&=\max\{\tfrac12\log Q,\ \log Q-\tfrac14\log L+\tfrac34\log H\},\\
   s&=T/r^2,\quad Z=v/s,\quad
   A=T^{-\sigma_1}e^{-r},\qquad R=A/\sqrt{J_*}.
 \end{split}                                                      \tag{6}
\]
则
\[
 r\asymp H,\quad R\sqrt H=o(1),\quad
 \frac{R}{\sqrt{s/\omega}}
       =r\min(\sqrt Q,L^{1/4} H^{-3/4})\gg h .                    \tag{7}
\]
事实上 $\log Q\le C H$ 由 (4)，而 $\log Q\ge\delta\log T$ 且 $\log Q\ge\frac12\log L-\sigma_1\log T$，故 $\log Q\gtrsim_\delta H$。两式相减即给 $r\asymp H$，且 $R\le L^{-1/4}H^{-3/4}$。首个最小项给指数增长，另一项给 $(HL)^{1/4}\gg h$。在 $0<Z\le r$，
\[
 T^{-\sigma_1} f(v/T)=A f_r(Z),\qquad f_r(Z)=e^{r-r^2/Z}.
\]
有 $|f_r|+|f'_r|\le C e^{(Z-r)/2}$，且 $|f'_r|\ge c>0$ 于 $[r-1,r]$。写 $t=r^2/Z-r\ge r-Z$ 即得，因 $f'_r=(1+t/r)^2 e^{-t}$。所有展示的 Goursat 资料都先在未缩放的 $v$ 上给，不按标签改变。

### 2.3 两平移局部真空上的定理

在 R3-I §13 不限制极化的度量
$g=-2q\,du\,dv+G_{AB}(u,v)dy^A dy^B$，令 $J=\sqrt{\det G}$，$S=G/J$。给两张相交零面资料，均取 $q=1$。$v=0$ 上任意满足 (4) 和仿射约束的光滑资料，$J_0(0)=1$。$u=0$ 上给
\[
      S(0,v)=S(0,0)\exp[T^{-\sigma_1} f(v/T)P],\qquad
       (\partial_v J)(0,0)=0,
\]
其中 $P$ 是 $S(0,0)$ 自伴无迹矩阵，$\operatorname{tr} P^2=1$。$J(0,v)$ 由仿射约束给定。这里在角平面计算，不作商也不主张有 AF 初始实现。

**命题 2。** 一份上述特征资料同时适用于所有满足 (4)、(5) 的穿越，且其单位类时观察者只须入口 $|p|_{G^{-1}}\le C_0$，$p$ 是两个平移守恒量。各自的真空发展至少延至所用矩形 $0\le u\le u_*+C_1 T/(r\omega^2),\ 0\le v\le T/r$，$C_1$ 为任意固定值，大到使整段穿越在内。沿该线在末宽 $C_2 s$ 的 $v$ 区间上，潮汐的任一原函数有
\[
            \|H_{\rm tid}\|_2\ge c R\sqrt{\omega/s}\to\infty.     \tag{8}
\]
常数不需频率在同一盒，不假设 $J_*$ 有固定尺度上的可比性，不假设入射曲率逐点有界。多个所用矩形的解由特征积分方程唯一性一致。前缘检测无需后来部分有统一存在时间。

证明第一步，**背景代价**。由于
$(T/(r\omega^2))\omega h^2=h^2/(Lr)=o(1)$，(35) 的聚焦比较在所用矩形底面给
\[
  J_0\ge J_*/2,\qquad m_0\le C\omega h^2,\qquad
  \int|\chi_0|^2du\le C\omega h^2,\qquad
  \int\frac{|\chi_0|}{\sqrt{J_0}}du\le C\sqrt{H/J_*}.              \tag{9}
\]
这里 $\chi_0=G_0^{-1}\partial_uG_0/2$。最后一项用 $\int m_0/J_0\le 2/J_*$ 和 $\int|\chi_0|^2/m_0=\log(m_0/m_0(0))\le C H$。这是把 R3-I §13 的对数代价降到平方根的地方。

第二步，**实际非线性**。令 $\ell=\log J$，在 $S$ 的行列式一正定矩阵空间用度量 $\langle X,Y\rangle=\operatorname{tr}(S^{-1}XS^{-1}Y)/4$。取 $U=\sqrt J\,S_u,\ V=\sqrt J\, S_Z$。由 R3-I (46)–(47)（直接 Ricci 计算）有
\[
 J_{uZ}=0,\quad
 D_uV=-\ell_Z U/2,\quad D_ZU=-\ell_uV/2,\quad
 (\log q)_{uZ}=\tfrac12\ell_u\ell_Z-\langle U,V\rangle/J.
\]
由仿射约束 $\partial_{ZZ}\sqrt J=-|S_Z|^2\sqrt J/2$ 在 $u=0$ 积分得，记 $w(Z)=e^{(Z-r)/2}$，
\[
 |J-J_0|+|J_Z|\le C A^2 w^2,\quad |\ell_u|\le C m_0,\quad
                   |\ell_Z|\le C A^2 w^2/J_0.
\]
取 $\sup |V|/w\le C_3 A$ 连续性估计。先沿 $Z$ 积分，$|U|\le C\sqrt{J_0}|\chi_0|+CC_3 A m_0 w$；再沿 $u$ 积分，用 (9) 得
\[
 \left|V-\mathcal P_u V(0,Z)\right|
         \le CA w^2[R\sqrt H+C_3R^2],\qquad
 |\partial_Z\log q|\le Cw[R\sqrt H+R^2].                          \tag{10}
\]
$\mathcal P_u$ 为靶空间平移。由 (7) 与 $|V(0,Z)|\le CAw$ 改进第一式的连续性上界，第二式在改进后积分。$\int_0^r w\,dZ\le2$，故 $q=1+o(1)$。$|U|,|V|$ 在每个固定参数下有限，$J$ 有正下界，同 R3-I §13 的短矩形积分方程延拓到目标。置 $\chi_i=G^{-1}\partial_iG/2$，得
\[
   |\chi_u|\le C(|\chi_0|+m_0),\qquad
   |\chi_Z|\le C R w,\qquad
   |\chi_Z|\ge cR\quad(Z\ge r-1,\ u\ge u_*) .
\]
最后一式用 $J_0$ 在所需末厚度上与 $J_*$ 可比，以及 (10) 的小相对误差。

第三步，**观察线**。在 $\dot v\asymp\omega$、$|p|_{G^{-1}}\le C$ 的自洽区间，$\dot u\asymp1/\omega$，$\Delta u\le C T/(r\omega^2)$，于是
\[
 \int_\gamma |\chi_u|du\le C h/\sqrt{L r}=o(1),\qquad
 \int_\gamma |\chi_Z|dZ\le C R=o(1).
\]
故在入口正交角坐标中 $G=I+o(1)$，$p$ 守恒，且
$\ddot v=-(\partial_v\log q)\dot v^2-(2q)^{-1}\partial_uG(\dot y,\dot y)$
给 $\dot v/\omega=1+o(1)$，闭合。取末段 $r-C_2\le Z\le r$，固有时长 $l\asymp C_2s/\omega$。在该段
$\|\dot u\partial_uG\|_2\le C h$，而 $\dot Z\partial_ZG$ 在最后 $1$ 个 $Z$ 单位模至少 $cR\omega/s$，在第一个单位至多 $C e^{-(C_2-1)/2}R\omega/s$。取固定 $C_2$ 大，由模的差和 (7)，
\[
        \inf_{M_0\ {\rm 常矩阵}}\|M-M_0\|_2\ge c R\sqrt{\omega/s},
   \qquad M=\tfrac12\dot G.
\]
此时 $C=N=\dot p=0$（$C$ 指 §1 矩阵），(2) 给 $\|\dot W\|_2\le C(h+R\sqrt{\omega/s})$，所以 $\sqrt l\|\dot W\|_2=O(R)=o(1)$。直接在 (1) 分部积分，如 (3) 的证明，左侧至多
$C(1+\sqrt l\|\dot W\|_2)\|H_{\rm tid}\|_2+C\sqrt l\|\dot W\|_2^2$，吸收得 (8)。$\square$



## 3. 在完整 $X$ 中直接给出短向零面的自由资料

上一节是平移模型。这一节回到**原四维光滑 AF 真空资料**，不要求对称。目标是让角依赖的真实短边共形度量恰等于所给资料，连单侧约束修正的误差都不留在这一自由量里。以下做法用 Chruściel–Cong 的单零面双向构造，以 AF 大球上的统一尺度和真空端填充补足。这里只规定特征边及其内侧；没有把外侧 Cauchy 半环上全部自由量也同时固定。

### 3.1 结论

固定 $D\in X$，在一个端选充分大的外凸球面 $S_T$（先取坐标球），向外未来零线用仿射参数 $v$，初始速率 $L$ 与向内未来 $k$ 满足 $g(k,L)=-1$，法标架的初始快度有缩放全阶界。初始角标保持。以该球为角点，从旧解取向外短边 $\mathcal N$ 上的度量 $G$。在固定角背景面积形式下分解 $G=J S$，$\det S=1$ 表示相对于该面积形式的行列式。设 $P_T(v,y)$ 是 $S$ 自伴、无迹，用 $v/T$ 和固定球面角坐标有各固定阶统一界。取 $f$ 如 §2，也可用任意在零点向右全阶平坦的光滑函数。

**命题 3。** 存在只依赖固定几何界的 $a>0$，对充分大 $T$ 可取 $D'_T\in X$，满足

1. $D'_T=D$ 于 $S_T$ 内侧及所有未使用的端，并在 $S_T$ 与 $D$ 同全阶 jet。
2. $D'_T\to D$ 于 $X$，每固定阶的加权半范代价 $O_j(T^{\sigma-\sigma_1})$。
3. 在 $D'_T$ 的实际发展中，从同一 $S_T$ 取同归一和角标的 $\mathcal N$，在 $0\le v\le aT$ 上恰有
\[
       S'_T(v,y)=S(v,y)\exp[T^{-\sigma_1} f(v/T)P_T(v,y)].        \tag{11}
\]
$J'_T$ 取由同一角点和仿射约束确定的值。内向边在原解的局部 AF 区也完全相同。
4. 更一般可把 (11) 中的指数替换为任意平坦于起点的光滑无迹自伴扰动，只须其每一固定阶缩放 $C^j$ 大小 $O_j(T^{-\sigma_1})$。若改为各阶 $o(T^{-\sigma})$，仍有 $X$ 收敛。局部实现不要求 $\operatorname{div}P_T=0$。

此处 $S_T$ 也可取 R3-I §6 的强凸截面族，只需重标后有统一光滑管、内外包球半径与径向星形余量。取 $a$ 更小即可。实际关心 $v\le T/r$，所以常数 $a$ 无需大。

### 3.2 特征构造及统一尺度

把尺度 $T$ 化为 1，度量作常数重标 $T^{-2}$，Cauchy 初值就是重标环上的 $h(TX),T K(TX)$。旧数据在大球的固定重标邻域全阶接近平直。由光滑 Cauchy 稳定，在该环的较小固定双侧时空领中旧解及固定阶导数一致受控，所用出、入零面均光滑，无交叠。以下选正小常数 $a_0$，所有 $v,u$ 先按重标单位写。

在向外边 $0\le v\le a_0$ 修改共形量为 (11)。确定仿射规范。沿生成元
\[
       (J^{1/2})''=-\tfrac12 |\hat\chi_L|^2 J^{1/2},\qquad
       |\hat\chi_L|^2=\tfrac14
              \operatorname{tr}\big((S^{-1}\partial_v S)^2\big)
\]
由旧角点的面积与膨胀起解。一切量仍受控，各阶差 $O_j(T^{-\sigma_1})$，且在 $v=0$ 同全阶。保持旧向内未来短零面和角点资料。此时两未来交面上是正规的光滑特征资料，按 [Luk, Theorems 1–4](https://arxiv.org/pdf/1107.0898#page=9) 或其使用的 Rendall 局部结果解得第一象限的小真空发展。两边只需固定小重标长度，角点附近即可。所有固定阶的局部差界见 3.3。

为了在向外边的**外侧**得到产生 (11) 的类空环，不能从两个将来方向直接倒转其中一个方向。使用 [Chruściel–Cong, Gluing variations, Proposition 4.2、Proposition 6.1 与 Figure 6.1](https://arxiv.org/pdf/2302.06928#page=19)。在 $v=a_0$ 交球上取与 $\mathcal N$ 正交的另一零面，其 $u\ge0$ 的一小段已经由刚才的第一象限解给定。以角标和从该球起量的仿射参数描述。把该段的**自由共形资料**向 $u<0$ 光滑延拓，角点膨胀、挠率等都取实际新解的值，Raychaudhuri 在 $u<0$ 单独解。延拓只需将相对于旧解的无迹对数差作固定区间上的光滑延拓（局部正交化后的矩阵对数）；可用 Seeley 半空间延拓，保持每固定阶的差界，截断在固定重标小区间。仿射参数、角联系及其他交球规范用同一规则延续。这使该端全部横向 jets 与第一象限一致。现在以 $\mathcal N$ 和这张过去横面为两张同向过去的零面，再作一次普通特征 Cauchy 解，得到向外边外侧的第二个小区域。

两解在 $\mathcal N$ 的全部横向导数相同，这是上述 Proposition 6.1 的关键。沿一张零面，无论向前还是向后，横向导数由一端数据和层级输运、代数关系唯一决定。在同一适配规范比较即可。故拼起来在 $\mathcal N$ 上光滑真空。又因 $v=0$ 处原角点资料未动且 (11) 平坦，第一象限解在该交球和旧解同全阶，第二象限外环一侧也一样。若用不同的适配规范，可最后统一在 $\mathcal N$ 的每个截球发出归一配对的横向仿射零线，取此高斯零坐标比较。该构造无需精确匹配向外边的第二个交球与旧解；在那里特意允许按新解改变全部资料，故固定两端的特征粘合障碍不参与。

### 3.3 有限阶稳定界的说明

文献中单零面的存在本身不保证每个 $T$ 的邻域同样大，也不自动给出所需的缩放差界。这里用的是固定光滑紧两球和小重标矩形。为具体说明，先将各射线参数延伸到一个固定小区间，使用统一的光滑界。对向外边超出所用区间的部分只作初始特征资料的延拓；第二次以 $v=a_0$ 为角点向过去时，同样可把 $\mathcal N$ 过 $v=0$ 延长固定小段，那里用旧共形量。由全阶匹配该延长光滑。故两次的局部存在矩形可先按固定初始界取下界，再缩 $a_0$。实际用于延拓的横面正参数段在第一次存在的内片，取统一且与 $a_0$ 无关的长度。

任一固定阶 $j$ 的数据界只用有限多个初值导数。沿两初边，所有有限阶横向 jets 由上述输运计算，低阶解有正余量，固定阶差 $O_j(T^{-\sigma_1})$。亦可在局部波坐标比较，令四个波坐标在两零面上的迹就是同组角和射线坐标。横导的一阶初值在角点由另一边确定，逐阶波方程是沿边线性方程；因此波坐标、逆和度量各固定阶在两边均有相同差界，变换矩阵在小矩形不退化。采用有限角图，向未来收缩其侧面。时间用两波射线坐标之和，两边为时间向量的非负零通量面。对约化波方程的坐标微分用通常类空间能量，初边的通量由刚得到的全分量 jets 控制；在低阶保持逆和一阶系数界的短时间内，交换高阶只有最高阶线性项。差方程多出的主系数差乘旧解的二阶导数，旧解各阶有界，故同样 Gronwall 得所述各固定阶差。若担心时间零处空间截面厚度趋零，可从一侧初边沿横向线积分再在固定角图作二维 Sobolev，即由初边值及高两阶的切片能量给点态界，不使用薄片上不一致的嵌入常数。低阶能量与点态界先选小固定时间闭合，再在同一时间上分阶提升。已知光滑局部存在使此估计可启动，波坐标在初边非退化，缩小时段后保持。最后回到从 $\mathcal N$ 发出的高斯坐标仅用固定时间的测地线常微分方程。以上也说明补充延拓选择只需固定阶对固定阶的连续线性界，无需无限阶同时有统一小常数。



### 3.4 类空环与外端填充

在前述高斯零坐标把旧初始面在 $S_T$ 外的图形原样移入新外侧局部解。原图横截两张角面，缩小固定环后，类空余量和环宽都有下界。由全阶角点匹配，诱导数据和旧数据在 $S_T$ 同全阶，故内侧保留旧资料得到光滑真空初始块。外环重标后各阶差 $O_j(T^{-\sigma_1})$。在环的外半段截断回旧数据，引入的约束误差也只有此量，在固定重标环支集紧。可把中间第三个环作为保护区。

下面用 [Mao–Oh–Tao, Lemma 2.5](https://arxiv.org/pdf/2308.13031#page=9) 中写出的锥核。先在重标端 $X=x/T$ 做，迹反转后平直线性约束是二次散度和一次散度。每份源乘固定有限个径向小球冠的单位分解，用方向支于同一稍大球冠的锥核，卷积线段向外，径向投影有固定正下界。在星形截面情形，取球冠足够小，向外锥方向也使该截面的径向齐次定义函数严格增加。总和仍是右逆，且在保护区内为零。两个核的齐次次数为 $-1,-2$，在缩放环的 Hölder 范数中将权 $-2-\sigma$、$j$ 阶源送入权 $-\sigma,-1-\sigma$ 的 $j+2,j+1$ 阶。近环用齐次核的微分奇异积分估计；远环 $R'\gg R$ 时，第 $R$ 环源对 $R'$ 目标范数至多贡献 $C(R/R')^{1-\sigma}$ 乘源范数，反向无贡献。此估计也把小 $o$ 送到小 $o$。这是用核本身给出的局部 Hölder 版本，不将其原文的 Sobolev 范数与此直接等同。

用右逆修正全部约束误差，在任一固定低阶（例如 $j=6$）做局部 Picard 压缩。修正支集的背景在该重标范数里趋于平直，非线性最高阶项由小系数乘修正的最高导数，其余按乘积估计；压缩半径 $C T^{-\sigma_1}$。光滑提升沿伸缩、旋转微分，最高项仍为同一压缩算子，交换子仅是同型核及球冠截断微分；因而在每个固定 $T$ 的小 $o$ 空间保留全阶正则。另对任意固定 $j$，在充分晚的尾列直接用该阶压缩，低阶唯一性给同一解，故相应 $O_j(T^{-\sigma_1})$。放回原尺度乘权 $T^\sigma$ 得 1、2。内侧未变，外侧一致拟欧，完备性保持。

### 3.5 识别实际发展

新 Cauchy 数据在整个重标角球邻域仍一致光滑接近平直。取 $a\ll a_0$，普通 Cauchy 稳定保证包含长度 $a$ 所需的统一局部发展。在第二次特征解中，$\mathcal N$ 外侧足够靠近 $0<v<a$ 的点，向过去的因果曲线在到达所选初片图形前始终在外环覆盖范围内。确实用该次求解的双零坐标，两参数沿过去不增，$u\le0$ 的外侧在到达初始图前有 $u\ge-Cv$，$0\le v\le a$，球面无侧边。也可先用乘固定小常数的时间锥界，待保护环固定后再缩 $a$。故两发展在这一开侧由 Cauchy 唯一性相同。$\mathcal N$ 本身从开侧取极限，由统一局部存在和非退化坐标同样识别。内向边由保留旧数据的内侧取极限。这就给 (11)。$\square$

该步骤与直接在初值上投 TT 主项各有用途。特别是这里的 (11) 是实际短面精确的自由量，适用于半径 $T$ 的角依赖入射和观察者各自选取的薄前缘；仍需把它穿过接下来漫长的角依赖特征区。



## 4. 有角依赖的短边。消去迹的输运

下面改到全真空变量。记
\[
 g=-2q\,du\,dv+G_{AB}(dy^A-b^A dv)(dy^B-b^Bdv),\qquad
 k=\partial_u,\quad L=\partial_v+b^A\partial_A ,
\]
$q>0$，两边用 $q|_{v=0}=q|_{u=0}=1,\ b|_{u=0}=0$。球面取固定局部 $y$ 图，令 $J=\sqrt{\det G}$，$K_G$ 为 Gauss 曲率；$\chi_i,\theta_i,\hat\chi_i$ 表示屏二基形、迹和无迹部，$i=3,4$ 分别对应 $k,L$。计算中二基形作为自伴端同态。屏协变导 $D_3 B=\partial_u B+[\chi_3,B]$。记
\[
 a_A=-q^{-1}g(\nabla_A k,L),\qquad d_A=-q^{-1}g(\nabla_A L,k),\qquad
 a+d=\nabla\log q,\qquad p_4=L\log q.
\]
这里 $d$ 为一形式。对称无迹算子和 $\operatorname{div}$ 用 $G$；$\mathrm{tf}$ 也包含取对称部和将指标升成端同态。

### 4.1 方程

有精确恒等式
\[
\begin{aligned}
 \partial_u(J\theta_4)&=Jq(\operatorname{div}a+|a|^2-K_G)=:Jq F,\\
 D_3(\sqrt J\,\hat\chi_4)&=\sqrt J q\,\mathrm{tf}(\nabla a+a\otimes a)
                  -\tfrac12\sqrt J\theta_4\hat\chi_3
             =:\sqrt J q B-\tfrac12\sqrt J\theta_4\hat\chi_3,\\
 \partial_u p_4&=q(K_G+2a\cdot d-|d|^2)+\theta_3\theta_4-\chi_3:\chi_4,\\
 \partial_u b&=q(a-d)^\sharp,\qquad
 (\partial_v+\mathcal L_b)a=\theta_4 d-\nabla\theta_4+\operatorname{div}\chi_4 .
\end{aligned}                                                       \tag{12}
\]
为核实，取 $R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$。$\nabla_A k=\chi_{3A}{}^B\partial_B+a_Ak$，$\nabla_A L=\chi_{4A}{}^B\partial_B+d_A L$，$\nabla_k L=q a^\sharp,\ \nabla_L k=q d^\sharp$。求导得
\[
 (D_3\chi_4)_{AB}=g(R(k,\partial_A)L,\partial_B)
             +q(\nabla_A a_B+a_Aa_B)-\chi_{3A}{}^C\chi_{4CB}
\]
此行用降指标。$\operatorname{Ric}_{AB}=0$ 使曲率项对称部为 $-q K_{\rm amb}G_{AB}/2$，而
$q K_{\rm amb}=qK_G+\theta_3\theta_4-\chi_3:\chi_4$。取迹和对称无迹给前两式。$\operatorname{Ric}_{Lk}=0$ 给 $g(R(k,L)L,k)=-q^2K_{\rm amb}$，左边展开是 $-q\partial_u p_4+q^2(2a\cdot d-|d|^2)$。最后对任一零方向 $\operatorname{Ric}_{Ak}=0$ 给
$\partial_u a+\theta_3a=\nabla(\partial_u\log q)+\nabla\theta_3-\operatorname{div}\chi_3$；交换方向并作角 Lie 导即得 (12) 末式。这里的 $\chi_i:\chi_j=\operatorname{tr}(\chi_i\chi_j)$。

### 4.2 沿一条生成元的组合

定义屏端同态 $B_3$ 和 $Z$（本节不用 $Z$ 表短坐标），
\[
 D_3 B_3=\hat\chi_3/\sqrt J,\quad B_3(0)=0,\qquad
 Z=\sqrt J\,\hat\chi_4+\tfrac12 J\theta_4 B_3.
\]
则
\[
               D_3 Z=\sqrt J q B+\tfrac12 Jq F B_3 .               \tag{13}
\]
关键是任意大的 $\theta_4\hat\chi_3$ 项消失。若 $J$ 随 $u$ 减小，$\int|\chi_3|du\le P$，则 $|B_3|\le P/\sqrt J$，从而 $|Z|\le(1+P)\sqrt J|\chi_4|$。即使终端 $J$ 幂次很小，若 $Z$ 有一次脉冲的量级，迹或无迹部必有相应的放大。这个组合保留了无迹的两个极化。



## 5. 同一份资料供任意分散的频率。另一种选择

§2 提供了单长波。在有角依赖时还可作下述**有限串**，不预先限制频率分散到多少倍频盒。它在每个规定的有限阶邻域可用，所需标签比例与邻域阶数无关。幅度与面积的不同组合给固定宽度的容许区间，意在同时避免过大的面积改变和过小的观测信号。

沿一列 $T\to\infty$，取正固定份额标签，统一有
\[
  \log T=o(\log\omega),\qquad
    J_*\in[\omega^{-1/2-o(1)},\,\omega^{o(1)}] .
\]
$\omega$ 和 $J_*$ 可以逐标签变化，幂次中的 $o(1)$ 一致。暂把 $T$ 当每批数据的公共尺度。设
$\kappa=\max(0,-\log J_*/\log\omega)$。对任一充分大**固定**整数 $d$，任取 $t\in[0,\log 32)$，令 $a_j=e^t32^j$，$j\ge0$，置
\[
        s_j=T e^{-a_j},\qquad A_j=T^{-\sigma_1} e^{-d a_j}.
\]
在 (11) 的指数中用
\[
       \left(\sum_{j=0}^{j_{\max}} A_j f_1(v/s_j)\right)P_T(v,y),
       \quad f_1\in C^\infty_c(1/2,1),\quad f_1\ne0.              \tag{14}
\]
可略去 $s_j>aT$ 的项。每个 $i\le d$ 阶缩放 $C^i$ 大小 $\le C_i T^{-\sigma_1}$，因为支集互斥。每份都是真正光滑的，最前端有空白领。

**引理。** 对每一批，可选同一 $t,j_{\max}$，使原标签中至少固定比例 $c_*>0$ 各自有一项满足
\[
 \kappa+\tfrac1{16}\le
       \alpha:=\frac{-\log A_j}{\log\omega}
                   \le\kappa+\tfrac3{16} .                        \tag{15}
\]
$c_*$ 不依赖 $d$、$T$、$\omega$、邻域阶数。证明。先将 $\omega$ 截断于每批一有限上限内，只损一半份额。取 $t$ 在该区间均匀，$d a_j$ 在对数尺度的平移步长为 $\log 32$。允许的 $d a_j$ 区间两端为 $(\kappa+c)\log\omega-\sigma_1\log T$，$c=1/16,3/16$。对数长度有统一正下界且小于步长，$T$ 充分大时区间位于任意固定最小项之后。取 $j_{\max}$ 覆盖截断频率范围，Fubini 给结论。$\square$

对选中标签略去下标，记 $A=A_j,s=s_j$。有
\[
 s=\omega^{-\alpha/d+o(1)},\qquad
 \frac A{J_*}\le\omega^{-1/16+o(1)},\qquad
 \frac A{\sqrt{J_*}}\sqrt{\frac\omega s}\ge\omega^{1/16-o(1)} .   \tag{16}
\]
在 $0\le v\le s$，除了主项 $A f_1(v/s)$，其他项连同一次 $s\partial_v$ 导数，至多 $O(A\omega^{-1})$，这里取 $d\ge 100$。因为 $31(d-1)a_j/\log\omega\ge 31(1-1/d)/16-o(1)>1$。在 $0\le v\le s/3$ 只有这些小项。因此不同标签所需的信号窗虽不同，在各自到达主脉冲以前，所有更早脉冲合计仍足够小。

**拓扑用法。** 命题 3 的有限阶版本对每个 $m$ 只需有限个高于 $m$ 的重标短边导数（包括 Hölder 余量），取 $d$ 充分大即有前 $m$ 阶 $X$ 半范趋零，常数不依赖 $j_{\max}$。更高阶对每个 $T$ 仍光滑且属小 $o$，并不要求这一批未指定的半范随 $T$ 一致小。应用剩余连续点时，先用 $c_*$ 和原标签份额固定要破坏的正测度，再用连续点选一个有限阶邻域，最后选 $d$。也可让 $m$ 逐级增大并对每个固定 $d$ 选足够大的 $T$，形成全 $X$ 收敛的对角列。式 (15) 宽度若随 $d$ 缩小，这一步会有问题。



## 6. 非对称输运定理。只用角向正则界比较两解

### 6.1 几何假设

固定 (15) 选中的一项及一位观察者。将可变的 $\omega^{o(1)}$ 正上界记为 $P$，允许吸收其有限固定次幂。下文所有 $o(1)$ 首先在固定 $d$ 下取极限。$A,s,\omega$ 用 (16)；取 $\epsilon=10^{-5}/d$，所以 $s\omega^{20\epsilon}P=o(1)$。对旧解和施行 (14) 的真实新解，用撇号表示新解，假定有如下区域。

* 两份解都在 (12) 的规范中，有 $0\le u\le U,\ 0\le v\le s$ 的局部入射矩形，角片是半径 $\ge P^{-1}$ 的圆盘。两者 $v=0$ 上相同，$u=0$ 上为命题 3 所规定的实际特征资料。$u_*,y_*$ 为同一观察者在 $v=0$ 的入口，距角边 $\ge P^{-1}$；$U\ge u_*+s^{1/2}/\omega^2$，$U\le P$。两端初始极化在该内片上归一，不必全球非零。比较时同一 $u,v,y$ 是光学坐标指定的点，不假设两个时空预有比较图卡。
* 取 $j(u)=J(u,0,y_*)$，$j(u_*)=J_*$。采用初始截面上的固定角坐标，允许把球面弧长作为角标，常数相差 $T^C$ 归入 $P$。$j$ 非增，$1/P\le j(0)\le P$，$j(U)\ge P^{-1}\omega^{-1/2}$。要求
\[
 \int_0^U j^{-3/2}du\le P,\qquad
 \int_0^U\sup_y|\chi_3(u,0,y)|du\le P,\qquad
 \int_0^U\sup_y|\chi_3(u,0,y)|^2du\le P\omega .                   \tag{17}
\]
* 在两份矩形，以下变量至某固定高阶 $N=N(d)$ 的**纯角导数**含零阶均 $\le P$：
\[
                 G/j,\quad j G^{-1},\quad q,\quad q^{-1},\quad a .
                                                                    \tag{18}
\]
这里 $a$ 用坐标一形式分量。可取 $N\ge100/\epsilon$。在**旧解**另有
\[
                    |\chi_4|\le P\sqrt j,\qquad
                    |\partial_y\chi_4|\le P .                    \tag{19}
\]
对 (12) 的端同态，范数用坐标分量或内在 $G$ 范数等价，损失为 $P$。没有假定差解的任何小量界，也没有给新解 $\chi'_4$、短向曲率或它们的角导数上界。

(17) 的第一式比 R3-I (40) 的一次幂强。若 $j^{-1}\le P$ 它自动成立，(19) 第一式也只需 $\chi_4$ 次幂受控。上述假设明确允许 $j$ 降到 $\omega^{-1/2-o(1)}$，此时 (19) 是实质的末端衰减要求。(18) 允许角片随标签、尺度改变，仍然预设了**两份解**的开片正则性。

**命题 4。** 在这些假设下，不论其他更早的脉冲个数，均有
\[
 \begin{split}
  |G'-G|+j|\log(q'/q)|+j|a'-a|&\le P\omega^{3\epsilon} A,\\
  |\chi'_4-\chi_4|+|p'_4-p_4|&\le P\omega^{3\epsilon} A/(s j),\\
  |\chi'_4-\chi_4|&\ge A/(P s\sqrt j)
          \quad\text{当 } |f'_1(v/s)|\ge c_1>0.
 \end{split}                                                       \tag{20}
\]
在 $v\le s/3$ 上，前两式右端还可乘 $\omega^{-1}$。结论逐点、同符号成立，且没有用支配 $A$ 的背景误差作下界。第三式在固定有余量的极化区域内用；可预先将整片取得更小。



### 6.2 比较的角导和两个长向积分

证明。在 $u=u_*+s^{1/2}/\omega^2$ 截短，故 $j(U)\asymp J_*$，由 (17) 的平方界乘末段长度再开方即可。若原矩形更长，下文及 (20) 取此截短矩形；这是唯一要用到的部分。记 $\Delta$ 为撇解减旧解。取 $A_0=A$，若只在 $v\le s/3$ 作比较则取 $A_0=A\omega^{-1}$。在任一较短的 $v$ 前缀置
\[
 D=\sup (|\Delta G|+j|\Delta\log q|+j|\Delta a|),\quad
 Y=\sup j|\Delta\chi_4|,\qquad D_0=D+A_0 .
\]
从 $v=0$ 连续性先设 $D+sY\le\omega^{1/100}A_0$。由 (16) 这使 $|\chi'_4|\le P$，$D/j=o(1)$。从 (12) 及 $\int j^{-1}du\le P$ 有 $b,b'$ 和直到 $N-1$ 阶角导数 $\le P$。圆盘随 $v$ 向内收缩，速率取大于两个 $|b|$ 的统一上界，末端所损半径 $sP=o(P^{-1})$。这样沿 $L,L'$ 向前的输运不从角边带入资料。后面的估计只需收缩后的圆盘，入口仍有次幂余量。

交换 (12) 前两式的两个零方向，得
\[
 L\theta_3+\theta_4\theta_3=q(\operatorname{div}d+|d|^2-K_G),
 \qquad
 D_4\hat\chi_3+\tfrac12\theta_4\hat\chi_3
       =q\,\mathrm{tf}(\nabla d+d\otimes d)-\tfrac12\theta_3\hat\chi_4 .
\]
在各条线用 (18) 和暂有的 $|\chi_4|,|\chi'_4|\le P$，得
\[
     |\chi_3|+|\chi'_3|\le
        P\big(\sup_y|\chi_3(u,0,y)|+s/j(u)\big)=:c_3(u),\qquad
     \int c_3\,du\le P,\qquad\int c_3^2du\le P\omega.              \tag{21}
\]
末式可用 $\int j^{-2}\le(\sup j^{-1/2})\int j^{-3/2}$。$D_3,D'_3$ 在端同态上是平移，任意子段的坐标算子范数均 $\le P$，由 (18) 即知，完全不花 $\exp(\int c_3)$。

对 $G/j,\log q,a$ 的差取至 3 阶角导数，每阶上界 $P\omega^\epsilon D_0/j$。证明用尺度 $\omega^{-\epsilon/4}$ 的角向局部插值：三阶导的主项损失 $\omega^{3\epsilon/4}$，余项由 $N$ 阶界得 $P\omega^{-(N-3)\epsilon/4}\ll A_0$。可用朝向盘内的固定张角上的消矩核，或在盘上作同一半径的标准局部插值。由 $\partial_u b$ 方程和 $\int j^{-2}\le P/\sqrt{j(u)}$ （积分至 $u$），
\[
       |\Delta b|+|\partial_y\Delta b|+
            |\partial_y^2\Delta b|\le P\omega^\epsilon D_0/\sqrt j.
                                                                    \tag{22}
\]
$F,B$ 及 $p_4$ 方程中的纯角项在各解 $\le P/j$，差 $\le P\omega^\epsilon D_0/j^2$。这里 $K_G$ 含两阶角导，已计入。旧解 $|\partial_u\chi_4|\le P(j^{-1}+c_3\sqrt j)$，直接由 (12) 与 (19) 得。

比较时**不能**将 $\Delta\chi_3$ 的绝对积分当作有小量。置 $Q=G^{-1}\Delta G$，则
\[
           \Delta\chi_3=\tfrac12\partial_u Q+\chi_3 Q-Q\chi'_3,
                  \qquad |Q|\le P D/j.                          \tag{23}
\]
在向长方向积分时，将首项分部积分；若带 $D'_3$ 的平移，微分平移也只引入 $P c_3$。这就是不必给 $\partial_u\Delta G$ 额外界的原因。



### 6.3 关闭零阶差

$u=0$ 上，(14) 和仿射约束给
\[
 |\Delta G|+|\Delta\theta_4|\le P A_0,\quad
 |\Delta\hat\chi_4|\le P A_0/s,\quad
 |\Delta(\sqrt J\,\hat\chi_4)|\ge A/(P s)
                        \quad (|f'_1|\ge c_1).                   \tag{24}
\]
最后一式用主项 $\frac12(A/s) f'_1 P_T$，其余由极化和背景角球度量的慢变给 $O(P A)$，以及 $O(PA^2/s)$。约束中平方项沿短向积分只花 $O(P[A_0+A_0^2/s])$；这些估计也适用于 (14) 里的小项。由 (12) 第一式和角项差界，
\[
                   |\Delta\theta_4|\le P\omega^\epsilon D_0/j .
\]
对第二式以撇解的屏平移积分差方程。纯角项差的积分至多 $P\omega^\epsilon D_0\int j^{-3/2}$。$\Delta(\sqrt J\theta_4)\hat\chi'_3$ 的积分至多 $P\omega^\epsilon D_0\int c_3/\sqrt j$。其余项为 $\Delta\chi_3$ 乘旧解的 $\sqrt J\theta_4$ 或与 $\sqrt J\hat\chi_4$ 的交换子。这些旧系数的大小为 $Pj$，$u$ 导数至多 $P(j^{-1/2}+jc_3)$。故用 (23) 移导，端值和积分共花
\[
                  P D(1+\int c_3+\int j^{-3/2})\le P D .
\]
回到无权量就有
\[
 Y\le P(A_0/s+\omega^\epsilon D_0),\qquad
             \sup j|\Delta p_4|\le P(Y+\omega^\epsilon D_0).      \tag{25}
\]
第二式由 (12) 第三式，$\Delta\chi_4$ 乘 $\chi'_3$ 花 $P Y/j(u)$，$\Delta\chi_3$ 乘旧 $\chi_4$ 再用 (23)，现在系数为 $P\sqrt j$，所需 $\int_0^u j^{-2}\le P/\sqrt{j(u)}$。角点 $p_4=0$ 在 $u=0$ 全边成立。

由 $\partial_v G=2G\chi_4-\mathcal L_b G$ 和 $\partial_v\log q=p_4-b\cdot\nabla\log q$，前两份差可由 $sP(Y+\omega^\epsilon D_0)$ 控制（分别取绝对和乘 $j$）。最后的 $\Delta a$ 用 (12) 末式。看似要估计 $\partial_y\Delta\chi_4$，事实上只在右边的两个一阶角项出现。在固定 $u$，将方程用尺度 $\omega^{-\epsilon/4}$ 的角核积分，消矩至 $N-1$ 阶，取支集在末时刻的角盘内，因此所有先前时刻也可用。对 $\nabla\Delta\theta_4$ 和 $\operatorname{div}\Delta\chi_4$ 把导数移给角核，损失 $O(\omega^{\epsilon/4})$；混合指标写法下联络系数及其差分别为 $P$、$P\omega^\epsilon D_0/j$。左端在开始和结束把平均换回点值的误差 $\le P\omega^{-N\epsilon/4}$，初值差为零。$\mathcal L_b a$ 的差用 (22) 和已有角插值。故
\[
               D\le P s\omega^\epsilon(Y+\omega^\epsilon D_0)
                                  +P\omega^{-N\epsilon/4}.
\]
与 (25) 联立，$P s\omega^{2\epsilon}=o(1)$，即得 (20) 的前两式，且严格改进连续性上界。这里没有对 $v$ 方向作微分能量，也没有预设 $\partial_y\chi'_4$ 已识别到与信号同阶。



### 6.4 信号的下界

$D_3 B_3=\hat\chi_3/\sqrt J$ 逐点给 $|B_3|\le P/\sqrt j$。由差方程
\[
 D'_3\Delta B_3=\Delta(\hat\chi_3/\sqrt J)
                         -[\Delta\chi_3,B_3]
\]
和 (23) 得 $|\Delta B_3|\le P D/j^{3/2}$。移导所用旧系数 $1/\sqrt J,B_3$ 的 $u$ 导数至多 $P c_3/\sqrt j$。于是 (13) 的右边差至多 $P\omega^\epsilon D_0/j^{3/2}$。在左边加出的交换子 $[\Delta\chi_3,Z]$，旧 $|Z|\le P j$ 且 $|\partial_u Z|\le P(j^{-1/2}+jc_3)$，再次用 (23) 可把其平移积分压到 $P D$。设 $\mathcal P'_3$ 为新解屏平移，得
\[
        |\Delta Z(u)-\mathcal P'_3\Delta Z(0)|
                           \le P\omega^{4\epsilon}A=o(A/(P s)).
\]
这里右端的小 $o$ 对任意固定次幂损失 $P$ 仍有效。平移及逆均至多 $P$。由 (24)，在主信号区 $|\Delta Z|\ge A/(P s)$。但
\[
          |\Delta Z|\le P\sqrt j\,|\Delta\chi_4|+P D ;
\]
这一步 $J\theta_4\Delta B_3$ 的代价由 (19) 刚好压到 $P D$。故得 (20) 的第三式。$\square$

同样计算对固定有余量极化小片无须任何切向 Killing 场。真正区别于 R2-I 的是，(13) 消除大迹差，(23) 消除快速转动的径向导数，(17) 后只需固定高阶**无差量**的角界，而不需要 $J^{-1},\chi_3,\partial_u\chi_3$ 有统一的次幂上界。代价为 (18) 也要对新解给出。下一步还需排除变化只是同一个观察者见到的巨大常数联络。



## 7. 观察者配对。不要求原背景的端点膨胀绝对小

采用 §6 的两份矩形和所有假设，且入口 $\gamma$ 为两个实际发展内同一前史的单位类时测地线。入口 $\omega=-g(k,V)=\dot v$，角动量 $|p|_{G^{-1}}\le P$。不要求 $\omega\chi_4$ 在旧解有界。主信号持续时长 $s/\omega$，其上背景可以是一块绝对很大的近常联络。需比较整段的变化。

**命题 5。** 在这些假设下，两份观察线都穿过 $0\le v\le s$，且不能有
\[
             \|H_{\rm tid}\|_{L^2_\tau}+
                    \|H'_{\rm tid}\|_{L^2_{\tau'}}\le C           \tag{26}
\]
沿任何子列成立，其中原函数的常数任意。观测只用平行标架而不要求一个竞争图卡。

### 7.1 改用短向无漂移的角标

沿 $L$ 重选 $z$，即 $y=F(u,v,z)$，$\partial_v F=b(u,v,F)$，$F(u,0,z)=z$。这里只用 $v$ 极短的小图。两解各自如此做。记拉回量加波浪，
\[
 g=-2\tilde q\,du\,dv+\tilde G_{AB}(dz^A-\beta^Adu)(dz^B-\beta^Bdu),
 \quad L=\partial_v,\quad k=\partial_u+\beta^A\partial_{z^A}.
\]
有 $\beta=-F_z^{-1}F_u$，$F_z=I+O(Ps)$。由 (12)、(18)、(22) 和短 ODE，
\[
 \begin{aligned}
 |F_u|+|\beta|+|\partial_z\beta|+|\partial_z^2\beta|+
             |\partial_u F_z|&\le Ps/j,\\
 |\Delta F|+|\Delta F_z|&\le P s\omega^{4\epsilon} A/\sqrt j .      \tag{27}
 \end{aligned}
\]
第二式只在同一坐标点比较。角片再取内侧，沿观察线所有积分只需这一缩小后的角片。

在观察线附近将 $z$ 以常数 $\sqrt{J_*}$ 乘成 $z^\#=\sqrt{J_*}(z-z_*)$，以 $K_A=\partial_{z^{\#A}}$ 用 §1。$G^\#=\tilde G/J_*$。在 $u_*\le u\le U$，$j\asymp J_*$，故 $G^\#$ 及逆 $\le P$。记
\[
 \omega_\tau=q\dot v,\qquad
 V=\dot u k+\dot v L+Y,\qquad |Y|_G=|p|_{(G^\#)^{-1}},\qquad
                2q\dot u\dot v=1+|Y|_G^2 .
\]
这里 $p$ 用 $K_A$ 计算，$Y$ 是屏向量。若先在 $\dot v\asymp\omega,\ |p|\le P$ 的自洽范围内，则 $\dot u\le P/\omega$，$\dot u\ge1/(P\omega)$。由 (27)，$|dz/dv|\le P/(\omega\sqrt{J_*})$，且在 §1 记号下
\[
 |C|+|\dot p|\le P/\sqrt{J_*},\quad |N|\le P/J_*,\quad
 E\le P(J_*^{-1/2}+c_3/\omega).                                  \tag{28}
\]
例如一阶归一角导数花 $P/\sqrt{J_*}$，作用于 $\tilde q$ 时只乘 $\dot u\dot v$，作用于 $G^\#$ 时只乘 $|Y|$ 的固定次幂，作用于 $\sqrt{J_*}\beta$ 时还乘 $\dot u$，因 $s/(\omega J_*)\ll1$ 足够。二阶同理。$\omega_\tau^{-1}g(K_A,D_V k)$ 用 $\nabla_L k=q d^\sharp$ 以及 $\nabla_Y k=\chi_3 Y+a(Y)k$。这正是先改角标的理由，原漂移若乘 $\dot v$ 后按绝对值估计会多花两次大频率。

从 (12)、(21)、(25) 有 $|p_4|,|p'_4|\le P$。由 $\omega_\tau=-g(k,V)$ 求导，扣去 $\dot{\log q}$，得
\[
       \frac d{d\tau}\log\dot v
          =-\dot v\,p_4-2d(Y)-\omega_\tau^{-1}G(\chi_3Y,Y).       \tag{29}
\]
于是 $\int |d(Y)|d\tau\le P s/(\omega\sqrt{J_*})$，最后一项绝对积分 $\le P\int c_3\,du\le P\sqrt{s/\omega}$，因实际 $\Delta u\le P s/\omega^2$。故 $\dot v=\omega(1+o(1))$，$p$ 的绝对改变量 $o(1)$，连续性闭合。两解都穿过脉冲，$u$ 和角坐标均不触及规定边缘。并有
\[
    \|E\|_{L^2_\tau}\le P,\qquad \|N\|_{L^1_\tau}\le P,\qquad
           \|\dot u\, c_3\|_{L^2_\tau}\le P.                     \tag{30}
\]



### 7.2 从潮汐预算恢复端点矩阵的短向方程

在各自观察线上取相同的 $v$ 为参数。记 $w=\dot v/\omega$ 和
\[
                     B_0(v)=w\,G^\#\tilde\chi_4.
\]
$\tilde\chi_4=F_z^{-1}\chi_4 F_z$ 是拉回的端同态。下文 $B_0$ 在两解均 $\le P$，在旧解 $\le P\sqrt{J_*}$。因 $M_{AB}=-g(V,\nabla_{K_A}K_B)$，有
\[
 M=\dot v\,G^\#\tilde\chi_4+\dot u\,G^\#\tilde\chi_3
              -\Gamma^{\rm ang}_{CAB}Y^{\# C}.
\]
角向 Christoffel 用 $G^\#$ 降指标。由 (30) 得 $\|M-\omega B_0\|_{L^2_\tau}\le P$，$\|M\|_{L^2_\tau}\le P\sqrt{\omega s}$。在 §1 的标架中 $U_A=W_A-p_A Z$（此处 $Z=V-k/\omega_\tau$）与 $Z$ 正交，自身 Gram 为 $G^\#$。故
\[
                \dot W^t\dot W=M(G^\#)^{-1}M+
                                    O(P[E|M|+E^2]).
\]
现在假定 (26)。由 (1) 积分，保留上式的二次主项，得
\[
   B_0(v)=C_0+
      \int_0^v w^{-1} B_0(G^\#)^{-1} B_0\,dv'
                   +\mathcal R(v),\qquad
          \|\mathcal R\|_{L^2_v(0,s)}\le P/\sqrt\omega .          \tag{31}
\]
常矩阵 $C_0$ 不给上界，两个解可取不同常数。验证误差：在 $M/\omega$ 的积分式中用 $M=\omega B_0+O_{L^2_\tau}(P)$，左端损失 $P/\sqrt\omega$ 的 $L^2_v$，二次积分和 (28)–(30) 的误差至多 $P\sqrt{s/\omega}$ 的点态量。潮汐先用 $H_{\rm tid}$ 分部积分，端项 $W^t H_{\rm tid} W/\omega$ 有 $L^2_v$ 界 $P/\sqrt\omega$，交叉积分至多 $P\|\dot W\|_2/\omega\le P\sqrt{s/\omega}$，常数归入 $C_0$。此处若直接删掉二次主项，误差可能比信号还大。

### 7.3 在同一 $v$ 比较两条真实轨道

记 $\delta$ 为沿两条轨道相减，与 (20) 的同点 $\Delta$ 区别。为减少符号，$\delta y,\delta F_z$ 指在轨道位置的值。由 (27)、$|z-z_*|\le P s/(\omega\sqrt{J_*})$、$|u-u_*|\le P s/\omega^2$，
\[
 |\delta y|+|\delta F_z|\le P s\left[
      \frac{\omega^{4\epsilon}A}{\sqrt{J_*}}+
      \frac1{\omega\sqrt{J_*}}+\frac{s}{\omega^2 J_*}\right].
                                                                    \tag{32}
\]
并有
\[
 |\delta G^\#|+|\delta w|\le P\left[
                  \frac{\omega^{4\epsilon}A}{J_*}+
                     \sqrt{s/\omega}\right]=:\mathcal D .          \tag{33}
\]
$G^\#$ 用坐标同点差、(32) 和 $\int_{u_*}^{u_*+Ps/\omega^2} c_3\le P\sqrt{s/\omega}$。$w$ 用 (29)，在同点 $s|\Delta p_4|\le P\omega^{3\epsilon}A/J_*$。旧 $p_4$ 的 $u$ 变化由 (12) 至多 $P(s/(\omega^2 J_*)+\sqrt{J_*s/\omega})$，其角向 Lipschitz 常数 $\le P$。后一项可直接在 (12) 第三式对角求导，唯一麻烦的 $\partial_y\chi_3$ 用 $Q=G^{-1}\partial_yG$ 作 (23) 的微分版，移导给 $\chi_4$，再用 $|\partial_y\chi_4|\le P$、$|\partial_u\chi_4|\le P(j^{-1}+c_3\sqrt j)$、$\int j^{-1}\le P$。没有假定射线上的大角导可直接忽略。上述比较只用旧解的偏导，因为两者在撇轨道的位置先用同点差。$v\le s/3$ 上 (32)、(33) 的 $A$ 均可换成 $A\omega^{-1}$。



记 $D_{\rm sig}=A/(s\sqrt{J_*})$。在撇轨道位置，用 (20) 给 $\delta B_0$ 的主项
\[
 w'\,(G^\#)' (F_z')^{-1}
                (\Delta\chi_4)(u',v,y') F_z'.
\]
余项按绝对值至多
\[
  P\left[
     \mathcal D\sqrt{J_*}+|\delta y|+|\delta F_z|\sqrt{J_*}
           +\frac{s}{\omega^2 J_*}+\sqrt{J_*s/\omega}\right].
\]
最后两项用旧 $\partial_u\chi_4$ 的界。由 (16)，$J_*/A\le\omega^{3/16+o(1)}$，$A^{-1}\le\omega^{11/16+o(1)}$，$sP\omega^{4\epsilon}=o(1)$。故余项至多 $\omega^{-c(d)} D_{\rm sig}$，某固定 $c(d)>0$。各矩阵及逆代价为 $P$。在 $v\le s/3$，同点差也只有 $P\omega^{3\epsilon-1} A/(sJ_*)=o(D_{\rm sig}/P)$。因而
\[
 \begin{array}{ll}
     |\delta B_0|\ge D_{\rm sig}/P & (|f_1'(v/s)|\ge c_1),\\
     |\delta B_0|\le \omega^{-c(d)}D_{\rm sig} & (0\le v\le s/3).
 \end{array}                                                       \tag{34}
\]
$c_1$ 选得使第一集有固定正长度比例。

### 7.4 矛盾

由 (31) 在两解相减。二次项差可用 $P|\delta B_0|+P\mathcal D J_*$ 控制，因为先把系数换到撇解再作矩阵差，系数差仅乘旧 $B_0$ 的平方。由此
\[
 \inf_{C\ {\rm 常矩阵}}\|\delta B_0-C\|_{L^2_v}
    \le Ps\|\delta B_0\|_{L^2_v}
             +Ps^{3/2}\mathcal D J_*+P/\sqrt{\omega}.
\]
由 (34) 首端的空白部分，第一项的全范数至多常数乘左端加 $\sqrt s\,\omega^{-c(d)}D_{\rm sig}$。吸收；其余项均 $o(\sqrt s\,D_{\rm sig}/P)$，因为 $s\mathcal D J_*/D_{\rm sig}=o(1/P)$ 和 (16) 的第三式。但 (34) 的两个区间给左端至少 $\sqrt s\, D_{\rm sig}/P$，矛盾。$\square$

### 7.5 明确的泛型推论

固定 R3-I §1 的剩余连续点 $D$。若沿公共 $T$，某 $G_N(D)$ 的固定正份额标签在同一端有同一前沿、同一幂次量词的 (15) 之前的频率和面积界，并且满足以下两项，则不可能：

1. 原解在这些标签有 §6 的区域、旧解条件和 §7 入口条件，前段在初片未动部分的依赖域。极化可从固定有限帽中选一，仍保留正份额。
2. 对 §5 的选串和任意充分大固定 $d$，至少固定比例的选中标签，在命题 3 的实际受扰解仍有 §6 所述局部矩形及 (18)。比例与 $d$ 无关。可先用逐标签自己的坐标，然后要求所有次幂的量词在保留的份额上一致。

由 §5 取 $d$，或直接取全阶收敛对角列。命题 5 使这些原有标签在新解都不再满足 $B\le N$，违反 R3-I (1)。命题 3 给真正无对称 AF 初值，§6–7 没有假定新解的出口或端点存在。然而第 2 条的矩形及高阶角界要从原初值动力学推出，依然不能当作无条件结论。下面试图削弱它。



## 8. 从一张入射面取得开矩形。避开径向曲率本身

以下是独立的加强候选。与 R2-I §§7–11 的曲率能量不同，最高交换只作角导，**两个纯零向 Weyl 分量都不出现**。从 [Luk–Rodnianski 对相交脉冲的重整化思路，§1.8](https://arxiv.org/pdf/1301.1072#page=13) 取得启发，这里改用两个截面标量及二基形的角微分，直接从 (12) 闭合。要点是允许任意快径向振荡，以及随频率而变的对数长区间。下文不以该文为这些尺度估计的依据。

### 8.1 输入

保持 §5 的尺度，先在一张角片上取一张由原解供应的光滑首达入射面 $v=0$，从 $S_T$ 到常仿射高 $U$（允许每个标签有各自的 $U$）。无割无焦，角半径至少 $P^{-1}$。取常数 $a_*>U$，作
\[
 u=a_*(1-e^{-w}),\quad h(w)=a_*e^{-w},\quad 0\le w\le W,\quad
 v=s z,\quad 0\le z\le1 .
\]
设 $a_*\asymp T,\ h(W)\ge(P\omega)^{-1}$，所以 $W=O(\log\omega)$。例如 $a_*=U+1/(\omega\log^2\omega)$。入口须如 §6 在 $U$ 之前留出 $s^{1/2}/\omega^2$。记 $P$ 仍为 $\omega^{o(1)}=s^{-o(1)}$。在长面上只给以下输入，对任一预先规定的有限角阶数 $n$ 取足够的固定阶 $m\ge n+30$。

* $G,G^{-1}$ 至 $m+6$ 阶角导数 $\le P$。以下 $\chi_3$ 用 $\partial_w$，$\chi_3=G^{-1}\partial_wG/2$ 在 $z=0$。设
\[
 F(w)=1+\|\chi_3(w,0,\cdot)\|_{C^{m+5}_y},\qquad
 f(w)=\sup_y|\chi_3(w,0,y)|_G,\quad
 \int_0^W F^2\,dw\le P,\quad
 \int_0^W f\,dw=o(|\log s|).                                    \tag{35}
\]
无 $\partial_w\chi_3$ 界，无 $\sup_w F$ 界。初始角点和 $w=0$ 的真实短边按命题 3 及 (14)，底角标和原入射标统一。这里对短边只要求 $G,G^{-1}$ 等角几何的 $m+6$ 阶界为 $P$，在短方向的**一次**导数及相应角导数至多 $sP$。由 (14) 的导数界、$\sigma_1>0$ 和仿射约束成立；$m$ 可以大于 $d$，因为 $P_T$ 的全部角导数有界，不对 $f_1$ 取多次短导。入射角坐标与初始极化图之间仍按固定有限阶界 $P$。

**命题 6（先验及延拓候选）。** 两份解均能在略缩角片完成 §6 的矩形，且 (17)–(19) 成立至角阶 $n$。只用 (35) 的短向无关的输入。此时 $j^{-1}\le P$，故并不涵盖 §§6–7 所允许的最坏面积塌缩；好处是不用给新解先验条件。下文给出闭合估计和应当重点复核的局部化。

### 8.2 角面闭合的处理

先把自由特征资料延拓到一个坐标环面上，免去最高阶角椭圆估计的边值。取平滑映射 $\Phi:\mathbb T^2\to$ 原圆盘内，在核心小盘恒等，像在有余量的内盘，外部为常值，导数 $\le P$。把初始 $G(w,0,y)$ 的**矩阵分量**改成 $G(w,0,\Phi(y))$，$G(0,z,y)$ 及角点挠率同理。这里没有乘 $D\Phi$，不是用退化映射拉回度量。沿各零生成元的仿射约束只在固定角标求导，故矩阵分量的延拓仍精确满足约束；角点两侧相容，挠率为自由角点资料。其余角联络和横导全部在新环面数据上按 null 约束重算，不将它们原样复合。任意所需角球上的局部存在可用 Rendall 的局部结果，或在环面的有限角图使用同一局部论证。估计和延拓先在环面做，不将环面拓扑当作物理解的任何假设。



### 8.3 一阶角变量、迹和散度

至 §10 用重标后的双零变量。现在 $k=\partial_w,\ L=\partial_z+b\partial_y$，$g(k,L)=-q$，$q=s h(w) Q$，$Q=1$ 在两边，$b=0$ 在 $w=0$。令 $\mathscr L_i$ 为角张量上 $\partial_w$ 或 $\partial_z+\mathcal L_b$，即沿零方向的角 Lie 导，标量上记 $D_i$。仍用 (12)，还用交换 $3,4$ 及 $a,d$ 的对偶式。记
\[
 C_i=\operatorname{div}\chi_i-\nabla\theta_i,\quad
 K=K_G,\quad R=\operatorname{curl}a,\quad
 \mu_a=\operatorname{div}a-K,\quad\mu_d=\operatorname{div}d-K .
\]
$R$ 的 curl 方向约定使 $\int C\cdot(*\nabla R)=-\int R\operatorname{curl}C$。因 $a+d=\nabla\log Q$，$\operatorname{curl}d=-R$。直接有
\[
\begin{array}{ll}
 D_i K=\operatorname{div} C_i-\theta_i K,&
 \mathscr L_4 a=\theta_4 d+C_4,\qquad
             \mathscr L_3 d=\theta_3 a+C_3,\\
 D_4 R=\operatorname{curl} C_4+\operatorname{curl}(\theta_4 d)-\theta_4 R,&
 D_3 R=-\operatorname{curl} C_3-\operatorname{curl}(\theta_3 a)-\theta_3 R,\\
 D_3(\theta_3/Q)=-\theta_3/Q-|\chi_3|^2/Q,&
 D_4(\theta_4/Q)=-|\chi_4|^2/Q .
\end{array}                                                       \tag{36}
\]
第一式用 $\mathscr L_i G=2G\chi_i$ 的二维曲率变分，末行是非仿射 Raychaudhuri。消去 $\operatorname{div}C_3$ 得
\[
 D_3\mu_d=\operatorname{div}(\theta_3 a)-2\chi_3:\nabla d
      -(2\operatorname{div}\chi_3-\nabla\theta_3)\cdot d
                              +\theta_3 K .                      \tag{37}
\]
$D_4\mu_a$ 交换指标。于是最高阶可以在 $C_i,K,R$ 及两个 $\mu$ 上关掉，而不需要纯零方向的两次曲率。

准确的角主部为
\[
 \begin{split}
 \mathscr L_4 C_3&=\tfrac q2(\nabla K-*\nabla R)+E_{43},\\
 \mathscr L_3 C_4&=\tfrac q2(\nabla K+*\nabla R)+E_{34}.
 \end{split}                                                       \tag{38}
\]
余项是固定系数的下列型式的和（$e=a,d$ 任取）
\[
  q(e K+ e\nabla e + e^3)+
                   \chi_3\nabla\chi_4+\chi_4\nabla\chi_3 .        \tag{39}
\]
核对：$D_4\chi_3$ 的含角主部为 $q\,\mathrm{sym}\nabla d-qKG/2$，Lie 导和屏导之差为二基形乘积。对其作 $\operatorname{div}-\nabla\operatorname{tr}$，用
$\operatorname{div}\mathrm{sym}\nabla d-\nabla\operatorname{div}d
=\tfrac12 *\nabla\operatorname{curl}d+K d$
即可。交换角联络给 $\nabla\chi_4$ 乘 $\chi_3$，微分 $q$ 用 $\nabla\log q=a+d$。因此 (39) 没有漏掉 $p_3,p_4$ 及其角导数。式 (36)–(38) 有两对正号能量，关键是可以只在这两对上做最高角交换。

### 8.4 两张初边的量

在 $z=0$，$a=-d$，由 $\mathscr L_3d=\theta_3 a+C_3$，坐标下沿生成元先积分 $d$。同阶未知只乘 $\theta_3$，其绝对积分 $o(|\log s|)$，其余每阶来自 (35) 和低阶归纳，故角导至 $m+3$ 都为 $P$。$K,R$ 及两 $\mu$ 至 $m+1$ 也为 $P$。由 (12) 前两式，$\chi_4$ 为 $sP$；用平移或在坐标下先解零阶再逐阶，未知的同阶乘子只有 $\chi_3$ 的内在范数，屏平移矩阵由两端 $G$ 控制。$p_4$ 亦为 $sP$，且 $\partial_w\log q=-1$。在 $w=0$ 上先知 $\chi_4$ 及角导为 $sP$，$d=-a$，用短向相同方程得 $a,d,K,R,\mu$ 为 $P$，$\chi_3$ 由角点与短向方程为 $P$。这里 $\chi_3(0,0)$ 受重标 AF 角点几何控制。所有初边估计都只用到 $m+6$ 之内。



## 9. 对数长矩形上的能量闭合

### 9.1 范数和连续性界

$|\cdot|_j$ 表示每个截面取 $0$ 至 $j$ 共变角导的内在 $L^2$ 范数和。$X=(K,R)$。$\sqrt q|T|_m$ 在范数表达中意为在**求导以后**乘 $\sqrt q$；因 $Q$ 在 1 附近，等价于乘 $\sqrt{s h}$。置
\[
\begin{array}{ll}
 A_3=\sup_z\||C_3|_m\|_{L^2_w},&
 B_3=\sup_w\|\sqrt q\,|X|_m\|_{L^2_z},\\
 A_4=\sup_w\||C_4|_m\|_{L^2_z},&
 B_4=\sup_z\|\sqrt q\,|X|_m\|_{L^2_w},\\
 M_e=\sup_{w,z}\sqrt q\,|\mu_e|_m\quad(e=a,d).&
\end{array}
\]
此处 $A_i,B_i$ 是通量，与 §4 的端同态无关。在任一已有的小矩形上先取
\[
 \begin{aligned}
 A_3+B_3&\le s^{-.02},& A_4+B_4&\le s^{.40},&
 M_a+M_d&\le s^{.35},\\
 |X|_{m-1}+|(a,d)|_m&\le s^{-.02},&
 |\chi_3|_m&\le s^{-.02}F(w),&
 |\chi_4|_m&\le s^{.75}.                                         \tag{40}
 \end{aligned}
\]
低阶先令 $G,Q,a,d$ 的 $C^{m-12}$ 角坐标分量与 $z=0$ 差 $\le s^{.1}$，$\chi_3$ 与初值的差 $\le s^{.1}F(w)$，$|\chi_4|_{C^{m-12}}\le s^{.8}$。其余的低阶几何常数由给定的 $P$ 控制。记 $g_3(w)=f(w)+s^{.08}F(w)$，则
\[
 |\chi_3|_{\infty,G}\le g_3,\qquad
  \int g_3=o(|\log s|),\qquad \|g_3\|_2\le P .
\]
采用角不变量的最高阶是为了把 $g_3$ 前的常数限制在仅依赖阶数的绝对常数 $C_m$，不能把 $P g_3$ 当作可作次幂 Gronwall 的系数。角低阶的 $C^k$ 与 $H^k$ 比较、乘积余项可以有 $P$ 代价。由 (12) 及其对偶在短向积分，$|p_3+1|\le P s^{.8}F(w)$，$p_3=\partial_w\log q$；沿长向积分得 $|p_4|\le Ps^{.8}$。故乘 $\sqrt q$ 在长向有 $-1/2$ 的有利项，余项仍可直接积分。$F(w)$ 允许有任意高尖峰，所有下文的积分最多需要 $F^2$。

### 9.2 角椭圆与迹

短记 $D_i^*=|C_i|_m$，$X^*=|X|_m$。有
\[
\begin{aligned}
 |\chi_3|_{m+1}&\le C_m D_3^*+P s^{-.02}F,\qquad
 |\chi_4|_{m+1}\le C_m D_4^*+P s^{.75},\\
 |(a,d)|_{m+1}&\le C_m(X^*+|\mu_a|_m+|\mu_d|_m)+P s^{-.02}.
\end{aligned}                                                       \tag{41}
\]
这些在 (40) 下成立。说明如下。对一形式的 $\nabla^m$ 作带张量系数的 div–curl 估计，对二阶无迹张量的 $\nabla^m$ 作二维散度估计。最高的一次角导平方积分分别等于散度、旋度平方和，或两倍散度平方，加上曲率乘该张量平方的积分。直接在正交标架展开并分部积分，交换两次微分即出曲率。将 div 移过 $m$ 个导数产生 $K$ 至 $m-1$ 阶乘原量的低阶导，最高系数为绝对常数。故第三式直接成立。前两式还需同阶的 $\theta_i$，因为 $\operatorname{div}\hat\chi_i=C_i+\nabla\theta_i/2$。若记 $T_i=|\theta_i/Q|_{m+1}$，则需先在前两式右边加 $C_m T_i$；$\nabla\log Q=a+d$，故微分 $Q$ 的其余项已在余项预算中。

对 (36) 最后一行作 $m+1$ 阶角导，主项由 $C_m |\chi_i|_\infty(T_i+D_i^*)$ 控制。交换 Lie 导和角导只出现 $\nabla^j\chi_i$ 乘该标量的剩余角导，连最高两项用同一界。具体由
$\mathscr L_i\Gamma^A_{BC}=\nabla_B(\chi_i)^A_C+\nabla_C(\chi_i)^A_B-\nabla^A(\chi_i)_{BC}$
可见，当作用于标量时至少留一阶在标量上。度量范数与面积变动的同阶系数也由 $C_m|\chi_i|_\infty$ 控制。因此忽略长向的负项，
\[
 \begin{aligned}
 \partial_w T_3&\le C_m g_3(T_3+D_3^*)+P s^{-.02}F^2,\\
 \partial_z T_4&\le C_m P s^{.8}(T_4+D_4^*)+P s^{1.50}.
 \end{aligned}
\]
任意乘积中至多一项超过低阶的界，使用 $m\ge 30$。在短向的 $P s^{.8}D_4^*$ 可按 $A_4\le s^{.40}$ 积分。初边的 $T_i$ 也由 §8.4 控制，故 $T_3\le P s^{-.02}$，$T_4\le sP$，得到 (41)。注意这里不需给 $\partial_w\chi_3$ 或 $\partial_z\chi_4$ 上界。



### 9.3 两散度的最高阶

记 $Y=\sqrt q X^*$，$D_e=\sqrt q|\mu_e|_m$。由 (37)、(41) 得
\[
\begin{aligned}
 \partial_z D_a&\le P s^{.75}(D_a+D_d+Y)+
                      P\sqrt s\,(D_4^*+s^{.70}),\\
 \partial_w D_d&\le C_m g_3(D_a+D_d+Y)+P s^{.8}F D_d+
                      P\sqrt s\,(D_3^*+s^{-.04}F).
\end{aligned}                                                       \tag{42}
\]
这里只在 $D_e$ 的演化中真正对 $q$ 开根加权求导，用 $p_i$ 的界。核对长向的最高项：两个角导落在散度前后的最高一项可写成 $\chi_3$ 乘 $(a,d)$ 的 $m+1$ 阶角导或 $\chi_3$ 乘 $K$ 的 $m$ 阶角导，故仍只有 $C_m g_3$。若至少一个角导在 $\chi_3$，则另一份只到 $m$ 阶，或由 (41) 的 $D_3^*$ 乘低阶角量，均在末项中。Lie 导交换产生 $\nabla^j\chi_3$ 乘 $\mu_d$ 的 $m-j$ 阶，$j>0$ 时 $\mu_d$ 至 $m-1$ 阶由 (40) 已控。短向同理。对 $z$ 积分用 $B_3$，先得 $M_a\le P\sqrt s$；再对 $w$ 积分用 $B_4$ 和 $\int g_3 Y\le P B_4$，得 $M_d\le P s^{.40}$。这里每张初边的加权值 $\le P\sqrt s$。

### 9.4 两对通量

用几何角导交换 (36)、(38) 至 $m$ 阶，按内在范数将主项以外的项记为 $\mathcal E_{ji}$（$C_i$ 在另一方向的方程），$\mathcal F_i$（$X$ 在本方向的方程），阶数求和。保留下列有余量的界：
\[
\begin{aligned}
 \mathcal E_{43}+\mathcal E_{34}
 &\le C_m g_3 D_4^*+P s^{.75}D_3^*
       +P s^{.65}F+P\sqrt s(Y+D_a+D_d),\\
 \sqrt q\,\mathcal F_3
 &\le C_m g_3 Y+P F(D_a+D_d)
                    +P\sqrt s(D_3^*+s^{-.04}F),\\
 \sqrt q\,\mathcal F_4
 &\le P s^{.75}(Y+D_a+D_d)
                    +P\sqrt s(D_4^*+s^{.70}).
\end{aligned}                                                       \tag{43}
\]
为避免在这些界中隐入导数损失，逐类核算如下。

* (39) 中含 $q$ 的角项最高为 $q e\nabla^{m+1}e$ 或 $q e\nabla^mK$，及对 $q$ 求角导后的同类项。以 (41) 控制即为 $P\sqrt s(Y+D_a+D_d)$ 加 $P s^{.9}$。交换曲率产生 $\nabla^{m-1}K$ 乘低阶量，也被 $s^{.9}$ 项吸收。
* (39) 两份二基形的最高项按 (41) 给 $C_m g_3 D_4^*$ 和 $P s^{.8}D_3^*$。未到顶时一份是低阶，另一份至多 $m$ 阶，代入 (40) 得 $P s^{.70}F$。Lie 导与角导交换给 $\chi_j\nabla^m C_i$ 或至少一个角导在 $\chi_j$ 的项，按同一规则。主通量内积随时间变化另有同阶 $C_m g_3$ 或 $P s^{.8}$。
* (36) 的 $X$ 方程在 $\operatorname{curl}(\theta_i e)$ 的顶部是 $|\chi_i|_{\infty}|e|_{m+1}+|e|_\infty|\chi_i|_{m+1}$，其余的 $\chi_i X$、交换项如 (42)。交换 $\operatorname{div} C_i$、$\operatorname{curl} C_i$ 需要 $K$ 至 $m-1$ 阶乘 $C_i$ 的低阶，可用 (40)。这些项给 (43) 后两行。

在 $(C_3,X)$ 的能量中，取 $2|C_3|^2$ 配 $q|X|^2$，按交换后的每阶相加。$z$ 微分前者，$w$ 微分后者。另对 $(C_4,X)$ 交换 $w,z$。主角项按 div 和 curl 的伴随符号完全抵消，$q$ 的角梯度给 $P\sqrt s D_i^*Y$。长向的 $q_w/q=-1+O(Ps^{.8}F)$ 负项可扔掉。下列积分均可作在任意子矩形。



第一对，注意
\[
 \|D_3^*\|_{L^2_{w,z}}\le A_3,\quad
 \|g_3 D_4^*\|_{L^2_{w,z}}\le P A_4,\quad
 \|Y\|_{L^2_{w,z}}\le B_4,\quad
 \|g_3Y\|_{L^2_{w,z}}\le P B_3 .
\]
用 (40)、(42)、(43)，$D_3^*\mathcal E_{43}$、$Y\sqrt q\,\mathcal F_3$ 及其余误差的积分至多 $P s^{.35}$。通量的初始平方 $\le P$，故 $A_3+B_3\le P$。第二对保留 $C_m g_3(D_4^*)^2$ 作长向 Gronwall，其他误差总积分 $\le P s^{1.02}$：例如 $D_4^*s^{.65}F$ 至多 $P s^{1.05}$，$s^{.75}D_4^*D_3^*$ 至多 $P s^{1.13}$，$\sqrt{s} YD_4^*$ 至多 $P s^{1.30}$。$q_z$ 的能量贡献用 $L\log q=p_4$，因角 Lie 导已经包括漂移的分部积分。初始平方 $\le Ps$，$C_m\int g_3=o(|\log s|)$，所以 $A_4+B_4\le P\sqrt s$。这给 (40) 第一行的严格改进。

### 9.5 无权量及低阶改进

$X$ 的 (36) 短向积分至 $m-1$ 阶，$C_4$ 只用 $A_4$，其余用 (40) 即得 $|X|_{m-1}\le P$。对 $\chi_3,\chi_4$ 分别在短、长另一方向积分 (12) 及对偶。含角最高项是
$q|\nabla(a,d)|_m\le P\sqrt s(Y+D_a+D_d)+P s^{.9}$。两二基形乘积及 Lie 交换，短向共 $\le P s^{.70}F$，长向只另保留 $C_m g_3|\chi_4|_m$ 并把余项估为 $P s^{.78}F$（$s^{.8}$ 的低阶 $\chi_4$ 乘 $s^{-.02}F$，其余若高阶在 $\chi_4$，可能要保留 $P F|\chi_4|_{m-1}$）。对最后的低一阶项，先按阶数从 $m-12$ 起递增：含角最高项的 $w$ 积分 $\le P s^{.85}$，低阶初始界 $s^{.8}$，导落在高阶 $\chi_3$ 时 $\le P s^{.78}F$，故每步 Gronwall 均给 $P s^{.78}$ 或更小。这里每次只乘有限个 $P$。得
\[
               |\chi_3|_m\le P F,\qquad |\chi_4|_m\le P s^{.78}.
\]
由 (36) 的 $\mathscr L_4 a$ 先得 $|a|_m\le P$，$\mathscr L_3 d$ 中同阶 $d$ 系数仅为 $C_m g_3$，$\chi_3$ 和 $a$ 的 $m$ 阶已改进；低于 $m$ 阶的 $d$ 按同一递增处理。故 $|d|_m\le P$，(40) 全部改进。

将共变导界转回原角图，先在 $w$ 方向用 $\partial_w\Gamma=\nabla\chi_3$ 的上述精确组合逐阶恢复角联络。零阶右边用 $P F$ 界，更高的第 $r$ 阶坐标导数只用到联络至 $r-1$ 阶及 $\chi_3$ 的 $r+1$ 阶共变导数。点态通过角 Sobolev，用起始低阶坐标控制或对张量模作一阶 Kato 再作二维嵌入，$P$ 代价足够。故可将坐标控制恢复至 $m-5$ 阶，$Q$ 由 $a+d$ 恢复，$b$ 用 (12) 得 $sP$。$p_4$ 的角导由 (12) 得 $P s^{.78}$。在短方向积分 $G,Q,a,\chi_3$ 及 $d=\nabla\log Q-a$，到 $m-12$ 阶的差至多 $P s^{.78}$，$\chi_3$ 的差多乘 $F(w)$。再对 $\chi_4$ 用 (12) 沿长向积分至 $m-12$ 阶，低阶归纳时先只用 $P$ 的角几何及 $P F(w)$ 的角化 $\chi_3$，同阶系数只有 $C_m g_3$，用初值 $sP$ 得 $\chi_4$ 的 $sP$ 界。这就同时改进低阶。恢复后 $p_4$ 在所需较低阶也为 $sP$。



## 10. 从估计到原发展

### 10.1 固定参数下的延拓

先在环面和固定 $T$、固定有限串上工作。使用 (40) 的连续性估计时，可在 $w+z\le t$ 的已有区域取所有子矩形。每个点的过去矩形都在其中；若写 $A_i,B_i$ 为该区域所有矩形的上确界，上述每步只用同一矩形或其子矩形。两初边的内侧有光滑解，按 Luk 的长边存在结果，或从交角逐次用 Rendall 的局部定理向前推进。对固定参数，各初边所有角向和法向 jets 有限，但常数未用于 §9 的重标能量。为说明没有在延拓时偷用纯零向曲率界，给出恢复方法。

由 (12)、(36) 及 $\partial_w G=2G\chi_3,\ \mathscr L_4 G=2G\chi_4$，可求所有低阶混合导。$\chi_3$ 的一次纯 $w$ 导，用短向的 $\chi_3$ 方程微分 $w$，运输未知 $\partial_w\chi_3$；$a,d$ 的 $w$ 导由 (36) 及 $a+d=\nabla\log q$，$p_3$ 由短向交方程，$K_G$ 的 $w$ 导由 (36)，$b$ 的 $w$ 导直接已知。其余 $\chi_4$ 在 $w$ 方向已给。故仅含一阶线性未知，初值在 $z=0$，$F$ 的点态上界只对固定参数使用。在 $z$ 方向同理可由长向方程微分 $z$ 求 $\partial_z\chi_4$；此时需 $\partial_z b$，将 $\partial_w b$ 方程微分 $z$，$\partial_z a$ 由 (36)，$\partial_z d$ 和 $\partial_z q$ 用 $p_4$。$p_4$ 的 $z$ 导由其长向方程微分 $z$ 求，$p_3$ 的 $w$ 导同理用对偶。逐阶按同一规则，先恢复角几何及已知方向的导数，剩余的 $\partial_w^r\chi_3,\partial_z^r\chi_4$ 分别沿另一方向解线性输运，$\partial_w^r p_3,\partial_z^r p_4$ 可放在其后。每固定阶只损失固定个角导，譬如按每级至多四阶预留；为恢复类空局部存在所需的八阶可以在最初把 $m$ 再提高 50。固定参数下所有界有限，$q$ 和角特征值有正下界。

若有首次不足的 $w+z$ 高度，取此前的类空叶，使用普通内部光滑 Cauchy 延拓，波坐标中初始有限阶界给固定参数的一致时间，光学函数和角标由常微分方程恢复。靠近 $w=0$、$z=0$ 的边先用两边光滑领，另两边为零出流，亦可先略扩自由资料至更大端值再取内片，估计在原矩形上不变。因此得到整个矩形。



### 10.2 回到角片和物理发展

由 $q\le sP,\ G,G^{-1}\le P,\ b=O(sP)$，因果曲线角速率相对 $w+z$ 至多 $P\sqrt{s}$。在角片内核的边以速率 $s^{1/3}$ 收缩，整个长度 $W+1$ 只损 $o(1/P)$，侧面严格出流。故所用区域与外面的人为延拓无关。只保留 $w<W$ 内点与 $z<1$ 的内点足够作检测，若需端面可选稍大参数。旧数据在 $v=0$ 的所有横导与从原来内侧的解相容；新数据也是如此，因为 (11)、(14) 在角点全阶平坦，特征输运给完整的匹配。$w=0$ 一边在命题 3 的真实 AF 局部区域中。

这里补充无精确向外初值空领时的识别。保留原解中 $\Sigma$ 内侧的开未来依赖域 $O$。所用 $v=0$ 是其光滑边界片，$\Sigma$ 后每个内点都严格割前。沿缩小后的片把 $O$ 与上节所得新侧开带接合，在边界本身用共用的高斯零图。前述横向 jet 相同使接合光滑真空。用新数据的一小块全初始 Cauchy 领补齐 $\Sigma$ 及 $\Sigma$ 以下；与 $O$ 的重叠由内侧 Cauchy 唯一性识别，与角点及 $w=0$ 附近的重叠由命题 3 和相交特征唯一性识别。可把此领取到除角点附近外不触及所用入射紧片：去掉小初段后它与初片为不交紧块，旧解中取足够早的类空截断即可，未使用的端只取更小局部领。接合的拓扑可直接用 $O$ 的边界坐标逐一补入 $v\ge0$，只补入所需的相对开片，未补入的割点和侧面不复制。初始领在重叠紧段留更大的一致识别域再取内片，故不会沿接缝留下两份极限点。

从新带向过去不能经角侧和上边逃走，$w,z$ 单调，固定参数内部有普通紧性，只能先达 $w=0$ 或 $z=0$。$w=0$ 的过去由局部 AF 补区下接初始环；$z=0$ 沿生成元到初片，或进入 $O$，此后直到初片都留在旧的内侧依赖域。初始领也只保留依赖初片的部分。故所拼区域是同一初值的发展，可按最大性进入 MGHD。本步依赖真首达片的单侧性；若只给一张没过焦点的浸入面而在其他地方已割，不能照搬。

最后换回 §6 的 $u,v$，$q$ 换为 $Q$，$a,d$ 不变；$\chi_4/s$ 和角导受 $P$ 控制。长面的 $\int\sup|\chi_3^{\rm aff}|^2du$ 是 $\int\sup|\chi_3|^2 h^{-1}dw\le P\omega$，其余 (17)–(19) 直接成立。这完成命题 6 候选。在 §7.5 中，条件 2 和条件 1 中关于 $v>0$ 的部分因而都可用一张**原解**光滑割前片上的 (35)、角几何及端点余量替代。若要适应任一有限 $d$，在原解的所选标签上应对每一固定角阶数有相应次幂界，或通过越来越好的子列统一；不可在知道 $d$ 后擅自把可用份额改为趋零。



## 11. 去掉 (35) 的上确界积分小量

保留 $F$ 的平方积分界。若长面初扩张负并且在所用整个角片还可向未来割前走 $c h(W)$ 的仿射长，则 (35) 的 $\int f=o(|\log s|)$ 可去掉。实际 $m_3=-\operatorname{tr}\chi_3$ 在 $z=0$ 满足
\[
 \partial_w m_3=-m_3+|\chi_3|^2,\qquad
 \int|\chi_3|^2 dw=m_3(W)-m_3(0)+\log(J(0)/J(W)).
\]
$m_3(W)\le 2/c$ 由聚焦，$\log(J(0)/J(W))\le\log P=o(|\log s|)$，故 $\sup_y\int|\chi_3(w,0,y)|dw=o(|\log s|)$。甚至只需 $m_3(W)\le P$，将方程先除以 $1+m_3$ 用 Cauchy，见 R2-I §10.1。以下说明**逐线**绝对积分小量即可，不误用为 $\int\sup$。

### 11.1 正则化的权

取 $\delta=(1+\int F)^{-1}$，定义
\[
 \zeta=(|\chi_3(w,0,y)|_G^2+\delta^2 F(w)^2)^{1/2},\qquad
 \mathcal W=\exp\left(-C_*\int_0^w\zeta(w',y)dw'\right)
\]
其中 $C_*$ 仅按 $m$ 取充分大。$1/\delta\le P$，$\mathcal W,\mathcal W^{-1}\le P$，且
\[
  |\nabla_y\log\mathcal W|\le P,\quad
  |\nabla_y\sqrt\zeta|\le P\sqrt F,\quad
  |\chi_3(w,z,y)|_G\le2\zeta(w,y).
\]
末式由低阶连续性界。用 $\delta F$ 正则化很重要，若仅放固定小常数，第二项的导数代价可能是 $P F$，会在径向出现不可用的 $F^{5/2}$。上式利用 $\zeta\ge\delta F$ 及一阶角导 $P F$。不对 $F$ 求导。$\partial_w\mathcal W=-C_*\zeta\mathcal W$，$L\log\mathcal W=b\cdot\nabla\log\mathcal W=O(sP)$。



### 11.2 加权最高阶

不改变任何连续性指数，权只在长向需要控制同阶自项时用。其他地方将 $g_3$ 换成 $P F$ 直接按 $L^1,L^2$ 积分。

1. 初边和低阶的逐线长向输运先定 $y$ 作，再取上确界。凡沿 $w$ 有自项 $C_m|\chi_3|$ 的同阶平方能量改乘 $\mathcal W$，负项吸收。沿短向不需权。
2. 在 $T_3$ 的平方能量中，以 $\mathcal W$ 乘角导后的被积函数。最高交叉项是 $C_m\int\mathcal W\zeta |\nabla^{m+1}(\theta_3/Q)|\,|\nabla^{m+1}\chi_3|$。对 (41) 的角 Hodge 用权 $\sqrt{\mathcal W\zeta}$，即给 $\nabla^m\hat\chi_3$ 张量乘该权再作一次 Hodge，额外代价 $\le P\sqrt F\,|\chi_3|_m$。$T_3$ 最高阶自身项于是由 $C_*\int\mathcal W\zeta|\nabla^{m+1}(\theta_3/Q)|^2$ 吸收，$Q$ 在 1 附近，无 $P$ 放大最高系数。其余项在除以加权 $T_3$ 范数后至多 $P F D_3^*+P s^{-.02}F^2$，可积。故 (41) 仍按未加权范数使用，前两式中 $D_i^*$ 的最高系数依旧是无权 Hodge 的 $C_m$，加权只用来先界 $T_3$。
3. (42) 中 $D_d$ 的平方也用 $\mathcal W$。含 $g_3$ 的同阶 $\mu_d$ 项用权 $\sqrt{\mathcal W\zeta}$ 作最后一次一形式 Hodge，正如上一项，最高自项吸收。其余 $Y,D_a$ 的系数最多 $P F$，用 $B_4$、$M_a$。新的 Hodge 误差有 $\sqrt q\,P\sqrt F\,|(a,d)|_m$，外面还剩 $\sqrt\zeta\le P\sqrt F$，至多 $P s^{.48}F$。所得 $M_d$ 只多次幂代价。



4. 第一对通量已用 $B_3B_4\|g_3\|_2$ 交叉估计，不必加权。第二对通量中 $2|C_4|^2$ 和 $q|X|^2$ 同乘 $\mathcal W$，角分部积分多 $P\sqrt s D_4^*Y$，短向多 $PsY^2$。长向最高自项有 $C_*\zeta$ 吸收，涉及 $\nabla^{m+1}\chi_4$ 的部分同样先以 $\sqrt{\mathcal W\zeta}$ 作 Hodge，$T_4$ 已有 $sP$，额外项在积分中至多 $P s^{.75}F D_4^*$，仍在预算之内。
5. (40) 的无权改进部分需要长向最高自项时，均在求角导后用 $\mathcal W$；有角椭圆的部分已经列完。短向和不带未知自项的 $w$ 积分最多用 $F^2$。所以命题 6 在上述替换下仍得同一传递结论。

$F$ 的平方界也可改为对每一阶至 $m+7$ 的角导数分别给 $\sup_y\int|\partial_y^i\chi_3|^2dw\le P$。交换积分再用二维 Sobolev，角片缩放代价为 $P$，得原平方界。该替换对高角频强振荡仍有所要求。



## 12. 进一步去掉入射剪切的角导数。长面所有横向 jets

本节是一条更激进的低正则化结果，目前对 $z=0$ 的任意固定横阶成立，尚未直接控制 $z>0$。它可作下一步的实际起点。$w$ 和 $W$ 仍如 §8。在一张角片的闭合延拓上，仅要求
\[
 \sup_w\|(G,G^{-1})(w,0)\|_{C_y^m}\le P_m\quad\text{每固定 }m,\qquad
           \|\partial_wG(w,0)\|_{L^2_{w,y}}\le P .                \tag{44}
\]
$P_m=\omega^{o(1)}$ 可依赖 $m$。后一条在 §11 的逐线平方控制下自动成立，延拓时可用 $\sup_y\int|\partial_w G|^2dw$。这里连 $\partial_y\chi_3$ 的 $L^1_w$ 上界都不要求。$\partial_wG$ 高频方向不受限。

### 12.1 一个带参数的积分事实

记 $\mathcal A$ 为在每固定角阶的 $L^\infty_w H^m_y$ 都有次幂界，且有某个固定 $k$ 使一阶 $w$ 导数在 $L^2_w H_y^{-k}$ 有次幂界的量。$m$ 可逐项取大，$k$ 可随所构造的量而变。$W\le P$。乘积、任意固定角导数、逆有下界的矩阵求逆都保持这类。若 $A,B\in\mathcal A$，则
\[
                        \int_0^w A\,\partial_\rho B\,d\rho
                                \ \in\mathcal A .                 \tag{45}
\]
这里的乘积按光滑解计算，结论是固定阶界只需上述范数。证：在角环面取 Fourier 级数，对 $\langle\xi\rangle\ge\langle\eta\rangle$ 的项，$\xi$ 来自 $A$，$\eta$ 来自 $\partial_wB$。在每个 $w$ 有
\[
 \sum_{\xi,\eta\ {\rm 此半}}
    \langle\xi+\eta\rangle^m |A_\xi|\,|\partial_w B_\eta|
  \le C_{m,k}\|A\|_{H^{m+k+4}}\|\partial_w B\|_{H^{-k}} .
\]
用 Cauchy，两维半径 $R$ 的低频格点数 $\le CR^2$。另一半在 $w$ 上分部积分，使 $w$ 导数改作用于低角频，估计相同；边界项用两份高角范数。积分给所有固定角阶，而一阶 $w$ 导本来就是一份光滑角乘子乘负范数。证毕。对局部盘可先作局部截断或 §8.2 的延拓。特别整条路容许 $A\partial_y^j\partial_w B$ 的原函数。这是对同一份光滑数据的逐频分部积分，不靠假定角导和径向微分同时小。



### 12.2 长面求解

在本节取未升频 $v$ 与 $w$，即 $q=h(w)Q$，$Q(w,0)=1$，$\chi_4$ 按 $L=\partial_v+b\partial_y$。给定角球的所有固定阶旧特征 jets 为 $P$，(11) 和 (14) 因平坦在同一角点保留此性质。则
\[
   \boxed{\quad
     \partial_v^r(G,Q,a,d,b,\chi_4,p_4)(w,0,y)\in\mathcal A
                    \quad\text{对每固定 }r\ge0 .\quad}             \tag{46}
\]
此处 $d$ 为挠率一形式，$p_4=L\log q$。依赖原解光滑割前片，不独立地声称存在统一的横向邻域。

首先屏平移矩阵属 $\mathcal A$。取 $G^{-1/2}$ 所给的定向正交标架，其 $w$ 向自旋联络矩阵为二阶反对称矩阵，唯一系数是 $G$ 的光滑函数乘 $\partial_w G$，由 (45) 其原函数属 $\mathcal A$。转角取正弦和余弦即得屏平移及逆。矩阵平方根的各固定阶代价只有正定性上下界的幂，二维还可用显式公式。这一步利用二维旋转群的交换性。

$z=0$，$a=-d$，$\partial_w(Jd)=JC_3$，右边是一份 $\mathcal A$ 系数乘 $\partial_w G$ 或 $\partial_w\partial_yG$ 的和。由 (45) 得 $a,d\in\mathcal A$。$\partial_w b$ 方程随即给 $b\in\mathcal A$。$J\theta_4$ 方程的右边已在 $\mathcal A$，积分给 $\theta_4$。$\sqrt J\hat\chi_4$ 方程的平移形式只有 $\mathcal A$ 的纯角项及系数乘 $\partial_wG$，同样得 $\hat\chi_4$。最后 $p_4$ 方程仍只有这一类积分。这里 $1/h$ 虽可很大，计算完全没有除以 $h$。

高阶归纳：由 $\partial_vG=2G\chi_4-\mathcal L_b G$、$LQ=Q p_4$、$\mathscr L_4 a=\theta_4 d+C_4$ 和 $a+d=\nabla\log Q$，先恢复 $G,Q,a,d$ 的下一 $v$ 导。由 $\partial_w b$ 方程再恢复 $b$。在 $\partial_v^{r+1}\chi_3$ 中只有 $G^{-1}\partial_w G/2$ 的乘积微分，仍为 $\mathcal A$ 系数乘 $\partial_w\partial_v^j G$，$j\le r+1$。按顺序对 (12) 前三式微分 $r+1$ 次，先用 $\partial_v^{r+1}(J\theta_4)$ 一式，再对 $D_3(\sqrt J\hat\chi_4)$ 用旧屏平移，最后求 $\partial_v^{r+1} p_4$，每次源中至多一份径向微分。$v$ 导数和 $\partial_w$ 在本坐标中可交换，交换子来自 $[\chi_3,\cdot]$，也已在上述类型。角点全部已知，故 (45) 逐次给出 (46)。

**值得区分的结论。** 在原射线标架，纵向 Jacobi 偏移、短向二基形、漂移、挠率和任意固定阶横向 Taylor 系数都可以没有径向曲率控制，甚至没有剪切的混合角导数界。短向全部 jets 的一致性不会单独给出有限波宽，光滑非解析情形不能直接用幂级数相加。若用 (46) 改造 §§8–10，应改掉其中 $\|C_3\|_{L^2_wH^m_y}$ 这个可能任意大的项。



## 13. 末截面可因角标和观察者而变

前面的常 $U$ 不是要求给出所有观察者共用的仿射球。进一步甚至同一张局部帽中也允许**每个角的仿射长不同**。以下给变换规则，以免误把压平截面后的角导界当作原坐标中普通角导界。

设 $u_{\rm old}$ 沿旧向内零线，自 $S_T$ 量仿射长，$k_0=\partial_{u_{\rm old}}$。任取光滑正 $\alpha(y)$，连同逆和各所需固定阶角导数为 $P$。在 $v=0$ 给 $u_{\rm old}=\alpha(y)u$，$v$ 短边参数不变，按此重新启动双零规范。于是
\[
    k=\alpha k_0,\quad q|_{v=0}=q|_{u=0}=\alpha(y),\quad
 K_A=K^{\rm old}_A+u\alpha_{,A} k_0,\quad
 G(u,0,y)=G^{\rm old}(\alpha(y)u,0,y).                            \tag{47}
\]
入口 $\omega$ 仍取 $\dot v=-g(k_0,V)$，所以 $-g(k,V)=\alpha\omega$。若
\[
          \partial_A\log\alpha(y_*)=
                  \frac{g(K_A^{\rm old},V)}{\omega u_{\rm old,*}},
\]
则入口角动量恰为零。更几何地，若旧截面在一幅连续非退化图卡内恰为严格类空时间切面 $t=t_*$ 与首达面的交，则取 $\alpha(y)u_*=u_{\rm old}(t_*,y)$，入口 $p_A$ 相对 $G^{-1}$ 的范数由观察者图卡速度控制。因为 $K_A$ 此时在图卡时间切面上，度量与空间欧氏度量统一可比。也可在要求的导数精度内选光滑近似图，但角动量条件本身仍须检查。

§6–7 的证明不变，$\alpha$ 被原来的 $P$ 吸收，$p_4(0,v)=0$ 仍成立，(29) 推导不变。在 §8–11 写 $q=s h(w)\alpha(y)Q$，$Q=1$ 于两边，$\nabla\log Q=a+d-\nabla\log\alpha$，已知项导数代价 $P$。初边变为 $a+d=\nabla\log\alpha$，原 ODE 只多已知源；(36) 的迹公式保持。角环面延拓时一并延拓 $\alpha$。$Q$ 仍在 1 附近，最高阶 Gronwall 常数未乘 $\|\alpha^{-1}\|_\infty$。§12 同样适用。

因此用 (47) 后的长面检验 (35) 即可。原 $u_{\rm old}$ 上的角导数改成固定 $u$ 的导数，包含径向项，不能单靠参数变化的代价 $P$ 从一种界推出另一种。此推广允许按实际近边界截面的形状选坐标，但并未从 $C^0$ 图卡推出 $\alpha$ 的高阶界和整个角帽的割前性。



## 14. 将超多项式改为有限次幂。一项重标推论

若几何可控的尺度也相应放大，上面的非对称传递可以实际降到幂次。这与 §2 的局部平移模型是两条不同的结果。

固定 $\delta_0>0$，设观察标签在同一批真实首达球面上满足
\[
                        \omega\ge T^{1+2\sigma+\delta_0}.          \tag{48}
\]
频率可以任意大，不要求还存在共同的上界。**改用** $\bar g=T^{-2}g,\ \bar u=u/T,\ \bar v=v/T$、重标后的截面度量和角标检验 §8.1 的几何，包括 $P=\omega^{o(1)}$，$a_*\asymp1$，$\bar U\asymp1$；(35) 可用 §11 的替代。现在允许最小长向尺度
\[
                  \bar h(W)\ge(P T\omega)^{-1} .                  \tag{49}
\]
入口归一角动量条件与 §7 相同（按重标度量和重标固有时），也可用 §13；角片要求在**重标角面**至少 $P^{-1}$，$\bar G,\bar G^{-1}$ 次幂有界，不是只给一张物理尺寸为 1 的管。末端实际仿射余量要求可以取 $c/(\omega\log^2\omega)$ 或更大。在未重标单位，进入测量带后的所需余量仅 $T\bar s^{1/2}/\omega^2$，由 (48) 可知够用。

**推论。** 在这些条件下，§7.5 的排除仍成立，无需给新解矩形。仍用 $X$ 原拓扑、公共信号和原初始相盒。证明如下。重标固有时 $\bar\tau=\tau/T$，所以观察线 $\dot{\bar v}=\omega$ 不变，$\mathcal T_{\bar g}=T^2\mathcal T_g$，预算成为
\[
                   \|H_{\rm tid,\bar g}\|_{L^2_{\bar\tau}}
                         \le C\sqrt T.                            \tag{50}
\]
不可将此预算仍记为 1。

选 $\sigma<\sigma_1<\min(1,\sigma+\delta_0/4)$，$\rho=\log T/\log\omega$，则
$\inf[(1-\rho)/2-\sigma_1\rho]>0$。取足够小的固定 $c>0$ 使该下确界至少 $6c$。修改 (14) 的公比为固定 $\lambda>1+5/c$，随机平移仍在一个对数周期内。以固定正比例选出
\[
      c\le d a_j/\log\omega\le 2c,\qquad
      \bar s=e^{-a_j},\quad A=T^{-\sigma_1}e^{-d a_j}.
\]
概率为 $\log 2/\log\lambda$，与任意大固定 $d$ 无关。此时
\[
 \omega^{-2c/d}\le\bar s\le\omega^{-c/d},\quad
 A\le\omega^{-c},\qquad A\sqrt{\frac{\omega}{T\bar s}}\ge\omega^{4c}.          \tag{51}
\]
所有更早的小项及一次 $\bar s\partial_{\bar v}$ 导数仍 $\le A\omega^{-1}$。按命题 3，取 $d$ 覆盖给定初值拓扑有限阶即可。测量用的是真正的物理宽度 $T\bar s$；当 $\omega$ 仅幂次时，$d$ 大使其可达到任意指定的小于 1 的 $T$ 的正幂次以上。



§§8–11 在重标变量直接适用，因 $\log(PT\omega)=O(\log\omega)$，$q=\bar s\,\bar h Q$ 的小系数只有利。回到重标仿射单位，(17)、(21) 的最后一个平方积分界改成 $PT\omega$，其余不变。§6 用 $\epsilon=10^{-5}c/d$ 和初步界 $D+\bar s Y\le\omega^{c/4}A_0$，有 $j,j^{-1}\le P$，所以 (20) 相同；(21) 的平方界在这里并未参与差方程的长向绝对积分。

§7 中，由新的平方积分界，在 $\Delta\bar u\le P\bar s/\omega^2$ 上的 $\int c_3$ 改为 $P\sqrt{T\bar s/\omega}=o(1)$，角漂移和 (28) 相同，(30) 的两个 $L^2$ 项至多 $P\sqrt T$。在 (31) 把 $\|\dot W\|_2,\|M\|_2$ 估为 $P(\sqrt T+\sqrt{\omega\bar s})$，(50) 控制潮汐。故积分误差的 $L^2_{\bar v}$ 至多
\[
 P\left[\sqrt{T/\omega}
       +\frac{\sqrt{\bar s}}{\omega}(\sqrt{T\omega\bar s}+T)\right]
                      \le P\sqrt{T/\omega}.
\]
(32) 不变，(33) 及其后的 $\sqrt{\bar s/\omega}$ 均换为 $\sqrt{T\bar s/\omega}$。由 (51)，这仍比 $A/\bar s$ 小一个固定幂，$P\omega^{4\epsilon}\bar s=o(1)$，故 (34) 保持，§7.4 的误差可吸收。于是同一个未重标固定预算不能在两解同时成立。$\square$

**限度。** 当 $\log T=o(\log\omega)$ 时重标代价本来就可归入 $P$。若 $\omega$ 恰为幂次，(48) 比此前的频率要求低，但假设的角几何必须能在尺度 $T$ 下控制。不能在物理尺寸固定的狭窄透镜区直接使用该推论。



## 15. 非对称矩形内不用任何混合角向径向假设的版本

下面在 §§6–7 上做另一种取舍。仍需新解矩形的存在和**纯角**界，但把所有角向加径向混合界去掉。估计有两处新的输入：§12 的积分事实用到每条入射面；在观察线上用相体积避开可能跟随观察者的曲率尖峰。此节先用 $\log T=o(\log\omega)$，并用固定公共光学坐标规范。

### 15.1 共同测量区域

对 §7.5 的正份额相点及命题 3 的真实新数据，按 (14)–(16) 选串。在频率带 $\Omega\le\omega<2\Omega$ 上用 $P=\Omega^{o(1)}$。假定每对旧、新解在该带可用至多 $P$ 个同型角片覆盖标签。每片 $0\le u\le U\le P$，$0\le v\le s$，角宽下界 $P^{-1}$，规范同 §6；标签的入口角余量 $\ge P^{-1}$，$U-u_*\ge s^{1/2}/\Omega^2$，$|p|_{G^{-1}}\le P$。角片指光学坐标本身的无重数嵌入，所用 $v$ 层须是对所测观察线单次相交的横截面，或有 $P$ 的相交重数界。每个 $v$ 层的嵌入本身不保证最后一项，15.3 会说明可如何使用无全局无回返假设的局部推前。每个带中 (15) 只能选有界多个 $j$，因 $T,\omega$ 的相对量级和各 $c$ 的余量固定。

用以下条件**取代** (17)–(19)、(35)：

* 两解的局部矩形上 $G,G^{-1}, q,q^{-1}$ 的每个所需有限阶纯角导数有 $P$ 界。光滑性指每个固定参数的普通光滑性，不给混合导数界。
* 在 $v=0$ 上 $\theta_3(0,0,y)<0$，$|\theta_3(U,0,y)|\le P\Omega$。初始角点重标强凸如前。这一条可用整个开片的剩余仿射长下界 $1/(P\Omega)$ 替代。无需预先给 $v>0$ 上的长向剪切任何界。

相位覆盖的共同角片条件在固定原始仿射规范和统一余量下有简单来源。在共同球面角标上按半径 $P^{-1}$（必要时另吸收 $\le P$ 的缩放因子）取网，角块数 $\le P$。每个角块、每个频率带和实际可选的 $j$，按所有可用标签的 $U$ 取近上确界并保留一张，误差小于所给统一末余量的四分之一。入口的实际 $\Delta u\le P s/\Omega^2$ 更小。各片必须使用同一批数据的解。同一光面上的初值相同，光学参数化在交叠区由其射线和边界解唯一；可在较长的片上重新计算较早标签的测量。若各标签先按 §13 任意旋转初始横截规范，则不能直接使用这一覆盖论证。



### 15.2 从纯角界恢复 §6 的输入

在每个短向前缀暂设两解均有
\[
   \sup_y m(U,v,y)\le P_0\Omega,\qquad
              \int_0^U\|p_3(u,v,\cdot)\|_{L^2_y}du\le1,
 \quad m=-\theta_3,\quad p_3=\partial_u\log q                    \tag{52}
\]
其中 $P_0$ 取初始界的两倍。$u=0$ 处保持 $m>0$，这是命题 3 中角点以后的短向 AF 局部稳定性。$m/q$ 单调，因 $(m/q)'=|\chi_3|^2/q$，所以 $m>0$。逐线
\[
 \int_0^U |\chi_3|^2du\le P\Omega,\qquad
 \int_0^U |\chi_3|^2/m\,du=\log[(m/q)(U)/(m/q)(0)]\le P ,
 \qquad
 m(u)\le P/(U-u+\Omega^{-1}).
\]
末式由向未来聚焦及终值合并。故逐线 $\int|\chi_3|du\le P$，更有
\[
             \int_0^U \|\chi_3(u,v,\cdot)\|_{L^2_y}\,du\le P.    \tag{53}
\]
后一式先用 $\int\sup_y m\,du\le P\log(P\Omega)$ 再作 Cauchy。注意这里没有估计 $\int\sup_y|\chi_3|^2$。

§12 的 $\mathcal A$ 允许将一阶导数的时间范数全部换成 $L^1$，因 (45) 的证明只用绝对积分。在固定 $v$ 应用此版取 $u$ 作时间，$G,q$ 都在其中。对角盘使用有界的有限阶 Sobolev 延拓，所需次数一次选足；例如展平圆边后取有限线性组合的反射，既对 $L^2$ 又对各所需角阶有界，重标代价为 $P$。延拓与 $u$ 不相关，故同时保留负阶需要的分部积分表示。对 (45) 中由角微分组成的量，可先延拓底层 $G,\log q$ 或其他底层矩阵再微分。纯在边内的结论不要求扩展量重新满足方程。

现在沿 $u$ 有
\[
                   \partial_u(Jd)=J(C_3+\theta_3\nabla\log q).
\]
初边 $u=0$ 的 $d$ 已由 AF 短面控制。右边各份为角光滑系数乘 $\partial_uG$ 或 $\partial_y\partial_uG$。由 (45)，$a,d$ 均在新 $\mathcal A$，继而 $b$、$\chi_4$、$p_4$ 同 §12.2 有各所需固定角阶的 $P$ 界。特别 $\chi_4$ 此处甚至无需事先给旧解上界。由 $L m=-\theta_4 m-q(\operatorname{div}d+|d|^2-K_G)$ 沿 $u=U$ 改进第一条；由
$L p_3=q(K_G+2a\cdot d-|a|^2)+\theta_3\theta_4-\chi_3:\chi_4$
自零初值短向积分，角流导数有界，用 (53) 和 Minkowski 积分不等式得第二条左边 $\le sP$。可按 §6 让角盘向内收缩，取速度大于所得 $P$ 的漂移界；该 $P$ 只由给定的纯角界和 (52) 决定，不依赖实际前缀。两项均改进。

因此 (18)、(19) 由纯角条件取得。§6 的比较在各固定 $v,y$ 沿 $u$ 积分，(21) 只需逐线 $\int(|\chi_3|+|\chi'_3|)\le P$；对 (23) 的移导和 (25) 的证明均足够。$j$ 全部可置为 1 并改动 $P$。§7 同点比较在给定 $v,y$ 上移动一小段 $u$ 时也只要逐线平方界。剩下的唯一问题是沿真观察线的积分，它会同时变化 $u,v,y$。



### 15.3 相体积排除跟踪尖峰

在每个带的共用片内，对旧、新各取观察线到达固定 $v$ 时的参数 $u,y,\omega_\tau,p_A$，$p$ 按原角标，$\omega_\tau=-g(k,V)=q\dot v$。在 $v$ 面上这正是位置和限制到切面的动量（$u$ 向符号相反），故初始正则相体元为
\[
                    du\,dy\,d\omega_\tau\,dp_1\,dp_2 .
\]
即使 $v$ 面为零面仍成立。测地 Hamilton 场张成典范两形式在单位类时质量壳上的核，而限制到横截面的两形式正是上述三对坐标的标准辛形式。沿流到另一横截面保持；$V$ 类时使 $\dot v>0$，余下动量由质量壳方程唯一解得。若对同一固定 $v$ 只取每个标签的本次短段，则推前**已经单射**：相同终态在发展中沿测地线倒推唯一交初始 Cauchy 面，故初相标签必同。这里并不要求 $v$ 面在其他位置不被别的历史段再次相交。若同一坐标参数图在时空中非单射，取自由的局部参数原像做换元也只会增大右端。故 15.1 中提醒的全局相交次数可免去。所有选择也可先限制在固定角片的可测内块。

先将每线测量停在任何一项先达到的时刻：到 $s$、$\dot v/\omega$ 离开 $[1/2,2]$、角动量离开事先略放大的 $P$ 界、触及几何边缘。只对停前积分。记初始标签 $z_0$，每固定 $v$ 只取尚未停止者。用上述体元，$|\dot u|\le P/\Omega$，$d\tau/dv\le P/\Omega$，$\omega_\tau\le P\Omega,\ |p|\le P$，故由 (52)
\[
 \int dz_0\int_{\rm 停前}
           \dot u^2|\chi_3(\gamma)|^2\,d\tau
 \ \le\ P\Omega^{-3}\int_0^s dv
       \int |\chi_3|^2du\,dy\ \cdot P\Omega
 \ \le\ P s/\Omega .                                             \tag{54}
\]
上式按一片计算。乘片数 $P$ 仍同型，从共同的最小频率向上对二进带求和是 $o(1)$，无需共同最大频率。因此除去趋零的初相测度，在两解同时可把内层平方积分界为 1。Cauchy 给沿线 $\int|\dot u|\,|\chi_3|\,d\tau\le P\sqrt{s/\omega}$。这正好替代 (29)–(30) 中的跟踪估计。角侧、末高和角动量的闭合仍由 (27)、(28) 与短向时长保证。故这些线实际不会提前停下。剩余的 (31)–(34) 全部不变。

**结论。** 在 15.1 所列的两解纯角控制、共同片数和旧入射面末负膨胀界下，仍得 §7.5 的剩余排除，不需要 (35) 或关于角向与径向的混合正则界。这里最实质的新增步骤是 (45) 和 (54) 的配合，先在各个 $v$ 上排除隐藏的角微分损失，再对真正跟踪的测地线换元。



## 16. 固定几何阶数的差能量

这一增量意在避免 §6 用极高阶角插值才能覆盖任意高阶拓扑邻域。先保留 (35) 原式及 §8 的整套长面假设，其中 $m$ 可取足够大的一个固定值，与初值邻域阶数、波形的极短比例及 $d$ **无关**。下面给出固定阶差估计的候选闭合；需要重点复核最高差量和角联络的记账。本节不作为 §§1–15 的前提。

仍在 §8 的终端重标变量 $w,z$ 上。取两个解用同一角环面延拓。若短面共形量的差和一次 $\partial_z$ 的差连同所有所需的固定阶角导均 $\le P A$，可望直接得到
\[
 \big|\Delta(G,Q,a,d,b,\chi_4,p_4)\big|_{C^3_y}
                           \le P A                                \tag{55}
\]
在整个矩形成立，而不限制 $A$ 的下降速度。要求两解的绝对短资料仍是 §8.1 的范围，长面相同。此处 $d$ 指角一形式。$A$ 可远小于任何固定 $s$ 幂。不对角资料的第二个 $z$ 导数作差。

### 16.1 启动和归纳变量

写 $\delta=\Delta/A$，对 (36)–(39) 逐项相减，最高线性算子用撇解，所有落在算子系数差上的微分作用于旧解。严格在已有的光滑解上作有限差分，不需要参数解析性。由 §9 的固定高阶绝对估计，对低至中的任意预定有限阶（以下仅用至 12），两份角几何及 $X,a,d$ 都有 $P$ 的 $C_y^j$ 界，$\chi_4,C_4,p_4,b$ 有 $sP$ 界，$\chi_3,C_3$ 有 $P F(w)$ 界，且 $\sup_y|\chi_3|\le g_3(w)$，$\int g_3=o(|\log s|)$。这些界也可将角阶再留几级。初边上差量用 §8.4 相减，$z=0$ 的几何和横阶都相同，$w=0$ 的归一差量由 (55) 之前的输入及短边 ODE 为 $P$。若第一短导在原点本身有差，长面横阶不再相同，本节只用平坦的资料。



在 $r=0,\ldots,8$ 阶递增。$|\cdot|_r$ 用撇解角共变范数。设 $\mathcal U$ 为 (40) 的 $A_4+B_4$ 换成 $\delta C_4,\delta X$ 且角阶 $r$，$\mathcal V$ 对应 $A_3+B_3$。记 $D_i=|\delta C_i|_r,\ Y=\sqrt q\,|\delta X|_r$（权按 9.1）。以下总量 $\mathcal B\ge1$ 为两对通量加以下量在矩形上的上确界：
\[
 \begin{gathered}
 |\delta G|_{r+1},\quad |\delta\log Q|_{r+1},\quad
 |\delta(a,d)|_r,\quad |\delta b|_r/s,\quad
 |\delta\chi_3|_r/F,\quad |\delta\chi_4|_r,\quad
 |\delta X|_{r-1},\\
 |\delta(\theta_i/Q)|_{r+1},\qquad
               \sqrt q|\delta(\mu_a,\mu_d)|_r .
 \end{gathered}
\]
负阶项略去。在每个固定参数下全是有限量，记 $B=1+\sqrt s\,\mathcal B$；下文 $P B$ 允许吸收任意多个固定次幂因子。前一阶总量已为 $P$，零阶没有此前假设。交换规则为
$\delta\Gamma_{\rm ang}=G'^{-1}\ast\nabla\delta G$（用旧角导的精确差式），$\delta\nabla T=\nabla'\delta T+\delta\Gamma_{\rm ang}*T$。差量都只出现一次。由 $\partial_w b$，先有 $|\delta b|_r\le sP\mathcal B$。变动的 $L$ 算子只花 $\delta b$，若作用于角张量且出现导数 $\partial_y\delta b$，要用
\[
  |\delta b|_{r+1}
   \le P\int_0^w q\,[\mathcal B+|\delta(a,d)|_{r+1}]\,dw'
                  \le P B .                                      \tag{56}
\]
最后一步仅用 (41) 的一形式差版
$|\delta(a,d)|_{r+1}\le C_r(|\delta X|_r+|\delta\mu|_r)+P\mathcal B$，
及 $\int\sqrt q\,Y\le P\sqrt s\,\mathcal U$。更确切地 (56) 的右边是 $P\sqrt s\,\mathcal B$。



### 16.2 第一组估计

先把**短向二基形差**控制到
\[
 |\delta\chi_4|_r+|\delta(\theta_4/Q)|_{r+1}\le P B,\qquad
       |\delta\chi_4|_{r+1}\le C_r D_4+P B .                     \tag{57}
\]
第一项用 $\chi_4$ 的长向方程 (12) 积分。$q$ 乘角梯度差由 (56) 同样的积分控制，$\delta\chi_3$、$\delta G$ 或 $\delta\Gamma$ 乘旧 $\chi_4$ 有 $s$，自项最高只乘 $C_r g_3$，低阶用归纳。短向的迹用 (36)，椭圆估计给 $|\delta\chi_4|_{r+1}$ 至多为 $C_r$ 乘 $D_4+|\delta(\theta_4/Q)|_{r+1}$ 加 $P B$，其中差联络和因换度量导致的无迹投影差均有旧 $\chi_4$ 的 $sP$。长于 $r$ 阶的变动 Lie 方向对标量只用至 $r+1$ 阶 $\delta b$。在迹平方项的差中还有一份 $sP$，乘 $D_4$ 后积分至多 $sP\mathcal U$。故 (57) 成立。

对 $\chi_3$ 用短向交方程，$\chi_3$ 乘 $\delta\chi_4$ 用 (57)，$\delta\chi_3$ 乘绝对 $\chi_4$ 有 $sP$。角梯度的 $q$ 项沿短向积分用 $\sqrt s P\mathcal V$。得
\[
 |\delta\chi_3|_r\le P F B,\qquad
 |\delta\chi_3|_{r+1}\le C_r D_3+P F\mathcal B .                  \tag{58}
\]
后一式先只用粗椭圆估计。$|\delta X|_{r-1}$ 若 $r>0$，用 (36) 的短向积分，花 $P(\mathcal U+B)$，$|\delta a|_r$ 同样。沿长向用 (36) 得
\[
       |\delta(a,d)|_r\le P(B+\mathcal U+\mathcal V),
\]
因为 $\delta d$ 的 Lie 导式没有高阶自源，交换角导产生的最高自项仅为 $C_r g_3$。低阶由归纳，$D_3$ 的长向积分 $\le P\mathcal V$。$\delta\log Q$ 的零阶先由 $p_4$ 方程得到，含 $q\,\delta K$ 时用 $\sqrt s P\mathcal U$，其余用 (57)–(58)；对 $\chi_3:\chi_4$ 取混合指标迹没有新度量导数。故 $|\delta\log Q|_{r+1}$ 由零阶及 $\nabla\log Q=a+d$ 也满足同一界。$|\delta b|_r/s$ 随之同界，含 $\delta G$ 的这一步在下一段恢复它后使用。



长向最高阶要把 $\delta G$ 和 $\delta(\theta_3/Q)$ 一起处理。置 $T=|\delta(\theta_3/Q)|_{r+1}$、$H=|\delta G|_{r+1}$，$\mathcal J=B+\mathcal U+\mathcal V$。精化 (58) 为
\[
       |\delta\chi_3|_{r+1}
           \le C_r(D_3+T+g_3 H)+P F\mathcal J .                  \tag{59}
\]
确实最高角联络差的系数是旧 $\chi_3$，升降和无迹修正的相同项也是如此；两度量因低阶连续性界相对 $1+o(1)$，最高系数不需乘 $P$。其余为低阶度量差、(58) 首项和已估计的 $\delta Q$。对 (36) 的 $\theta_3/Q$ 取差，
\[
      \partial_w T\le C_r g_3(T+D_3+g_3H)+P F^2\mathcal J .
\]
这里若直接以 $g_3^2 H$ 作同阶 Gronwall 系数会失败，因 $\int F^2$ 只有次幂界。需要再消去 $H$ 的耦合。以下是这一固定阶方法的特殊断点及处理。



本节另取 §11 的常数倍末余量，以保证
$L_0=\sup_y\int_0^W|\chi_3(w,0,y)|^2dw=o(|\log s|)$。
设 $\eta=\sqrt{(1+L_0)/(1+|\log s|)}=o(1)$，令
\[
 b_0(w,y)=\eta+\eta^{-1}|\chi_3(w,0,y)|^2,\qquad
 \mathcal W_0=\exp(-C_*\int_0^w b_0\,dw').
\]
则 $\mathcal W_0^{-1}\le P$，$|\nabla\log\mathcal W_0|\le P$，因 $\int F^2\le P$。把上两条最高阶不等式分别改为平方能量，给 $T$ 与 $\eta H$ 的各阶分量同乘 $\sqrt{\mathcal W_0}$。记两者未取范数的最高阶为 $t,h$（$h$ 含 $\eta$）。(59) 加权后其控制为
\[
 C_r\big\|\sqrt{\mathcal W_0}
        (|\nabla^r\delta C_3|+|t|+\eta^{-1}|\chi_3||h|)\big\|_2+
         P F\mathcal J .
\]
因为 Hodge 中对权只微分一次，所多的为 $P|\delta\chi_3|_r$，已由 (58) 首式支付。此处 $|\chi_3|$ 可用 $|\chi_3(w,0,y)|+P s^{.1}F(w)$，后项平方积分乘 $\eta^{-1}$ 仍小。迹能量中最高交叉项
$\int\mathcal W_0 |t|\,|\chi_3|\,|\nabla^{r+1}\delta\chi_3|$
以 $\eta^{-1}|\chi_3|^2|t|^2+\eta|\nabla^{r+1}\delta\chi_3|^2$ 控制。$\partial_w\delta G=2\delta(G\chi_3)$（$G,\chi_3$ 为矩阵及端同态）给 $h$ 方程，最高项 $\eta|\nabla^{r+1}\delta\chi_3|$，与 $h$ 配对后只需 $\eta |h|^2+\eta|\nabla^{r+1}\delta\chi_3|^2$。代回加权 Hodge，全部同阶自项由 $C_* b_0$ 吸收。两解的 $\chi_3$ 在这里都用同一底边，(40) 的低阶改变量 $P s^{.1}F$ 作可积误差。其余源至多 $P F^2\mathcal J$ 乘能量平方根，及 $P(F^2\mathcal J^2+D_3^2)$，可直接积分。低一阶的 $t,h$ 已由归纳控制，$r=0$ 时 $\delta G$ 和迹的零阶还须纳入同一平方权，方程同形且已知 $|\delta\chi_3|_0\le P F B$。故
\[
   T+H\le P\mathcal J,\qquad
      |\delta\chi_3|_{r+1}\le C_r D_3+P F\mathcal J .              \tag{60}
\]
这避免了误将 $\exp(P)$ 当作 $P$。



### 16.3 差通量的顺序

用 $\sqrt q\delta\mu$ 的两式如 (42)。短向的顶阶 $\delta d,\delta a$ 导数仍乘绝对 $\chi_4=O(sP)$，其余 $\delta\chi_4$ 的最高阶乘 $\sqrt q$，$Y$ 沿短向按 $\mathcal V$ 积分。于是 $\sup\sqrt q|\delta\mu_a|_r\le P B$，这里只用 $\sqrt s\mathcal U,\ s\mathcal V$。长向最高的 $\delta d$ 项仍由 $C_r g_3$ 作 Gronwall，余项 $P F$ 乘 $Y$ 或 $\sup\sqrt q|\delta\mu_a|_r$、$\sqrt s\,(D_3+P F\mathcal J)$。故 $\sup\sqrt q|\delta\mu_d|_r\le P(B+\mathcal U)$。算子系数差在这个计算中至多为 $\delta G$ 的 $r+1$ 阶乘旧的低阶量，已带 $\sqrt q$。尤其
\[
                     \mathcal B\le P(B+\mathcal U+\mathcal V).    \tag{61}
\]

对差方程如 (43) 作角通量，按下列稍粗的余项界即可。记 $\mathcal E_{ji},\mathcal F_i$ 此处为角阶 $r$ 的差方程误差。则
\[
\begin{aligned}
 \mathcal E_{43}+\mathcal E_{34}
 &\le C_r g_3 D_4+P F B+sP D_3+P\sqrt s Y,\\
 \sqrt q\,\mathcal F_4
 &\le P\sqrt s\,D_4+P B+P sY,\\
 \sqrt q\,\mathcal F_3
 &\le P F(Y+B+\mathcal U)+P\sqrt s\,D_3.
\end{aligned}                                                       \tag{62}
\]
说明：第一式的非小最高项仅为 $\chi_3\nabla\delta\chi_4$ 及 Lie 交换，顶阶用 (57) 的 $C_r D_4$，角低阶由 (57) 的 $P B$；另一项 $sP\nabla\delta\chi_3$ 用 (58)。$q$ 的角导与变动角联络乘 $q$、主部变化乘旧解有界角导，用 (56) 及 $s\mathcal B$ 控制。特别 $\delta b$ 乘旧 $C_3$ 的角导至多 $P F B$。后两式 (36) 的 $\operatorname{curl}(\theta e)$ 差，按 (57)、(58) 及 $\sqrt q|\delta\mu_e|_r$ 的界。$Y$ 的同阶项在短向只乘 $sP$。上式第二行刻意把 $P\sqrt s\,\mathcal B$ 放宽成 $P B$，第三行不要求 $F$ 点态受控。这里既未估计 $\Delta\partial_w\chi_3$ 也不控制底面任意大的二阶短向频率。



先取短向二基形那一对 $\mathcal U$。保留 $C_r g_3D_4^2$ 作长向 Gronwall，$\int F D_4$ 可用 $F^2$ 和 $D_4^2/(W+1)$（另项乘 $W+1\le P$）。体项 $B\int Y$ 可取 $C B^2$ 加固定常数乘 $\int Y^2$，后者作短向 Gronwall；两方向同时用固定权 $\exp[-C_r(z+\int_0^w(g_3+1/(W+1)))]$ 即可。$sP D_3$ 的平方积分至多 $s^2P\mathcal V^2\le P B^2$。故 $\mathcal U\le P B$。再看 $\mathcal V$：$D_3$ 乘第一行后积分至多 $P\mathcal V B+sP\mathcal V^2$，$Y$ 乘最后一行中 $P F Y$ 的积分 $\le P\mathcal U\mathcal V$，其余也至多 $P B(B+\mathcal V)$。因此 $\mathcal V\le P B$。由 (61) 吸收 $P\sqrt s\mathcal B$，各阶得到 $\mathcal B\le P$。这完成固定阶差能量的候选闭合。最后 $p_4$ 直接由 (12) 在低阶恢复。角嵌入后即为 (55)。

### 16.4 与 (20) 的接口

在原仿射单位，(55) 给 $\Delta G,\Delta a,\Delta\log q$ 及低阶角导 $\le P A$，$\Delta\chi_4,\Delta p_4$ 及角导 $\le P A/s$。在 $s/3$ 以前仍可用 $A\omega^{-1}$。故 §6.4 利用 (23) 的移导可直接恢复 (20) 下界，消去原来的 $N(d)$ 高角插值。此时 $j^{-1}\le P$，所有 $\int|\chi_3|$ 有次幂界。§7 未使用额外高角导。§14 的重标版本同理。这样若本节成立，所需的旧长面几何角阶数可固定，例如在 (35) 取 $m=150$，不因 $X$ 邻域需要很高阶而改变，仍由 (14) 隔离早脉冲。这里只确认了 (35) 原形式并加 §11 常数倍末余量的候选加强。



## 17. 对后续轮次的停点

05:36:46 UTC 暂存。自 04:43:40 接令起自然经过约 53 分钟，正常思考与读数间隔全计。05:20 附近一段写入被补充派单中断，已重写，并确认席位说明末段 S 新授权 R1–R15。这里只交本轮。

**最短可接用路径。** §3 在全 AF $X$ 中以单端 Cauchy 扰动准确给出向外短零面的自由共形资料。§§4–7 用同一有限串覆盖频率任意分散的标签，直接对两份真实真空发展和各自测地线作内在潮汐比较。§§8–10 尝试只从原入射面 (35) 推出所需矩形，§11 把小量降到逐线，§14 在宏观角几何受控时将频率降至 (48)。首要核验点是 §§9–10 在最高阶与实际角片上的闭合、§3.3 的统一局部尺度、§7 旧新观察者的同参比较；§16 的固定阶差能量单独算加强，不用于前面的主链。§2 的平移模型不能直接推出泛型性。独立推导部分未认定首创。

**首个原题缺口。** 仍不能从任意弱延拓推出正面积 AF 可见图卡、足够的频率增长、以及一批标签共用初始支撑面而各自有可用角帽。即便限定可见情形，$d_T=o(1)$ 只强制多数位置 $\omega/T\to\infty$，并不给 (48)；用 R3-I (31)、(38)–(43) 也还不能取得 (35)。因此未证明或否定完整原题。



### 17.1 若 §16 成立，可恢复同一固定长波

在 §14 的宏观重标情形，令 $\ell_\omega=\sqrt{\log\omega}$。这里把全部 $P$ 加强为 $\exp(o(\ell_\omega))$；(35) 的小量为 $o(\ell_\omega)$，§16.2 的 $\sup_y\int|\chi_3|^2$ 也为 $o(\ell_\omega)$。$W=O(\ell_\omega^2)$ 仍是次幂代价，但 §16 的 $\eta$ 选择在 $W$ 过长时要单独核对，见下。用命题 3 的一份固定轮廓
\[
       f(x)=\exp[-(\log(1/x))^2]\quad(0<x\ll1)
\]
在零点平坦并向外截断，资料幅度 $T^{-\sigma_1}$。每个观察者取 $r=\sqrt{c\log\omega}$，$\bar s=e^{-r}$，$A=T^{-\sigma_1}e^{-r^2}$，$c$ 如 §14。则其短窗上
\[
  T^{-\sigma_1} f(\bar s z)
                   =A z^{2r}e^{-(\log z)^2}\quad(0<z\le1).
\]
一次 $z$ 导数 $\le P A$，在 $1-2/r\le z\le 1-1/r$ 上 $\ge c' r A$，在 $z\le1/3$ 连同函数值 $\le A e^{-c'r}$。若有 (55) 的 $\exp(o(r))$ 差界，(20) 的证明直接给出同样下界，在 (34) 的有信号区间只损失 $1/r$ 的相对长度，早区间 $e^{-c'r}$ 足够压过一切 $P$。$A\sqrt{\omega/(T\bar s)}$ 按 (51) 发散。这一路线将每个 $T$ 的 AF 信号换成同一形状，连离散选串都不再需要。



**关于长区间的一项修正。** 当 $W\asymp r^2$ 时，§16 的 $\eta$ 权可能有 $\eta W\not=o(r)$，不可直接这样用。可附加
$\int_0^W f_3(w)^2dw=o(r)$，其中 $f_3=\sup_y|\chi_3(w,0,y)|$，并保留 $\int f_3=o(r)$。此时 (60) 可不用权，保留 (36) 中的负项。确切地，在 (59) 后有
\[
 T'\le -T+C_r g_3(T+D_3+g_3H)+P F^2\mathcal J,\qquad
 H'\le C_r(T+g_3H+D_3)+P F\mathcal J .
\]
下标 $r$ 在 $C_r$ 此处指角导阶数。取足够大的固定常数乘第一式加第二式，单独的 $T$ 被负项吸收，剩余自项至多 $C(g_3+g_3^2)$，积分为 $o(r)$。其余 (40)–(43)、(56)–(62) 中 $W$ 只以定次幂或 $\int g_3$ 进入。因此在这项加强下，§16 所需 $P$ 的尺度与本小节相符。此条仍按固定阶差能量候选计。



### 17.2 最有希望继续的一步

§§12、15 已有不靠 $\partial_y\chi_3$ 的办法，(45) 使原长面横向每固定阶都可控，(54) 使实际观察者无法普遍跟随径向尖峰。两者之间缺的，是从 (44) 单凭原片纯角光滑，推进一条有实际短宽的特征矩形。按 (40) 原样估计会失败，因为 $C_3=\operatorname{div}\chi_3-\nabla\theta_3$ 的 $L^2_w H^m_y$ 可极大，纵然 $G$ 角导全阶次幂有界，$G_w$ 仍可低振幅、极高径向频率并叠加高角频。不能从 (46) 的横向 Taylor 系数逐个有界推到开带。

一个建议的改变量：保留第二对 $(C_4,K,R)$ 的能量，但试着把 $C_4$ 换成 (13) 中 $Z$ 的屏平移分量及 $J\theta_4$ 的**普通角微分**。它们的长向方程先消掉了 $\chi_3$ 的自系数，再求角导，避免出现 $\nabla\chi_3$。为此需把 $\nabla a$ 通过 $(\mu_a,K,R)$ 处理，恢复角主符号的对称性或构造等价能量，并用 (45) 恢复平移角标。最棘手的是作用在 $K,R$ 两项上的主系数依赖 $G$ 和 $B_3$，对这些系数的 $w$ 导数只能有逐角线平方界；若再次求高阶混合角导，就回到了原问题。即使处理这一点，取得足够大开角和充分频率仍属另一道障碍。



### 17.3 把条件结论反读为有限阶的必要代价

若接受 §16 的固定阶版本，可在 §14 的宏观单位作如下反读。固定剩余连续点、初始相盒和预算、$\delta_0>0$、固定正份额 $\eta$。在同一初始前沿上对达 (48) 的每个标签，考虑所有可用角帽和 §13 的归一化。记录以下各数和 1 的最大值为代价：角余量的倒数，归一化函数及逆的有限阶角范数，(35) 中 $G,G^{-1}$ 的固定阶界及 $\int F^2$，$\exp(\int f_3)$，$\exp(\sup_y\int|\chi_3|^2dw)$，$(T\omega\bar h(W))^{-1}$，$[\omega^2(\bar U-\bar u_*)]^{-1}$ 和入口角动量模。这里保持重标初末尺度常数关系、首达片和 §16 的常数倍末余量，取各允许帽的下确界，空集记无穷。则存在某 $\epsilon>0$，使充分晚任一公共前沿上，原 $G_N$ 中频率达标而代价 $\le\omega^\epsilon$ 的份额小于 $\eta$。否则令 $\epsilon\downarrow0$ 取反例子列，每个标签选代价至多两倍的帽，正好回到 §14、§16 的候选排除。频率不需分盒，帽不必有共同标号。可在可测紧子族作这一反读。本条只把条件传递的量词写成内区几何必须实现的某个固定幂增长，尚不显示是哪一项发生了增长。



### 17.4 交接时的查新边界

单零面两端分别作特征解并匹配无限阶并非自创，见 §3.2 的 Chruściel–Cong；光滑特征存在见同节的 Luk/Rendall；单侧锥核出处见 §3.4；不测纯零曲率的能量思想已有 §8 的文献先例。本轮新增量按内部推导记录为它们在全阶 $X$、单端宏观特征资料、频率分散、两份真实观察者上的配合以及 (13)、(45)、(54) 等局部计算。没有作足以断言外部优先权的查新。建议负责人先读 §§3、5、7.5、14 和 §17，再按需要核算 (12)、(20)、(31) 与 (40)–(43)。


**R4 终点。** 2026-12-27 05:38:49 UTC 后作最后写入。自本席实际接令 04:43:40 UTC 起约 55 分钟，依负责人 05:39 UTC 的全局停点交接，不将接令前时间算入本席，无另补时。核对稿件 17 节、显示公式对数及停点。待 R5 派单。
