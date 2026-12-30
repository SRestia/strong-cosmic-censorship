# 首面剪切只用平方积分的版本

E 负责人。前置 [E缩角管](E缩角管.md)、[E低纵阶](E低纵阶.md)、[E平均势](E平均势.md)。本稿进一步允许首面 $\partial_u\gamma$ 不一致有界，先记录新候选并逐步核算。不是原题全解。

## 1　改动的假设和量的分类

在缩角稿 §1 中，令 $k_0=24$，需要时固定增加 10 个角导数。仅用 $\gamma,\gamma^{-1}$ 及 $r\partial_\theta$ 的固定阶导数一致有界于 $S=B^{o(1)}$，$r=e^{-u/2}$。另要求在每条首面生成线的有效角管内，
\[
  \sup_\theta\int \sum_{j\le k_0+25}
       |(r\partial_\theta)^j\partial_u\gamma(u,\theta)|^2du\le S^2 ,
   \qquad \sup_\theta\int |P|_\gamma\,du=o(\log B). \tag{1}
\]
这里 $(r\partial_\theta)^j$ 只作用于角标，不是 $\partial_u$ 的高次。仍须同一缩角管无割，有规定的实收位置和倾斜条件，及蓝移压过各外端和初值损失。本文只讨论 $Ba$ 及其倒数在终段至多 $S$。对大批标号的所有 $S$ 仍须有原稿的统一性。

在每个单位 $u$ 区间按其起点的 $r$ 缩角，所需的内管有半径可比的小固定盘。可以把单位长度改小到 $\log 2$，使整个区间的内盘包含于每个时刻的大盘。由缩角 Sobolev，(1) 以多用两阶为代价给出
\[
  1+\sup_{\theta,\ j\le k_0+22}
     |(r\partial_\theta)^j\partial_u\gamma|\le \Pi(u),\qquad
                    \int_0^{L_*}\Pi^2\,du\le S . \tag{2}
\]
只相加 $O(1+\log B)$ 个区间。固定每个有限问题可用一个光滑正上包，不控制 $\Pi'$。未取角导数的两项在无割、面积和重参数条件下由 Raychaudhuri 给出，见 [E1 §9.5](E1.md)；高阶角导的平方积分仍是另加输入。

沿用低纵阶稿记号，把可能有非一致大值的量记为
\[
    \mathcal R_b=(P,\bar Y',Z,L_u,\omega),
\]
其余保留量
\[
 \mathcal R_g=(X,Y',W,Q,\eta',\log\mathfrak a,
                 rD_{\rm ang},F,c/r,\bar\eta',L_v)
\]
中 $W=(-aK_\gamma,a\check\sigma)$。目标上界对 $\mathcal R_b$ 为 $S\Pi$，对 $\mathcal R_g$ 为 $S$。下标只用作记号，不表示解的正则性类别。首面上的这种界可由缩角稿 §2 直接获得，注意 $W$ 的实部用内在 Gauss 曲率，虚部用扭率旋度，两者都不用 $P Q$ 作估计。$r\bar\eta$ 的沿线系统源允许 $S\Pi$，其积分至多 $S$；$Q$ 自乘系数沿线积分仍是 $o(\log B)$。$Y'$ 用 $Q$ 的 Codazzi。$U X$ 的源含 $QZ$，可有一个 $\Pi$。其余各式只同样允许一次该因子。

## 2　低纵阶估计的修改

仍用 $V=\partial_v$，侧壁权 $\varphi$ 及 $m$ 同前稿。暂假低阶差对 $\mathcal R_b,\mathcal R_g$ 分别不超过 $d^{1/2}\Pi,d^{1/2}$。$\Pi$ 只按 $u$ 取值，**不作为 $U$ 能量的微分权**。所有逐点角导大小的区分均按此规则。

### 2.1　结构

* 低纵阶 (1) 的三行曲率能量中，$U$ 一侧的三个通量 $X,Y',W$ 均在 $\mathcal R_g$，$V$ 一侧的 $Z,\bar Y'$ 可大，$Y'$ 在两侧。所有 $U$ 源至多有一个 $\mathcal R_b$ 因子。所有 $V$ 侧中，$VY'$ 的源没有大因子，$VZ,V\bar Y'$ 的源至多一个。对 (2) 的额外最高导数，需分别估 $P\mathcal D'\eta'$、$P\mathcal D'Q$ 和 $Q\mathcal D'P$。$\mathcal D'Q,\mathcal D'\eta'$ 要能在大 $P$ 所在 $u$ 上控制。
* $V$ 方向各非曲率量的源中，$\mathcal R_g$ 方程只有 $\mathcal R_g$ 量，包括 $V F,V(c/r)$；$VP,VL_u,V\omega$ 的右端至多一次大因子。$U\bar\eta',UL_v$ 也是至多一次大因子。$[U,D']$ 有 $P,\omega$，$[V,D']$ 仅 $Q$；角交换只有 $rD_{\rm ang}$。大因子从不施加未计入的 $U$ 微分。
* 改低纵阶稿的短边质量为
\[
     \mu=\mathrm{div}'\eta'+W_\rho/\mathfrak a
\]
以代替用 $Z_\rho$ 的定义。由 (3.7) 的 $V$ 侧，$V(W_\rho/\mathfrak a)$ 含 $+\mathrm{div}'Y'$，其余只有 $Q\mathcal D'\bar\eta'$ 和 $\mathcal R_g$ 代数项。因此 $V\mu$ 的源无大因子，只需 $\mathcal D'(Q,\eta',\bar\eta')$ 和 $\mathcal R_g$。$\mathrm{curl}'\eta'$ 亦直接用 $W$。$U\bar\mu$ 同前，仅有一次大因子。
* 唯有 $U\pi$ 的 Raychaudhuri 方程允许两个大因子。其不带最高导数的乘积用 $L^2_u$ 乘 $L^2_u$，最高项另按下文权重吸收。$\mathfrak a D'\pi$ 自乘的 $L_u=-1+O(Sd^{1/2}\Pi)$，$\omega$ 仍斜对称。

$U m$ 的误差及面积、导数交换中 $P$ 相对首面的误差可为 $Sd^{1/2}\Pi$。这是 $L^1_u$ 小量，可直接加入指数，也可沿 $U$ 乘额外权 $\exp(-C S d^{1/2}\int_0^u\Pi)$。$\rho_*=\sqrt{|P^0(u,0,\theta)|^2+(1+L_*)^{-2}}$ 的角导至多 $S\Pi(u)$，而 $D'm$ 至多 $S$。下文须对 $\rho_*$ 微分的地方另处理这一点。

### 2.2　范数

球面积、$\mathcal H^j$ 等保持不变。$F_*,G_*,N$ 仍按低纵阶稿 §4。令
\[
\begin{array}{ll}
 A_g=\sup_{u,v}\|\Delta(Q,\eta',\log\mathfrak a,rD_{\rm ang},F,c/r)\|_{\mathcal H^k},
 &A_b=\sup_v\|\Delta(L_u,\omega)\|_{L^2_u\mathcal H^k},\\
 P_*=\sup_v\|\Delta P\|_{L^2_u\mathcal H^k},&
 C_*=\sup_{u,v}\|\Delta(\bar\eta',L_v)\|_{\mathcal H^k}.
\end{array}
\]
$D_*$ 记 $\mathcal R_b$ 除以 $\Pi$ 后的 $\mathcal H^{k-2}$ 逐截面差上确界（对 $P,Z,L_u,\omega$ 取 $k-1$），以及 $Y'$ 的 $\mathcal H^{k-1}$ 逐截面差上确界。$W$ 的低阶界直接由 $VW$ 取到 $\mathcal H^{k-1}$，一并算入 $D_*$。置
\[
\begin{split}
 T_*&=G_*+A_g+A_b+P_*+C_*+D_*,\\
 E_g&=\sup_u\|\Delta(Q,\eta')\|_{L^2_v\mathcal H^{k+1}},\\
 E_b&=\|\Delta(P,\bar\eta')\|_{L^2_{u,v}\mathcal H^{k+1}} .
\end{split}
\]
在 $u$ 截面作角能量时仍对 $X$ 另按其输运恢复低阶；$W$ 的**顶阶**没有 $\sup_uL^2_v$ 以外的强界要求，在 $L^2_{u,v}$ 中可用 $W=Z+P*Q$，至多 $S\sqrt d T_*$。

由各输运方程有
\[
\begin{aligned}
 A_g+D_*&\le S\{\sqrt d F_*+d(N+T_*+H)\},\\
 A_b&\le S d(T_*+H),\qquad
 P_*\le S\{\sqrt d E_b+d(T_*+H)\},\\
 C_*&\le S\{d(A+H)+G_*+P_*+A_g+A_b+D_*\},\\
 N&\le S\{A+C_*+D_*+A_g\} .\tag{3}
\end{aligned}
\]
这里 $A,H$ 仍同低纵阶稿，冻结残差阶上界对 $V$ 大量方程允许乘 $\Pi$。核查第一行时，$A_g$ 只需 $X,Y'$ 的 $F_*$；$D_*$ 的 $P/\Pi$ 用 $\bar\eta'$ 的 $k$ 阶；$Z/\Pi$ 的 $V$ 方程所需 $PX/\Pi$ 用 $\Delta P/\Pi$ 的低阶及 $\Delta X$ 的短积分；$\bar Y'/\Pi$ 所需 $\mathcal D'Z/\Pi$ 用 $Z/\Pi$ 的 $k-1$ 阶。直接用 $VW$ 恢复低阶时右端只需 $Y'$ 的短积分和 $\bar\eta'$ 的 $k$ 阶。第二行用 (2) 的 $\|\Pi\|_{L^2_u}$，第三行所需的乘大系数项均为单一 $\Pi$ 乘逐截面小量，或单一大因子差的 $L^2_u$。第四行沿 $U$ 积分 $Z$、$P$、$\omega$ 的低阶差时用 $\int\Pi$。这些估计中的高阶乘积仍只有一个最高阶因子。

### 2.3　多一阶角导的关键细节

为避免对角向变化很快的 $|P^0|$ 作最高阶加权 Hodge，改用**只依赖 $u$ 的吸收权**。本节先作如下附加安排，随即说明如何从 (1) 得到：
\[
            \int_0^{L_*}\sup_{\rm 管内}|P^0(u,0,\theta)|\,du=o(\log B).
              \tag{4}
\]
若直接有 (4)，取 $\varrho(u)$ 是该上确界加 $(1+L_*)^{-1}+Sd^{1/2}\Pi(u)$ 的光滑上包，$\int\varrho=o(\log B),\ \varrho\le S\Pi$。$m$ 改为 $\exp(-C_k\int_0^u\varrho)$。若只知 (1)，可把管缩小为以实收角为中心、半径 $h_1 r$ 的角管，$1/S\le h_1\le h/4$。任意固定 $u$ 处，$P^0$ 的模在新管的振荡至多 $S h_1\Pi$，故先把 $h_1$ 取小一个固定次指数因子，就使其积分 $\le1$。中心角在整个所用长边段均留于原盘，可在实收点之后只保留所需的小余量，故 (1) 给 (4)。这是单管估计，外球和初值不依赖这次缩小。盘上的 Sobolev 费用可在取 $h_1$ 后另用次指数因子重新计入。

记
\[
     M_*=F_*+\sqrt d(T_*+N+A+H).
\]
需注意 $E_g$ 是按 $u$ 取上确界，故不能把低纵阶稿 (10) 的沿 $U$ Hardy 直接套给 $\bar\eta'$ 的未加权 $k$ 阶。下面用另一个散度抵消，将 $\bar\eta'$ 的多一阶角导始终留在 $L^2_u$。



**短边质量中的散度抵消。** $V\eta'=-Q(\eta'-\bar\eta')-Y'$ 指屏协变式。取散度交换，含扭率导数的项为
\[
       -2Q:\mathcal D'\eta'+Q:\mathcal D'\bar\eta'.
\]
在 $V(-r^2K)$ 中则为
$-Q:\mathcal D'\bar\eta'+q\,\mathrm{div}'\bar\eta'$，可由 Gauss 曲率变分和
$\mathrm{div}'Q-d'q=-Y'+(Q-qI)\bar\eta'$
直接核对。故 $V\mu$ 只剩
\[
          -2Q:\mathcal D'\eta'+q\,\mathrm{div}'\bar\eta'
                 +O(T'\mathcal D'Q)
\]
及零阶项；其中 $\mathrm{div}'\bar\eta'=\bar\mu-W_\rho/\mathfrak a$。所以短边质量只需 $\bar\mu$ 的 $\sup_u L^2_v\mathcal H^k$，不需要 $\mathcal D'\bar\eta'$ 在同一范数内受控。旋度同理已知。这也是实际在 $E_g$ 中只放 $Q,\eta'$ 的原因。

下面证明
\[
                   E_b+E_g\le S M_* .\tag{5}
\]
用低纵阶 (8) 的一阶 Hodge，主常数与 $S$ 无关，权 $m$ 只依赖 $u$。所有待估多一阶项都按差取，先给未加权的第 $k$ 阶余项。
* $Q,\eta'$ 用低纵阶 (9) 于每个 $u$，$\sup_u L^2_vH'_k$ 费用至多 $S M_*$。确实只用 $X,Y'$ 的 $F_*$，其余量均在 $\mathcal R_g$。
* $P$ 用同一式后取 $L^2_u$，费用至多 $S(M_*+\sqrt d E_b)$，因为 (3) 型的 $VP$ 需多一阶 $\bar\eta'$。$\bar\eta'$ 用低纵阶 (10)，将 $U\bar\eta'$ 右端按 $L^2_{u,v}$ 估计，只需单个 $\Pi$ 乘逐 $u$ 的有界差，或 $P_*,A_b,G_*$ 等本已在 $L^2_u$ 的量。费用为 $S M_*$。在 (10) 的面积项中 $p$ 有一致界：首面 $|p|\le2$ 来自剩余仿射长度时需留足比例余量，若末端只留 $1/S$ 的 $u$ 余量则用 $S$；要覆盖无统一余量的最末边，先截去其中的一半余量。$p$ 在新带上的变化用 $V$ 交叉迹式仍可能带 $\Pi$，此处也可一律乘只依赖 $u$ 的积分因子 $\exp(-\int_0^u \sup_\theta |p|)$，其逆由 (4) 和暂假至多 $S$，于是 (10) 保持成立而不用一致迹界。

记 $\bar M=\sup_u\|\Delta\bar\mu\|_{L^2_v\mathcal H^k}$。短边的 $\mathfrak a D'\tau,\mu$ 按 $V$ 输运，只用 $E_g,\bar M$ 和小量，由时间长度给
\[
       E_g\le S\{M_*+d(E_g+\bar M)\}. \tag{6}
\]
这里的 $W$ 顶阶只用 $F_*$ 及低阶 $D_*$。采用 $W_\rho$ 的质量后无 $PX$ 一类未计的大项。

处理长边 $\mathfrak a D'\pi$ 时，取至 $k$ 阶的 $m\varphi^2$ 能量，先取每个 $u$ 上 $L^2_{v,\nu}$。最高的 $P\mathcal D'P$ 中，$\mathcal D'^{k+1}\Delta P$ 由该截面的一阶 Hodge 控制为同截面 $\mathfrak a D'\pi$ 的最高阶乘绝对常数，加余项 $e(u)$；后者的 $L^2_u$ 至多 $S(M_*+\sqrt d E_b)$。这里的 $e$ 包括 $\bar Y'$、$T'P$ 的 $k$ 阶，角连接差乘 $P^0$ 也是一个 $\Pi$ 乘 $A_g$。因此前者产生 $C_k\varrho(u)$ 倍能量可吸收，后者在**范数**方程中保持为 $S\Pi(u)e(u)$，只作一次 $L^2_u$ 配对，不以 Young 平方后再积 $\Pi e^2$。其余至多两个大因子的差，包括正阶换阶、平移差乘旧迹导的项，均是 $S\Pi^2$ 乘 $\sup_uL^2_v$ 已知小量，或 $S\Pi$ 乘 $L^2_{u,v}$ 已知小量。需要用到低阶 $D'\pi$ 本身时只含一次大因子。最高自乘另有 $L_u=-1+O(Sd^{1/2}\Pi)$；归一化面积的 $+1$ 由正阶交换抵消。从 $u=0$ 处积分范数不等式，得到
\[
    \sup_u\|\Delta(\mathfrak a D'\pi)\|_{L^2_v\dot{\mathcal H}^k}
        +\|\Delta P\|_{L^2_{u,v}\mathcal H^{k+1}}
        \le S(M_*+\sqrt d E_b). \tag{7}
\]
对 $\bar\mu$ 也用能量的方根形式。最高 $P\mathcal D'\bar\eta'$ 用每个 $u$ 的 Hodge，$\bar\mu$ 的同阶主项只花 $C_k\varrho$，余项的 $L^2_u$ 费用如上。$T'\mathcal D'P$ 用 (7)，$P\mathcal D'\eta'$ 用 $E_g$ 乘 $\Pi$，由此
\[
       \bar M+\|\Delta\bar\eta'\|_{L^2_{u,v}\mathcal H^{k+1}}
              \le S(M_*+\sqrt d E_b+E_g).
\]
与 (6)、(7) 合并即 (5)。各步用的是相同的侧壁权，低阶无权点态由低纵阶 (7) 丢一角阶恢复。$\Pi$ 只在输运不等式右端和短边点态估计中出现。

### 2.4　曲率通量和点态改进

低纵阶 (13) 成为
\[
\begin{split}
 F_*^2+G_*^2\le S\{&
    d(A^2+N^2)+\sqrt d F_*T_*+dT_*^2\\
    &+dH(G_*+D_*)+\sqrt d\, T_* (E_g+E_b)\}.
\end{split}\tag{8}
\]
说明大因子的计法。含 $P\mathcal D'(Q,\eta')$ 的额外主误差用 $\|\Pi\|_{L^2_u}E_g$，$Q\mathcal D'P$ 用 $E_b$。$U$ 方向 $W$ 的能量乘子和 $V$ 方向 $\bar Y'$ 的一样在 $L^2_{u,v}$ 至多 $S\sqrt d T_*$。其余混合体项的两个曲率或系数差中，若一个是 $X$，另一个至多有一个大因子，可用 $F_*$ 的 $\sup_u L^2_v$ 与另一个的 $L^2_{u,v}$ 再按 $u$ 作 Cauchy–Schwarz。若 $\Pi$ 乘两个有界类型差，其中 $Y',W$ 任一出现时可用其 $\sup_u L^2_v$ 的 $F_*$ 以及 $L^2_{u,v}$ 的 $\sqrt d T_*$；若是 $\Pi$ 乘一小一大，亦然，因大者本身有 $L^2_u$ 界。两大差直接相乘只出现在 $V$ 能量中，此时无第三个大系数。纯 $X$ 的低阶项如有 $D'^j P,D'^j\omega$，则用 $S\|\Pi\|_{L^1_u}$ 乘两个短边通量上确界，依阶归纳。角分部系数只需 $rD_{\rm ang},T'$，没有大因子。

代入 (3)、(5)，因 $M_*=F_*+\sqrt d(T_*+N+A+H)$，同样可吸收，得到
\[
    F_*+T_*\le S(\sqrt d A+dH),\qquad N\le S(A+dH). \tag{9}
\]
低阶 $X$ 用 $U$ 输运恢复，所有系数损失仅 $\int\Pi$ 或 $L^2_u$ 配对，闭合暂假。两次比较与前稿相同。固定有限问题的延续可依赖 $\sup\Pi$，但统一估计 (9) 的常数不依赖该上确界。$V$ 导数按平均势稿 §3 的次序恢复时，$V$ 不微分 $\Pi$，至固定低阶仍保持同一两类上界。主项传播式 (8)（缩角稿）也不变，其 $U$ 导数允许乘 $\Pi$。

真脉冲差另有以下低阶改进（含少量缩放角导），在 (9) 之后直接积分：
\[
\begin{array}{ll}
 \Delta\mathcal R_g\setminus\{\Delta X\}=O(S\delta A_0),
       &(\Delta Z,\Delta\bar Y')=O(S\Pi\,\delta A_0),\\
 (\Delta P,\Delta\omega,\Delta L_u)=O(S\Pi\,\delta^2 A_0),
       &\Delta\ell,\Delta(c/r),\Delta F=O(S\delta^2 A_0).
\end{array}\tag{10}
\]
先从 $V$ 方向用 $\Delta X$ 的点态及角导界取得所有 $V$ 量的 $\delta A_0$ 界（大者乘 $\Pi$），再对 $\mathcal C_1$ 沿 $U$ 用 $\int\Pi$，取得相同改进。最后 $VP,V\omega,VL_u,V\ell,V(c/r),VF$ 的源均不直接含 $X$，再沿 $V$ 积一次。半径和余量可始终留略小的内管。每步低阶损失都在预留的固定角阶内。


## 3　吸收粗连接的测试势

[平均势稿 §1](E平均势.md) 的 $b_\rho$ 球允许类空路径在一处 $P$ 尖峰中走很长的切向距离。这里改用有限段因果路径。固定 $\rho$ 和 $s=\rho^{1+1/1000}$。令
\[
   \mathcal K(l,N;p)
\]
为从 $p$ 出发、$b_\rho$ 长度至多 $l$ 的绝对连续路径的端点集。路径至多分为 $N$ 段，每段基点速度几乎处处同时在未来因果锥内或同时在过去因果锥内，允许零速度和任意竖直运动。可等价按 $b_\rho$ 单位速上界规定总时间，停下填满时间。该关系对称，复合时长度和段数分别相加。$\mathcal I(l,N;p)$ 指其中长严格小于 $l$、每段分片光滑且基点速度严格类时、端点为开可达的部分。具体可用末段长度正、在一个坐标小盒中严格类时留余量，故末段终点可作任意小变动，依赖初值和始点的可达关系也是开关系。允许通过给短竖直运动加任意小的类时底速度并补一段反向运动，逼近纯竖直路径。

在平均势稿 (2) 的尺度选择中作以下替换。固定 $N=8$，要求有紧块能把从 $p$ 起、总长 $9\rho$、至多 $4N$ 段的路径全部限制在其内部（可具体要求无此类路径到达某相对紧光滑域的边界，算到首次离开为止）。并要求
\[
\begin{split}
 |\mathcal K(8\rho,3N;p)|&<
         \rho^{-1/20}|\mathcal I(s/3,N;p)|,\\
 \mathcal K(s,2N;p)&\subset O'\Subset O,\qquad
      \overline O\subset\mathcal I(\rho,N;p),\qquad
       \mathfrak p(O',O)>\rho^{-7/4}.
\end{split}\tag{11}
\]
这些条件联合开。紧域内路径用弧长参数，相邻资料下等度连续，按分段点提取收敛子列，极限速度在相应闭凸锥与闭单位球的交内，故 $\mathcal K$ 紧且上半连续。首次离开也可如此取极限，故紧性条件开。$\mathcal I$ 开关系给下体积半连续及 $\overline O$ 的稳定包含。由此只需保留严格体积差即可。

原来的覆盖和重叠度证明不变：选取极大不交 $\mathcal I(s/3,N)$ 族，任一未选中心属于某所选的 $\mathcal K(s,2N)$，过同一点的各 $O$ 的小集全落在任一相应 $\mathcal K(8\rho,3N)$ 内。因此以 (11) 的示性函数代入原级数，所得 $\mathcal V_{\rm caus}$ 具有 (3)（平均势稿）的可积性和相同的联合下半连续、局部有界性质。固定紧块上小长度的路径仍属于旧 $b_\rho$ 球；$\mathfrak p$ 试常数时需要 $O'$ 体积有下界，可在 $\mathcal I(s/3,N)\subset\mathcal K(s,2N)$ 上取到。

## 4　粗纵向的沿线平均

仍采用平均势稿 §3 的实收者尺度 $h^2=Wu/Wv,\ L=Bh^2$，时间 $s_1=(u-u_*)/h^2$。为免混淆，以下只在本节记
\[
        H_1(s_1)=1+h^2\Pi(u_*+h^2 s_1),\qquad
                 \int_{0}^{C\delta} H_1^2 ds_1\le S . \tag{12}
\]
实收者的 $h$ 与 §2 的盘半径无关。行程在首面附近且 $u$ 余量足够。仍取 $w=\delta^{4/3},\ T=w/B$。物理 $\widehat g=(B/h^2)g$ 在坐标 $(s_1,v,\xi)$ 上的一阶导数及对一阶导的有限次 $v,\xi$ 导数至多 $S H_1$；纯空间导数则至多 $S$。事实上每个 $U$ 方向系数带 $h^2$，例如 $P$ 或 $L_u$，屏角系数及 $V$ 系数只用 $\mathcal R_g$。对于 $\partial_{s_1}(h c/\lambda_0)$，用 $V$ 微分和 $U\eta',U\bar\eta'$，亦满足此界。没有 $UP$。

参数化测地线的右端及其对位置、速度的导数至多 $S H_1$。由 (10)，在同一位置右端差为
\[
                  O\big(S A_0(\delta+\delta^2 H_1)\big).
\]
可用标架速度方程避免对 $c$ 求额外微分。两线同 $s_1$ 的归一位置、标架速度差均为 $O(S\delta^2 A_0)$，因 $\int_0^{C\delta} H_1\le S\sqrt\delta$。初值近似 $Dv=1+O(S\sqrt\delta)$，故 $v=s_1+O(S\delta^{3/2})$，相位内区仍有长度可比 $\delta$ 的共同中心集。

在平均势稿 (8) 中写反向项为 $dF_1/ds_1+G$。由 (10)、(12) 和该式的代数表示，沿两线有
\[
 \begin{aligned}
 |F_1|&\le S H_1,& |G|&\le S H_1^2,\\
 |\Delta F_1|&\le S\delta^2 A_0 H_1,&
 |\Delta G|&\le S A_0(\delta H_1+\delta^2 H_1^2).
 \end{aligned} \tag{13}
\]
这里差已包括位置变化。逐项说明：$F_1=-h^2 C P$，同点 $\Delta C$ 只需速度和 $Ba$；$h^4P^2,h^4 L_u P$ 的差按大因子误差；$h^2 VP$ 用交叉 Ricci 和 (10)，有 $\delta A_0 H_1$；$h^2 z^i\widehat E_i P$ 用缩放角导；$dC/ds_1$ 由速度及 $Ba$ 的一阶式，差至多 $S A_0(\delta+\delta^2 H_1)$。空间导数比较按同样的 $H_1,H_1^2$ 界乘位置差。除主项与 (13) 外的曲率代数项差至多 $S\delta A_0 H_1$。于是在长 $w$ 的试验窗上，分部积分后的平均误差至多
\[
       S A_0\big(\delta^2 w^{-3/2}+\delta w^{-1/2}
                       +\delta^2 w^{-1}\big).
\]
**此处第一项按 $w=\delta^{4/3}$ 恰为常数，故在本稿必须改取**
\[
               w=\delta^{5/4},\qquad T=w/B,\qquad
                     \rho\asymp\delta^{9/8}/B . \tag{14}
\]
以后均用 (14)。三项均多固定小幂。主项在试验窗内的变化由 $\int H_1\le S\sqrt w$ 和相位变化 $O(Sw/\delta)$ 给出，故有平均势稿 (9) 的第一条。第二条改为
\[
         F_{ij}^{\rm small}=\frac d{ds_1}F_1+G_1,\qquad
             \|F_1\|_{L^2(I_{s_1})}+\|G_1\|_{L^1(I_{s_1})}\le S . \tag{15}
\]
$G_1$ 已包括所有其他曲率项。该式及其固定一阶空间导数版在相邻线同样成立，因参数变分时不触及 $UP$。由此截断积分在试验横截面上相差至多 $S w^{-1/2}|Y|$，故平均势稿 §4.2 中将 $b$ 再增大两级即可。

## 5　测试柱与球的控制

沿用平均势稿 §4.1 的类时坐标。导数常数必须按 (12) 修改：一阶导及逆的**坐标变换**仍至多 $S$，二阶中含两次时间导的分量及其空间导数允许 $S H_1$。这是测地线方程右端的可积 Lipschitz 界和纯空间变分方程的直接结果。式 (10)（平均势稿）为精确恒等式，故物理图上度量及逆、正交标架及逆至多 $S$，时间一阶导数至多 $SB H_1$，空间一阶导数至多 $SB$，时间一阶后再求空间一阶至多 $SB^2 H_1$。平行标架的空间一阶导数用后一个界乘时间积分，仍至多 $SB$。试验张量系数亦然。

对平均势稿 §2 的一维检验，改用无量纲时间 $s_1$，记 $m$ 为 $z^2$ 在线段 $I_{s_1}$ 的均值，$D_z=\|\partial_{s_1}z\|_{L^2(I_{s_1})}$。于是 $\sup |z|\le\sqrt m+C\sqrt w D_z$，$\sup|z^2-m|\le C\sqrt{wm}\,D_z$。由 (15) 分部，只需
\[
   \left|\int (z^2-m)\psi_0 F_{ij}^{\rm small}ds_1\right|
                  \le S(\sqrt m+\sqrt w D_z)D_z .
\]
含 $\psi_0'$ 的项用 $\|\psi_0'\|_2\lesssim w^{-1/2}$，其余由 (15) 直接成立。物理水平导数平方的费用至少 $B D_z^2/S$，试验主项为 $\zeta C B w A_0 m/S$，其中 $C$ 是横向、纤维截断。测试的自身梯度多了 $H_1$，平方误差至多
\[
       S B\zeta^2 C\delta^{-b_3}
          \int H_1^2 z^2 ds_1
       \le S B\zeta^2 C\delta^{-b_3}(m+w D_z^2).
\]
以上先固定每根线，再按横向和纤维积分；有界的体积密度因子仍记入 $S$。用一半水平费用吸收 $D_z$，选 $\zeta=\delta^{b_2}$，$b_2>b_3+M+10$，可得同一 $\mathfrak p>\rho^{-7/4}$ 结论，$\epsilon$ 选得充分小。

最后核对 (11)。按一维 Hardy–Littlewood 极大估计和 (12)，在长可比 $\delta$ 的共同中心集中，舍去任意指定小比例后可保持
\[
        \sup_{a>0}\frac1{2a}
        \int_{s_c-a}^{s_c+a} H_1^2 ds_1\le S/\delta
\]
（在可用带外延零）。两解共用同一 $\Pi$ 和 $s_1$。在任一好中心的物理图中作常线性变换，以中心标架为标准，作为大小比较；时间变量仍用原 $t$。沿总 $b_\rho$ 长 $l\le9\rho$、段数至多 $4N$ 的分段因果路径，限制移动标架大小至比竖直控制所能达到者大固定倍数。基点速度在每一段受 $S|dt|$ 控制，且 $t$ 单调，始终 $|t|\le S l$。于是该段水平平移对标架系数的变化至多
\[
           SB\int_{-Sl}^{Sl} H_1(s_c+Bt)\,dt
                 \le S B l/\sqrt\delta=o(l/\rho).
\]
故限制闭合；度量在此盒的变化同样趋零，速度锥比较一致。反向，较小物理盒内两点总可由两段严格类时折线相连（第一段未来，第二段过去），长至多 $S$ 倍坐标差，零位移时加任意小的回折。两段可分别平行移动纤维并补上小的竖直变化，后者沿有正长度的底段同时完成。这样以不超过 $N$ 段、长严格小于 $l$，便可到达一个物理半径 $l/S$、竖直半径 $l/(S\rho)$ 的开邻域，$0<l\le\rho$。对每个终点可把最后一小段保持严格类时，故属于 $\mathcal I$。比较体积即得 (11) 的严格体积不等式，损失 $S$ 由 $1/100<1/20$ 的余幂吸收。试验柱的全高 $T$ 及中心处小纤维块也可如此到达，因 $ST\ll\rho$；$\mathcal K(s,2N)$ 在其半块内，因 $\epsilon$ 可选至 $S s\ll T\delta^{M+8}$。所需包含与域的存在如平均势稿。

因此同一批旧、新观察者上的 $\mathcal V_{\rm caus}$ 积分之和仍至少 $\delta\,\rho^{-3/2}/(SB)\to\infty$。这给出 (1) 条件下的 Baire 排除候选。**实际输入尚未得到的部分**主要是角管存在与 (1) 的正阶角估计，以及光源、蓝移和实收者条件。从一条线的 Raychaudhuri 方程不能推出这些输入。此稿需连同前两稿核查短边质量抵消、加权范数和局部变分量，未作独立审定。
