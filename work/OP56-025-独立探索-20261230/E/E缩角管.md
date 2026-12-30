# 远脉冲的缩角版本

E 负责人，接 [E远脉冲](E远脉冲.md)。本稿修改双零规范、角向导数和通量。它把无割和高阶角控制的要求缩到一条入射生成线邻域，**允许邻域向终端缩窄到实测蓝移的负二分之一次幂**。同一脉冲仍可作用于许多不同管。文中的几何条件不是任意弱延拓的已知性质。

## 1　入射数据

沿用 [远脉冲 §§1、6、7、9–11](E远脉冲.md) 的参数 $S=B^{o(1)}$，$B\to\infty$。上界中的 $S$ 按需要重选，可吸收已有次指数因子的任何固定正幂。设从外球 $S_R$ 发出的无割入射面 $v=0$ 上
\[
   U=2a k,\qquad k=-\nabla v,\qquad
   \lambda=D(\theta)(1-e^{-u}),\qquad
   r=r(u)=e^{-u/2},\qquad 2a=D(\theta)r^2
\]
（$k$ 为 $\lambda$ 的仿射切向）。$D$ 及逆、固定阶初始导数至多 $S$。令 $u\in[0,L_*]$，$L_*=\log B+o(\log B)$。在角坐标盘中可取中心为零。**只在** $|\theta|\le 2h r(u)$ 上作如下假设，$1/S\le h\le1$。

* 生成线至此仍无割并在内侧初片依赖域的光边上，稍留开余量。首端球及普通初边归一化同远脉冲 §6。
* 诱导屏度量 $\gamma$、逆以及 $\partial_u^i(r\partial_\theta)^j\gamma$ 到 $i\le3,\ j\le k_0+18$ 阶至多 $S$，$k_0=16$ 即可。记 $P=\tfrac12\partial_u\gamma$。在每个固定角标号仍在此盘内的时段上
\[
     \int |P|_\gamma\,du=o(\log B) \tag{1}
\]
一致成立。可按远脉冲 §9.2 用面积及末收缩代替。
* 实收点在 $u=\log B+o(\log B)$、距上下端至少 $1/S$、$|\theta|<hr/4$，初始单位观察者标架的时间向量 $W$ 满足
\[
      B/S\le Wv\le BS,\qquad Wu\le BS . \tag{2}
\]
这里 $u,v$ 的一阶射流在首面由两零条件给定，不依赖新带内的角规范。

则远脉冲 §§1、8 所述 Baire 排除结论仍成立。以下证明这个改进。它既可用在一整族球上，亦可对每个实收者使用不同角管。对每次发射要求同一个球与同一组统一常数；允许的有限次择一及不同蓝移大小见远脉冲 §9.3。

## 2　把沿生成线的平移改为沿短边积分

用
\[
  g=-2a(du\otimes dv+dv\otimes du)
       +\gamma_{AB}(d\theta^A-c^Adu)(d\theta^B-c^Bdu),
  \quad V=\partial_v,\qquad U=\partial_u+c.
\]
在入射面 $c=0$。标架仍沿 $V$ 屏平行，交球上用正交标架再沿首面 $U$ 屏平行。[$P,Q,\ell,L_u,L_v,\eta,\bar\eta,\omega,D_{\rm ang},F$ 及 $X,Y,Z,\bar Y,\bar X$](E远脉冲.md) 取原来的几何定义，其中 $F$ 为角正交标架 $e_A$ 在 $\partial_{\theta^i}$ 中的分量。局部只用正交两标架。原稿 (4)、(5) 和 (6) 前三方程不变，去掉 $b$，把剩余方程换成
\[
      VF=-QF,\qquad Vc=-2a(\eta-\bar\eta)^\sharp . \tag{3}
\]
因为 $[V,e_A]=-Q_{AB}e_B$ 及 $[U,V]=2a(\eta-\bar\eta)^\sharp$。改规范正是为使 $c$ 从零起随 $v$ 变化。若沿长边累加位置偏差，末端宽 $r\sim B^{-1/2}$ 的角管可能整个错开。

新的角微分为 $D_i'=r e_i$，在每一截面上按物理角半径 $r$ 缩放。未知量取
\[
\begin{array}{l}
  {\cal R}=(X,Y',Z,\bar Y',\bar X),\qquad Y'=rY,\quad\bar Y'=r\bar Y,\\
  {\cal A}=(Q,r\eta,\log(a/r^2),L_u,\omega,rD_{\rm ang},F,c/r),\\
  {\cal C}=(P,r\bar\eta,L_v).
\end{array} \tag{4}
\]
记 $\mathfrak a=a/r^2$，上下为 $S,1/S$。当 $V$ 对 (4) 中量微分时 $Vr=0$，$U\log r=-1/2$。于是曲率表中所有角算子都改为 $D_i'$ 与 $rD_{\rm ang}$ 及其代数缩并，原先以 $a$ 作主部权的地方改成 $\mathfrak a$，四行通量权相应变为
\[
 (1,\mathfrak a),\quad(\mathfrak a,1),\quad
 (1,\mathfrak a),\quad(\mathfrak a,1).
\]
零阶系数是 (4) 的光滑代数组合和 $\mathfrak a$，无 $r^{-1}$ 的无补偿因子。例如 $U X$ 中的 $a\not\nabla Y$ 变成 $\mathfrak a\not\nabla'Y'$，$VY'$ 中的 $\mathcal D X+TX$ 变成 $\mathcal D' X+rTX$；$U\bar Y'$ 多 $-\bar Y'/2$。$\mathcal A$ 均沿 $V$ 输运，$\mathcal C$ 沿 $U$，前者右端没有 $\bar X$，后者依 $P,r\bar\eta,L_v$ 成三角形。交换式为
\[
   [U,D_i']=(-\tfrac12 I+\omega-P)_{ij}D_j',\qquad
   [V,D_i']=-Q_{ij}D_j',\qquad
   [D_i',D_j']=O(rD_{\rm ang})D'.
\]
$U$ 算子取差时多 $(\Delta c/r)\,r\partial_\theta$ 作用于旧量。其系数属于 $\mathcal A$，这是本规范的一个必要作用。

首面上 (4) 中的所有量以及 $F^{-1},\mathfrak a^{\pm1}$ 及相应的缩放角导数，均由 §1 给出上界 $S$。证明照远脉冲 §11.1 顺序，每次用 $r\partial_\theta$ 作角导数，在长边交换时多出的系数为 $-j/2$，不会增加增长。具体地，$F$ 沿 $U$ 由 $-PF$ 输运，得 $rD_{\rm ang}$。$\bar X$ 由 $U P$ 给出，$\bar Y'$ 经 Codazzi 为 $\mathcal D'P+O(P rT)$ 的缩并，$r(\eta+\bar\eta)=d'_{\rm ang}\log D$。于是 $r\bar\eta$ 的长边最高自乘为 $-1/2+O(|P|)$。$Q$ 方程中的 $aK_\gamma$ 和 $a\not\nabla\eta$ 分别用 $r^2 K_\gamma,\not\nabla'(r\eta)$ 控制。再取 $Z,Y',L_v,X$，均无负幂损失。每个固定角标号可从先前各截面同角位置积分，因盘向未来缩小。所需一阶 $U$ 导数同理。


## 3　收缩盘上的比较估计

取 $0\le v\le d$，其中 $d$ 是 $B$ 的任意固定小负幂；正式脉冲时 $d=\delta$。截面用盘
\[
   \mathbb D_{u,v}=\{|\theta|<r(u)(h-v/\sqrt d)\}.
\]
$v=0$ 处可先留大一点的盘。暂假 (4) 及其至 $\lfloor k/2\rfloor+1$ 阶缩放角导数与参考量相差不超过 $d^{1/2}$，$k\ge 12$。参考量可为冻结首面值，也可为已控制的旧解，$c/r=O(Sd)$ 对真解由 (3) 取得。盘边函数 $\varphi=|\theta|-r(h-v/\sqrt d)$ 满足
\[
  U\varphi\gtrsim rh,\qquad V\varphi=r/\sqrt d,\qquad
  |D_i'\varphi|\le Sr .
\]
故侧面是严格出流。对曲率能量的每一行，角通量乘 $D'\varphi$ 不超过 $Sr$ 乘两零通量密度的几何平均，在 $U\varphi,V\varphi$ 上有严格吸收。对因果向量用
$|d\theta-c\,du|\le Sr\sqrt{du\,dv}$ 即有同样结论。可在角外按远脉冲 §9.1 用全角极短边补交球，局部拼入真发展。

取归一化面积 $d\nu=r^{-2}d\mu_\gamma$，记 $H'_j$ 为用 $D_I'$ 至 $j$ 阶、零阶在内的球面 $L^2(d\nu)$ 和，$\dot H'_j$ 表只取恰好 $j$ 阶。每一盘上用 $z=\theta/r$ 后，均是半径在 $[h/2,h]$ 的常规盘，面积、系数及逆和所需低阶导数至多差 $S$。因此低阶 Sobolev 与乘积界损失至多 $S$。换到固定坐标时只需系数到相应的低阶，最高阶乘积可直接用 $D_I'$ 的 Leibniz 公式。例外的坐标角导作用于已知旧量，写成 $r\partial_{\theta}$ 后对该光滑已知函数逐次以 $D_i'$ 求导，至多用 $k-1$ 阶新 $F$。用旧 $F$ 加其差，最高阶差乘低阶其他差或已知差系数，仍是线性上界。

**重要的归一化损失。** 关于 $U$ 的面积变化为
\[
       \mathcal L_U d\nu=(1+p)d\nu,\qquad p=\mathrm{tr}P .
\]
若直接估零阶通量，会多出危险的 $+1$。下面只对 $j\ge1$ 阶使用长边能量；交换的 $-j/2$ 给出 $1-j\le0$。零阶另用点态输运。取
\[
  m=\exp\!\left[-C_k\int_0^u
       \sqrt{|P^0(s,0,\theta)|^2+(1+L_*)^{-2}}\,ds\right].
\]
上标 0 表示参考量。$m^{-1}\le S$。由 $r(u)\le r(s)$ 对 $s\le u$，缩放角导数 $D'm$ 有界于 $S$，$Vm=0$。$U\log m$ 除 $-C_k$ 倍的被积函数外只多 $O(Sd)$，因 $c/r=O(Sd)$。用 $m\,d\nu$ 作各行能量的共同权，可吸收 $C(k)|P|$，余下的 $O(Sd^{1/2})$ 长边可积无损。参考量若非冻结，要求 $P^0(u,v,\theta)-P^0(u,0,\theta)=O(Sd)$，由下述先估背景步骤的 $V$ 导数界给出。

为统一两次估计，设在 $u=0$ 的曲率差 $H'_k$ 至多 $S A$，其余差至多 $SdA$，$v=0$ 所有差为零。允许各 $V$ 方程的参考量另有 $H'_k$ 误差至多 $S H$，$U$ 方程精确。两次使用分别是 $(A,H)=(d,1)$ 和 $(A_0,0)$。前一次的短边差取 $O(Sd)$ 时，$\mathcal C$ 的初值也只保证 $O(Sd)$，故统一将其上界写成 $S d(A+H)$。$\mathcal A$ 取首面初值。以下字母均表示新旧差范数。
\[
\begin{aligned}
 F_j&=\sup_u\|(X,Y',Z,\bar Y')_{\rm diff}\|_{L^2_v\dot H'_j},&
 G_j&=\sup_v\|(Y',Z,\bar Y',\bar X)_{\rm diff}\|_{L^2_u\dot H'_j},\\
 F_*&=\sum_{j=1}^k F_j,\qquad G_*=\sum_{j=1}^k G_j,\qquad
 N=\|\Delta X\|_\infty,\\
 A_*&=\sup_{u,v}\|\Delta{\cal A}\|_{H'_k},&
 C_*&=\sup_{u,v}\|\Delta{\cal C}\|_{H'_k},\\
 D_*&=\sup_{u,v}\|(Y',Z,\bar Y',\bar X)_{\rm diff}\|_{H'_{k-1}},&
 T_*&=A_*+C_*+D_*+G_* .
\end{aligned}
\]
通量内为各个变盘上的积分。隐含权 $\mathfrak a$ 或 $m$ 与一的比较常数均记入 $S$。

先有
\[
\begin{split}
 A_*+D_*&\le S\{\sqrt d F_*+d(N+A_*+C_*+D_*+H)\},\\
 C_*&\le S\{d(A+H)+G_*+D_*+A_*\},\\
 N&\le S\{A+C_*+D_*+A_*\}. \tag{5}
\end{split}
\]
第一式对 $\mathcal A$ 用 (3) 及各 $V$ 方程，右端的曲率只用 $X,Y',Z$。对 $D_*$ 用四行右列，角导主部恰用 $F_*$ 至 $k$ 阶，低阶零导用 $N,D_*$。$V$ 在此规范恒为 $\partial_v$，短边上 $q$ 有界于 $S$，缩盘无流入。第二式按次序解 $P,r\bar\eta,L_v$。在零阶逐点用 $U$ 积分，$P$ 的自乘上界为 $L_u+O(|P|)$，$L_u=-1+O(Sd^{1/2})$，$r\bar\eta$ 的为 $-1/2+O(|P|)$，其余靠已解量；故取 $m$ 后只用次指数常数。对 $j\ge1$ 以 $m\,d\nu$ 作 $U$ 能量，前述 $1-j$ 和 $m$ 消去危险自乘，顶阶旋转作用斜对称，低阶依次归纳。$\mathcal C$ 取差中新出现的 $(\Delta c/r) r\partial_\theta$ 作用在旧 $\mathcal C$ 上，按 $A_*$ 计。第三式逐点沿 $U$ 用 (1) 型的 $X$ 方程；$\mathcal D'Y'$ 至多用 $D_*$，齐次最高项只有 $-p/2$ 和斜旋转。由此证明 (5)。

对四行曲率用上述正阶通量。得
\[
 F_*^2+G_*^2\le S\left\{
     d(A^2+N^2)+\sqrt d F_* T_*+ d T_*^2
       +dH(G_*+D_*)\right\}. \tag{6}
\]
核查如下。先固定 $j\ge1$。球面分部与远脉冲 §4 相同，各权、角导和角联络均按 §2 缩放。$V$ 微分通量权时 $V\log\mathfrak a=L_v$，$U$ 微分时 $U\log\mathfrak a=L_u+1$。仅 $X$ 的平方须在长边吸收，其通量自身没有 $\mathfrak a$ 权，归一化和 $m$ 已处理最高阶。对纯 $X$ 差的低阶项，允许损失 $S\sum_{i=1}^{j-1} F_i^2+SdN^2$，用 Cauchy–Schwarz 和 $m$ 下界将当前阶 $F_j^2$ 的小部分吸回；从 $j=1$ 至 $k$ 只递推有限次。余下混合体项，每个 $X$ 差的 $L^2_{u,v}H'_k$ 至多 $S(F_*+\sqrt d\,N)$，其余未知差至多 $S\sqrt d\, T_*$。所有 $H$ 源仅来自 $V$ 方程，其能量乘子是 $G_*$ 一侧的量，故只花费 $SdH(G_*+D_*)$。初边通量为 $Sd A^2$。这给出 (6)，没有使用任何零阶的长边归一化能量。

由于 $d$ 是固定小负幂，(5)、(6) 依次吸收给出
\[
 F_*+G_*+A_*+C_*+D_*\le S(\sqrt d\,A+dH),
 \qquad N\le S(A+dH). \tag{7}
\]
例如先将 (5) 代入得 $T_*\le S(G_*+\sqrt d F_*+d(A+H))$、$N\le S(A+T_*)$，然后用 (6)。在 $V$ 不给 $X$ 的方程时，仍可按原稿对 $X$ 的 $U$ 输运作正阶至 $k-2$ 能量，右边只用 $D_*$ 的 $k-1$ 阶，得相同低阶逐点界。这严格改进暂假。这里 $A_0=\delta^{M-2}$，$M$ 选得充分大。固定每个有限 $B$ 的相交特征存在与延续同远脉冲 §4.3；本规范下 $UF$ 由 $[U,e]$ 给出，$Uc$ 由 $U$ 微分 (3) 取得，固定 $B$ 可用全部角导。证明只需紧含于出流盘及矩形的区域。


## 4　旧解短带、主项和观察者

首面上 (4) 的分量冻为不随 $v$ 变化，$c=0$。所有 $U$ 方程仍精确，$V$ 方程残差在缩放角导下为 $O(S)$。旧 Cauchy 短边的差为 $O(Sd)$。先取 $k=k_0+4$ 用 (7)，$A=d,H=1$，在略大盘上取得旧解。可直接取 $d=\delta$ 并在角外和上边先留固定倍数的余量。为对旧解再求一次 $V$ 导，$V X$ 按远脉冲 §11.2 沿 $U$ 积分，$[U,V]$ 的角系数除以 $r$ 为 $O(S)$，$VP$ 由交叉 Ricci 式，$V(r\bar\eta)$ 用 $r(\eta+\bar\eta)=d'_{\rm ang}\ell$。其余 $V$ 导由方程或对 $UL_v$ 微分。反向 $U\bar X,UL_u,U\omega$ 等在短边积分，$UF$ 用 $r\partial_\theta(c/r)$，$Uc/r$ 用 (3)。因首面已有一次 $U$ 导数，均得 $O(S)$。因此在缩放坐标中旧解有终段所需的一阶界。对于 $U$ 方程给出的变量，这里的 $\partial_u$ 也有界于 $S$，因为 $c/r=O(Sd)$。这些推导中只在初始 $u=0$ 上需一般的 $v$ 正则性，那里是未扰动 Cauchy 短边。

在同一坐标参数域上，对真实脉冲取 $k=k_0$ 作第二次比较，$(A,H)=(A_0,0)$。初边 $v=0$、$u=0$ 的标架条件及
\[
     \Delta X(0,v,\theta)=\pm\tfrac12 A_0 D_0(\theta) f''_0(v/\delta)
                             +O(S\delta A_0)
\]
均同远脉冲 §6，因 $v$ 的参数及沿 $V$ 移动的角标在 $u=0$ 没有改变。把 $X$ 方程留旧解的齐次部分沿旧 $U$ 积分，位置误差项为 $(\Delta c/r) r\partial_\theta X$，由 (7) 可积为 $O(S\sqrt\delta A_0)$。故
\[
       \Delta X(u,v,\theta)=
         \mathcal T^0\big[\pm\tfrac12 A_0 D_0 f''_0(v/\delta)\big]
         +O(S\sqrt\delta A_0). \tag{8}
\]
$\mathcal T^0$ 包括旧 $U$ 特征的角标拉回。齐次方程中只有 $P^0$ 及旋转的最高作用，沿真实 $U$ 积分用 §3 的 $m$，故范数及逆不超过 $S$。主项的 $\partial_u,r\partial_\theta,\delta\partial_v$ 导数均至多 $S A_0$。事实上 $r\partial_\theta$ 与 $U$ 交换时有 $-1/2$ 和 $O(\partial_\theta c)=O(Sd)$，后者由 (3) 及一阶缩放角导数得出。$V$ 交换项也仅为 $O(S)r\partial_\theta$。$U$ 特征回到首球时的角偏移至多 $\int S\,d\,r(u)\,du=O(Sd)$，其中 $d$ 表示带宽。可按有限个稍有重叠的极化角域统一使用 (8)。

终段取平衡零标架 $\sqrt B V,(\sqrt B a)^{-1}U,E_i$。在坐标增量
\[
        |du|+|dv|+|d\theta|/r_{\rm end},
        \qquad r_{\rm end}=B^{-1/2},
\]
下全部旧解分量的一阶导数均有界于 $S$。终段 $r/r_{\rm end}$ 允许差 $S$。平衡联络除以 $\sqrt B$，恰好只用 (4)、$\mathfrak a$ 及有界的显式比值。平衡曲率除以 $B$ 后亦如此，详见远脉冲 §10 的换算，$rY,r\bar Y$ 的尺度正好抵消那里的系数。以 $v$ 参数化，时间向量的平衡标架分量除以 $\sqrt B$ 作变量，则 $Wv/B$ 有下界 $1/S$，条件 (2) 保证其余归一化分量至多 $S$。现在
\[
   \frac{d\theta}{dv}=c\,\frac{du}{dv}
                              + O(S/\sqrt B).
\]
所以按上述坐标增量的速度仍至多 $S$。标架变换及其二次外幂分别除以 $\sqrt B$，按远脉冲 §10 对各自的平行移动方程比较。各右端的旧系数 Lipschitz 界及同点差分别为 $S$ 和 $S A_0$。故两轨在上述增量中的偏差和两归一化变换的偏差均为 $O(S\delta A_0)$，$Wv/B$ 仍有 $1/S$ 下界。

于是平行标架曲率的唯一大差项仍是 (8)，在实收者系中下界为 $B^2 A_0/S$，其余至多 $B^2 S\sqrt\delta A_0$。在 Schmidt 半径 $B^{-1}\delta^{M+2}$ 内，按本节坐标增量及归一化标架量的变化至多 $S\delta^{M+2}$，故在整球保持同一有号分量的下界，角边和上下边的余量均足够。由 [E1 §5](E1.md)，在同一批实收者上得
\[
  J_{\rm old}+J_{\rm new}\ge
       S^{-1} B\delta^{2(M+2)+1} A_0^2 .
\]
这里 $J$ 只用各自光滑有限段的显式势积分。对当前邻域先选 $M$ 后选充分小的 $\epsilon>0$ 使 $\delta=B^{-\epsilon}$ 时右端趋无穷。原 $X$ 的共同连续点矛盾与远脉冲 §1 完全相同。

**尚缺。** 对某条生成线本身的面积或收缩界不能替代整条缩角管的无割和缩放角导输入。本稿允许的末端角导正是 $B^{j/2+o(1)}$，但未从一般延拓证明即使此尺度的界；慢蓝移和无远端发射的情形仍在题内。
