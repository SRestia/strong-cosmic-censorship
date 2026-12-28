# 第九轮 C 席　长零束的横向漂移与真实稳定性

UTC 2026-12-27 10:24:10 收单，10:29:11–11:29:11 主攻，按自然经过时间。承接 [R9 分工](R9-全局审视.md)、席位说明 与 [R1 原题](R1-全局审视.md)。优先否定，重新检验非紧入射能否给出承受全部光滑扰动的真实弱延拓。候选推导按通常研究论文标准，未作首创查核。

先补一处组内衔接。[R8-C §2](R8-C.md) 平直长带的中心线速度与体积比较，和 [R1-A §1.1](R1-A.md) 已有论证重合；后者早已允许任意 $\gamma_{AB}$。上轮另得浸入式极大性、非平坦正交底面的分类及完整角向约束。本轮在其外侧考虑有真正横向力、固定屏幕标签未必全测地的零束。


## 1　候选几何及为什么考虑它

取实际真空区域中一段标记
\[
       g=-2\,du\,dv+|dy|^2+2A_i(u,y)du\,dy^i+
                             (v h(u,y)+H(u,y))du^2 .               \tag{1}
\]
两个屏幕坐标 $y=(y^1,y^2)$。沿一个开端片 $u=0$，$A,h,H$ 光滑到边，不要求解析或任意横截匹配。未来取 $du\le0$。$\partial_v$ 是仿射零场，且其方向在平移下保持，长度归一可以变化。它是 recurrent null line 的局部真空形式之一（只以 (1) 为本稿假设）。若屏幕块原为 $q(u,y)$，同样条件下 $\operatorname{Ric}_{ij}=0$ 先给每个屏幕平坦，依参数取局部平直坐标即可。可以出现 $d_y h\ne0$，亦可有全部横截射流消失但任一内开集无 Killing 的情形，参见 [R5-C §12](R5-C.md) 的相关真空形式。这里不从光滑端片普遍推出 (1)。

试图隔离扰动时，一束在端口有固定小宽度的平行光线可以不从紧早区接收信号，反向滑往无穷远，甚至在初片上以极小宽度折返无穷多次。与常数交叉项的全测地模型不同，现在 $v\,d_y h$ 可以真正推动这些标签的初影转向，且初片上的曲率因大 boost 另有显著变化。这里询问能否仅用该项就将一条保持到端的真空管装入 X。

具体要求 (1) 以保时局部等距给出在
\[
       0<u<u_0,\quad y\in B,\quad v_0<v\le f(u,y),                 \tag{2}
\]
图 $v=f$ 光滑类空，落在实际完备 AF 初片 $\Sigma$ 上；图的投影允许自交，所用重数要求另列。下端的某个固定 $v$ 小区间朝 $u\to0$ 需为真正退出。为免混淆，$h$ 始终只指 (1) 的标量，初片的单位法向、诱导联络与第二基本形式记为 $n,D,K$，取 $K(X,Y)=g(\nabla_Xn,Y)$。图的所有标架计算可在拉回的资料上作，物理半径与紧集按实际投影计。

## 2　运动方向只由一项大力和小误差控制

### 2.1　精确图方程

令 $L=\partial_v,\ X_i=\partial_i+f_iL,\ X_u=\partial_u+f_u L$，
\[
     B_i=f_i-A_i,\quad
     a^2=-2 f_u+f h+H,\qquad N^2=a^2-|B|^2>0,\quad
      e=(X_u+B_i X_i)/N,\quad n=e+NL .
\]
这里 $B$ 亦作分量向量，屏幕盘依上下文识别。令 $T=-X_u/a$，弧长为 $ds=-a\,du$，这是固定 $y$ 中心线的单位速度。$\chi=N/a$，则
\[
        T=-\chi e+(B_i/a)X_i,\qquad d\operatorname{vol}_\Sigma=N\,du\,dy.
\]
$X_i,e$ 为初片正交标架。置 $F_{ij}=(\partial_i A_j-\partial_j A_i)/2$。由 $\nabla L=-(h/2)du\otimes L$，
\[
 \begin{split}
       X\log N&=\tfrac12 h\,du(X)-K(X,e),\\
       D_X e&=\sum_i K(X,X_i)X_i,\\
       D_T X_i&=-K(T,X_i)e-\sum_j (F_{ij}/a)X_j.                    \tag{3}
 \end{split}
\]
另有
\[
 \begin{split}
      \partial_i B_j&=N K(X_i,X_j)-F_{ij},\\
      \partial_u B_i&=\tfrac12 f\partial_i h
                +\tfrac12 h f_i+\tfrac12\partial_i H-\partial_u A_i
                   + F_{ij} B_j+N K(X_u,X_i) .                     \tag{4}
 \end{split}
\]
例如 $\nabla_{X_u}X_i$ 的角分量为 $F_{ij}$，其 $v$ 分量为
$f_{ui}-\frac12 h f_i-\frac12(f\partial_i h+\partial_i H)+A_jF_{ij}$。与 $n$ 收缩即得末式。注意 (3) 对标架只付初片曲率和 $1/a$，即使标签速度中角向分量几乎占满也一样。

曲率还有一个与初值的直接比较，
\[
            |d_yh|\le C N\,|\mathrm{Rm}|_{(n)} .                   \tag{5}
\]
从 $\mathrm{Rm}(X_i,X_u)L=-\frac12(\partial_i h)L$ 用 $e$ 替换 $X_u$ 即得。右侧为初片法向及正交空间标架中的分量范数，在 AF 端由 Gauss、Codazzi 及真空迹受 $C\rho^{-2-\sigma}$ 控制，$\rho$ 是欧氏半径。

### 2.2　角度预算

固定内盘标签。若 $f$ 沿 $u\to0$ 无界，则 $f\to+\infty$，因 $f_u\le C(1+f)$（在下界 $f>v_0$ 后可在括号内加足常数），可乘积分因子使其单调。若有界，则 $\int a^2du<\infty$，中心线有限长。若 $f\to\infty$，则弧长必无穷。确实有限弧长时 (3) 使 $N$ 有正的上下界，$a\ge N$。由 (4) 和 $df/ds=(a^2-fh-H)/(2a)$，$1+|B|+|f|$ 的弧长导数由自身常倍控制，不可能爆破。对有限长分支，如 [R8-C §§4–5](R8-C.md)，中心在初片收束、微分有非退化极限，沿短 $\partial_v$ 仿射线取得内点。这里在有限坐标紧块用光滑联络对微分方程分部或直接用平行移动即可，因为 $u,v$ 方向的速度绝对积分有限。对相邻标签的共同宽度也可直接由近末初片点的小测地流取得。若需推进整个指定 $v$ 段，须先有该段共同的 $u>0$ 小盒，此为下端所用条件。对 (1) 的光滑零面取高斯零坐标归一，R8-C 定理 4.1 给真正内点，故下文只论 $f\to\infty$。

令 $G=d_y h$，以欧氏坐标表示。先假定沿该标签 $G$ 最终为零，或当 $G\ne0$ 时 $G/|G|$ 有一个沿 $u$ 的有界变差延续。特别，这容纳每一个有非零有限阶横截射流的 $G$。定义单位向量
\[
                 Z=(N,B_1,B_2,1)/a_*,\qquad a_*=\sqrt{1+a^2}.
\]
则在固定起点后的任意有限段有
\[
             \operatorname{Var} Z\le C+C\int\chi|K|\,ds.             \tag{6}
\]
最后一分量用来容许 $a$ 任意小。由 (3)、(4)，
\[
     \dot Z=\lambda(I-Z\otimes Z)W+E,\qquad
    \lambda=\frac{f|G|}{2a a_*},\quad W=(0,-G/|G|,0),\quad
    |E|\le C(\chi|K|+1/a).
\]
这里点表示 $s$ 导数，取 $f$ 最终为正即 $\lambda\ge0$。角距 $\alpha=\arccos(Z\cdot W)$ 由于第一项而以 $\lambda\sin\alpha$ 的速率下降，其余变化至多 $|E|\,ds+|dW|$。积分后一次主项的总变差 $\int\lambda\sin\alpha\,ds$ 至多 $\pi+\operatorname{Var}W+\int |E|ds$。而 $\int ds/a=\int|du|$ 有限，故 (6) 成立。对 $W$ 的跳跃和奇异变化可直接用球面距离的三角不等式计入总变差。



## 3　反复远行也不能补出长度

**命题 3.1。** 沿满足 §2.2 角条件的一条线，若在实际初片每个紧集内都有
\[
                         \int_{\rm compact}\chi\,ds<\infty,          \tag{7}
\]
则当 $f\to\infty$ 时，该线必困在某个紧集。特别，令 (2) 的初片投影重数局部可积，则 (7) 对几乎每个标签成立。证明不假定射线在 AF 坐标里最终沿固定方向行走。

### 3.1　凸函数的收支

任选 $0<\epsilon<\sigma$。在每个 AF 端用有界向量场 $Y=b(\rho)\partial_\rho$，$b$ 在 $\rho\le R$ 为零，平滑单调，$\rho\ge2R$ 取 $1-(R/\rho)^\epsilon$。可将 $1-(R/\rho)^\epsilon$ 乘固定尺度的非降截断得到。对充分大 $R$，在 $\rho\ge R$，$h_\Sigma$ 表示初片度量，有
\[
           h_\Sigma(D_TY,T)\gtrsim
                    b'(\rho)\dot\rho^2+
                (b/\rho)|T_{\rm ang}|_{\rm eucl}^2 ,
\]
因为 $O(\rho^{-\sigma})b'$ 的径向交项可用两项吸收，或者更直接把 $\partial_\rho$ 换成 $D\rho$，此时径向项恰为 $b'\dot\rho^2$，余项只有 $O(b\rho^{-1-\sigma})$，且 $b'\gtrsim b R^\epsilon\rho^{-1-\epsilon}$。下文采用后者。于是整个初片上非负，在 $\rho\ge2R$ 还有一致下界 $cR^\epsilon\rho^{-1-\epsilon}$。

令 $V=(a/a_*)T$。由 (3) 和 (6) 的分量式，
\[
            |D_T V|\le |\dot Z|+C |K|+ C/a .
\]
对 $\langle Y,V\rangle$ 分部。边值有界，且
$\int(1-a/a_*)\,ds\le\int ds/a<\infty$，因此
\[
     \int_{\rho\ge2R} c R^\epsilon \rho^{-1-\epsilon}\,ds
        \le C_R+C\int\chi|K|\,ds
                       +C\int_{\rho>R} b(\rho)|K|\,ds .              \tag{8}
\]
这里最后一项中 $R<\rho<2R$ 处可能反复停留，不能由 (7) 直接控制。将分部左侧在该过渡带的非负项中也保留
$c b R^\epsilon\rho^{-1-\epsilon}$，则由于 $|K|\lesssim \rho^{-1-\sigma}$，正好吸收最后一项。在倒数第二项中，$\rho\le2R$ 由 (7) 给出有限常数，其余也由同样的衰减吸收。所有估计先在有限弧段上做，得
\[
       \int_{\rho\ge2R}\rho^{-1-\epsilon}\,ds<\infty,\qquad
              \int\chi |K|\,ds+\operatorname{Var}Z<\infty .         \tag{9}
\]
若中心线无界，一旦充分远出发就不能再回到指定紧集，否则反复穿过某个固定大环，每次都有一致正的左式代价。故线最终逃向一个 AF 端，且 $\int |K|ds<\infty$ 在全线上成立。

### 3.2　用实际曲率而非预置的漂移率排除逃逸

若逃逸，则在该 AF 端，$V$ 的坐标分量有有限总变差，因为 $|D_T V|$ 可积，联络误差为 $O(\rho^{-1-\sigma})$。$|V|$ 的极限必为一，由 $\int(1-a/a_*)ds<\infty$ 即知。因 $T$ 与 $V$ 的差可积，故 $\rho(s)\sim s$。由 (3) 又有 $N$ 的正上下界，于是 (5) 给 $|G|\lesssim(1+s)^{-2-\sigma}$。由 (3)、(4)
\[
 \left|\frac{d}{ds}(a_*^2)\right|
       \le C f|G| + C a_*^2 (1/a+|K|),
        \qquad \dot f\le C(a_*+f/a) .
\]
记 $M(s)=\max_{t\le s}a_*(t)$，起点取在 $f>1$ 后。第二式得 $f(s)\le C(1+s)M(s)$。代回第一式，右边可用 $M^2(s)$ 乘 $(1+s)^{-1-\sigma}+1/a+|K|$ 的常倍控制，这个系数可积。积分后取上确界，Gronwall 给 $a_*$ 有界。与 $ds=a|du|$ 的无穷长矛盾。故命题成立。

### 3.3　困紧情况下实际还需何种转向

若 (7) 成立，困紧后 $\int N|du|=\int\chi\,ds<\infty$。设 $t=u_0-u$，以 $t$ 沿中心向未来端参数增加，记
\[
             P(t)=1+\int_{t_0}^{t} f\,|G|\,dt .
\]
注意中心线是初片中的空间曲线，此处的“向未来端”仅指对应 $u$ 的次序。由 (3)、(4)
\[
    \left|\frac{d}{dt}(N,B)
             -(0,-fG/2)\right|\le C(1+a)(1+N|K|).
\]
括号中线性系数有有限积分，故 $a_*\lesssim P$。若 $P$ 有界则线长有限。否则 $P\to\infty$，余项积分相对于 $P$ 为 $o(1)$，因可自任意足够晚层把系数积分压小。于是 $G/|G|$ 的极限记作 $\omega$ 时，
\[
          B/P\longrightarrow-\omega/2,\qquad N/P\longrightarrow0,
                          \qquad a/P\longrightarrow1/2 .            \tag{10}
\]
若 $G$ 最终恒零，已由 $P$ 有界排除。其余情形留下一个很强的几何要求：长线几乎切向滑过每一张固定标签盘，且运动方向在屏幕标架中有极限。这里尚未从该要求本身断言不能存在。


## 4　若存在有限阶横向力，真空和初片光滑性把它压到一个临界序列

### 4.1　先看一条线的精确率

设 (7) 成立，$f\to\infty$，该标签处有
\[
            G(u)=g_0 u^m\omega+O(u^{m+1}),\qquad
               m\ge0,\quad g_0>0,\quad |\omega|=1.                 \tag{11}
\]
则 §3 已给出困紧及 (10)。置
\[
      \alpha=m+2,\quad\beta=2m+3,\qquad
      p_*=\frac{8\alpha\beta}{g_0},\quad
      F_*=\frac{8\alpha^2\beta}{g_0^2}.
\]
有
\[
      P\sim p_*u^{-\alpha},\qquad
      B=-(p_*/2+o(1))u^{-\alpha}\omega+o(u^{-\alpha}),\qquad
                           f\sim F_* u^{-\beta}.                   \tag{12}
\]
为证之，将 $f$ 乘 $\exp(-\frac12\int_0^u h\,du)$ 记为 $\widetilde f$，则
\[
  -\partial_u P=(g_0+o(1))u^m\widetilde f,\qquad
  -\partial_u\widetilde f=(1/8+o(1))P^2 .
\]
前式用 $P$ 的定义，后式用 $a/P\to1/2$。以 $x=-\log u$，$X=u^\alpha P,\ Y=u^\beta\widetilde f$，
\[
  X_x=-\alpha X+(g_0+o(1))Y,\qquad
  Y_x=-\beta Y+(1/8+o(1))X^2.                                     \tag{13}
\]

给出收束细节。全程正解 $X,Y$ 必有界。否则若某分量任意大，由其至多指数下降和两式的正耦合，一单位时间后两者都可任意大。用固定下系数的合作系统比较即可有限时间爆破。具体在起点后长度一内乘去线性衰减，两导数分别下界于另一分量的常倍及第一分量平方的常倍。对应等式给出初值足够大时一单位内爆破，由 $z''=c z^2$ 积分即知。另不能有一列趋向 $(0,0)$，否则对 $\lambda>0$ 足够大，充分小时 $X+\lambda Y$ 以任意预定小于 $\min(\alpha,\beta)$ 的指数衰减。取指数大于 $\beta/2$（$\alpha>\beta/2$），第二式得 $Y=O(e^{-\beta x})$，与 $f\to\infty$ 冲突。

因此任何向晚时刻平移的序列有极限子列，是极限自治系统的有界整线，离开原点。由第一式消去 $Y$，
\[
       X''+(\alpha+\beta)X'+\alpha\beta X-\frac{g_0}{8}X^2=0 .
\]
对应机械能导数为 $-(\alpha+\beta)(X')^2$。两端的极限集均只能是非零平衡点，因为在极限整线上能量不变，且原点已排除。两个极限能相等，故这条整线恒定。平衡点正是 $(p_*,F_*)$。于是 (12) 成立。还得到
\[
             s\sim\frac{p_*}{2(m+1)}u^{-m-1},
            \qquad \int_0 N\,du<\infty,\qquad
            \int^\infty\frac{|G|}{N}\,ds=\infty .                  \tag{14}
\]
最后一项用 $|G|a\asymp u^{-2}$ 和 Cauchy 不等式。故即便实际曲率点态很小，实际初片上的一个确定方向曲率分量的弧长积分仍强制发散。

### 4.2　最危险的曲率分量和唯一允许的二阶角射流

记 $W_i=\partial_i+A_i L,\ M=\partial_u+(vh+H)L/2$，则 $X_i=W_i+B_iL$，$M'=M+B_iW_i+|B|^2 L/2=N(n+e)/2$。记
$\mathcal R(a,b,c,d)=g(R(a,b)d,c)$。直接代联络并用真空 $ui$ 方程
\[
               \partial_j F_{ij}=\partial_i h/2
\]
有
\[
 \mathcal R(M',X_i,M',X_j)
       =-\frac12 f\,\partial_i\partial_j h
          -(B_iG_j+B_jG_i-\delta_{ij}B\cdot G)+O(1).                \tag{15}
\]
为核对符号，$\mathcal R(M,W_i,M,L)=-G_i/2$，
$\mathcal R(M,W_i,W_k,W_j)=-\partial_i F_{jk}$；$\mathcal R(M,W_i,M,W_j)$ 含 $v$ 的唯一项为 $-v h_{ij}/2$。其余横向全角项或含 $L$ 但少两个 $M$ 的项为零。展开上述零旋转给 (15)。左边由初片的实际正交标架控制，至多为 $C N^2$。由 (14) 有一列 $u\downarrow0$ 使 $u N\to0$。乘 (15) 以 $u^2$，(11)、(12) 及 $h$ 的光滑性强迫
\[
   d_y^2 h
     = \frac{g_0^2}{m+2}\,
           (2\omega\otimes\omega-I)u^{2m+1}+O(u^{2m+2}).             \tag{16}
\]
低于 $2m+1$ 的各阶都须消失，否则单沿所取子列 $u^2 f h_{ij}$ 便发散。该次系数代 $p_*,F_*$ 即得。

**第一项排除。** 若在某开标签盘上只有有限阶力，且不符合 (16)，则在 (2) 初片重数局部可积时，不可能整盘保有真退出。举例，若 $h$ 在屏幕上仿射而有任一非零有限阶横向力，或者首项的高次调和形在最低阶就已出现，均受排除。确实在使 $G$ 首个非平凡系数处处非零的开盘，(7) 几乎处处成立。由 (16) 和连续性，该首项必须为角向常向量，$g_0,\omega$ 与盘中位置无关，直至 $2m$ 阶的各系数也都是仿射；$2m+1$ 阶的 Hessian 必是所列常量。迹为零本来就由真空给出，故强制的常量尚不能与真空直接矛盾。

该步解释了为什么只看 (1) 中 $v h$ 大小会错过问题。中心线以 $u^{-m-1}$ 的长度作越来越快的角移动，若不抵消，将在实际初片上看见约 $1/(uN)^2$ 的曲率亏损。二阶角项恰好有一个可以抵消它的首系数。


## 5　重启后补攻。实际一阶曲率界与三阶射流

按 席位说明末段 在原稿接续。UTC 11:06:26 接到恢复单，沿用负责人实际暂停 11:00:53–11:05:16、R9 至 11:33:34 的自然时间口径，不回算旧记录。以下保留 (1)–(16) 的记号。在单条满足 (7)、(11) 的困紧真退出线上研究 (16) 剩下的临界层。

这里有一项有用区别。沿实际初片的法向屏幕速度为 $e$，不是固定标签的 $X_u$。记
\[
        D=\partial_u+B\cdot\partial_y,\quad
        g=g_0,\quad b=p_*/2,\quad d=g^2/\alpha,\quad
        J=2\omega\otimes\omega-I .
\]
这里 $g$ 暂作正数。于是 $e=D/N$，而 (3)、(4) 给出
\[
 \begin{split}
 D\log N &= h/2-NK(e,e),\\
 Df &= (|B|^2-N^2+fh+H)/2+B\cdot A,\\
 DB &= f G/2+O(1+|B|+N^2).                                         \tag{17}
 \end{split}
\]
第三式中两个可能达到 $aN$ 的项正好合为 $N^2 K(e,X_i)$。这在取三阶射流时是关键。

### 5.1　一个不含未知 lapse 的曲率比

$\ell=n-e=NL$ 是初片法向归一的回归零线。令 $c$ 为 $\mathcal R(X_i,e,\cdot,\cdot)$ 作用于 $\ell$ 时在这条线上的倍数的欧氏模乘二，亦即 $c=|G|/N$，由 (5) 前的恒等式。沿 $e$，(3) 给 $D_e e$ 有界。角向标架在这项求模时只用它们张开的平面，因此 $|e c|\le C$。更具体地即对由 $\mathrm{Rm},n,e$ 定义的向量取模，不要求某个所选角向正交基的转速有界。令
\[
  \mathcal J=\frac{e\log c-K(e,e)}{c}
       =\frac{\partial_u\log|G|+ B\cdot d_y\log|G|-h/2}{|G|}.
\]
由 (12)、(16)
\[
       \mathcal J=\frac{m-4\beta+o(1)}{g}\,u^{-m-1},\qquad
       N^2\gtrsim u^{m-1}.                                        \tag{18}
\]
的确 $B\cdot d_y\log|G|=-(bd/g+o(1))/u$，$bd/g=4\beta$。又 $c^2\mathcal J=e c-K(e,e)c$ 有界，立即得到第二式。特别 $m=0$ 时实际初片的 $N$ 至少按 $u^{-1/2}$ 发散，尽管其 $u$ 积分还必须有限。

$\mathcal J$ 是实际标架 $(n,e)$ 上的一项一阶曲率比，连 $\partial_e e$ 也由实际 $K,e$ 决定。故在具有同一 $e$ 的重合像点上，它不随标记改变。在同一有限阶临界盘内，若两列满足上述渐近式，$u,\widetilde u\to0$，并逐对具有相同的实际像和 $e$，则 $u/\widetilde u\to1$。这里只作逐列断言，未要求 (12) 的余项对变标签一致。

### 5.2　三阶射流的强制等式

写 (15) 为精确式
\[
 P=-f\,d_y^2 h/2-S(B,G)+Q,\qquad
     S(v,w)=v\otimes w+w\otimes v-(v\cdot w)I .
\]
$Q$ 是只由 (1) 在 $v=0$ 的系数及其导数给出的光滑张量，与初片图无关。用 $M'=N(n+e)/2$，在初片上有
\[
                         |DP|\lesssim N^3+N^2 .                     \tag{19}
\]
这是因为 $D\log N=O(1+N)$，而实际单位标架沿 $D$ 的联络系数至多 $O(1+N)$。对 $X_i$，其屏幕部分来自 $F_{ij}$，法向部分由 (3) 和初片 $K$ 控制。特别这里没有付 $|B|$ 的代价。

沿任一 $uN\to0$ 子列，必有
\[
         u^3 B\cdot\big(d_y Q-\tfrac12 f\,d_y^3 h\big)
                      \longrightarrow 24\alpha\beta^2 J .          \tag{20}
\]
点乘指收缩角导数的一个指标。证明只需在 (19) 中保留可能主项。由 (17)
\[
 u^{2\alpha} Df\to b^2/2,\qquad
 u^{m+3}DB\to F_*g\omega/2,\qquad
 u^{1-m}DG\to (mg-bd)\omega .
\]
故 $u^3 DP$ 中除 (20) 左边外的总系数为
\[
 \left(-b^2d/4-\tfrac12 F_*(2m+1)d-\tfrac12 F_*g^2
                                  +b(mg-bd)\right)J
                  =-24\alpha\beta^2J .
\]
由 (19) $u^3 DP\to0$，证毕。

真空给屏幕调和性 $\Delta_y h=0$。二维全对称三阶无迹张量 $T$ 对任一单位向量 $w$ 满足 $|T(w,\cdot,\cdot)|=|T|/\sqrt2$，可在以 $w$ 为首向量的正交基内直接核算。因此由 (20) 和 $d_yQ=O(1)$
\[
           d_y^3 h=O\big(u^{\min(2m+3,3m+2)}\big).                  \tag{21}
\]
先沿子列取界，再用端上光滑性把所有更低阶系数置零。若 $d_yQ=O(u^m)$，则还得到
\[
   d_y^3 h=O(u^{3m+2}),\qquad
   d_y^3 h(\omega,\cdot,\cdot)=
       \frac{3g^3}{2\alpha^2}J u^{3m+2}+O(u^{3m+3}).                \tag{22}
\]
其系数为 $48\alpha\beta^2/(F_* b)$。特别 $m=0$ 无任何附加条件，$h$ 必须有真正的三次角项。仿射项后只补 (16) 的那个调和二次项不行。若 $m=1$，还需计入 $d_yQ|_{u=0}$，不能沿用无源的 (22)。

故 $m=0$ 时在 $G|_{u=0}$ 非零的一个盘上，若 $h$ 至少到 $u^2$ 阶都是角向至多二次，重数局部可积的 (2) 不能产生真退出。这个结论已允许 $H,A$ 全部光滑自由度。更一般地，(20)–(21) 给出与 $Q$ 一起核查的必要条件。


### 5.3　二阶实际曲率排除更多倾角

仍假定 $d_yQ=O(u^m)$，包括无条件的 $m=0$。在 (18) 上还可加强为
\[
             N^3\gtrsim u^{m-2}.                                   \tag{23}
\]
以下推导特意保留旋转项与 $D h$。将 $G/N$ 看作屏幕向量 $W$，用实际 $X_i$ 表分量，$\mathfrak D$ 表屏幕投影联络沿 $D$ 的导数，故 $\mathfrak D=D+\Omega$，$\Omega$ 反对称、一致有界。$W$ 来自实际曲率、$n,e$ 的收缩，沿 $e$ 的一、二阶屏幕协变导数均有界。因为 $D_e e$ 是 $K(e,\cdot)$ 的屏幕投影，沿 $e$ 再微分仍有界，且空间紧集上曲率与所有有限阶导数有界。于是
\[
           |\mathfrak D^2 W-(D\log N)\mathfrak D W|\le C N^2.
\]
对 $G/|G|$ 点乘，乘以 $N$，展开 $W=G/N$。$(D\Omega)G$ 在点乘时恰为零，得到
\[
 \left| \frac{G}{|G|}\cdot
    \big(D^2G-3R\,DG+(2R^2-DR)G\big)\right|
 \le C\big(N^3+|DG|+(1+|R|)|G|\big),\qquad R=D\log N .              \tag{24}
\]
这里 $D^2G$ 指沿实际图的两次导数，含 $(DB)\cdot d_y G$。

沿任一 $uN\to0$ 子列，$uR\to0$，但 $u^2 DR$ 不趋零。由 (17)，$u^2 DR\to-bg/2$，因为 $Dh=h_u+B\cdot G$，且 $D(NK(e,e))=O(N+N^2)$。由 (16)、(17)、(22)，
\[
 \begin{split}
 u^{2-m}D^2G
     &\to \left(m(m-1)g-2b(2m+1)d
           +b^2\frac{3g^3}{2\alpha^2}+\frac12 F_* g d\right)\omega,\\
 u^{2-m}(D^2 G-3R\,DG+(2R^2-DR)G)
     &\to g(77m^2+265m+228)\omega .
 \end{split}
\]
第二式系数严格正。若 (23) 失败，取一列 $N^3=o(u^{m-2})$，必有 $uN\to0$，(24) 乘 $u^{2-m}$ 后便矛盾。故在最先遇到的 $m=0$ 情形，实际趋向必须至少为 $N\gtrsim u^{-2/3}$。这一条仍允许 $N\sim1/(u|\log u|^2)$，不能用有限次求导直接判为体积矛盾。

### 5.4　沿滑动方向的标量变化

在同一假设下，沿 $uN\to0$ 的任一子列还有
\[
      X_\omega \mathcal J\longrightarrow \frac{7m+12}{2\alpha},
      \qquad X_\omega=\omega_i X_i .                                \tag{25}
\]
直接对 (18) 前的精确公式作角导数。写 $r=\log|G|$，则
\[
 \partial_\omega r\sim(g/\alpha)u^{m+1},\quad
 \partial_u\partial_\omega r\sim(m+1)(g/\alpha)u^m,\quad
 \partial_\omega^2r\sim(g^2/(2\alpha^2))u^{2m+2}.
\]
全部角 Hessian 为 $O(u^{2m+2})$，而 $\partial_\omega B=O(1+N)$。故极限为
\[
  \frac{m+1}{\alpha}-\frac{bg}{2\alpha^2}-\frac12
                                      -\frac{m-4\beta}{\alpha},
\]
即 (25)。相对于紧初片上的某个固定光滑有界函数，这一式不会成立；$\mathcal J$ 本身是含 $1/c$ 的曲率比，(18) 已显示它可以无界。不能在无先验回返控制下用有界函数的积分性质。

## 6　精确补偿横向漂移会装入紧区吗

### 6.1　局部一参数等距与初片相容时的排除

考虑最直接的实现。沿 $\omega$ 漂移时对 $u$ 作小改动，试将这条带在压缩后绕入紧区。设在初片图附近有局部一参数等距，生成场为
\[
   Y=q(u)\partial_u+\omega_i\partial_{y_i}
                       +(C(u,y)-q'(u)v)\partial_v,\qquad
                        q(0)=q'(0)=0.                               \tag{26}
\]
假定初片图被该场保持。在一条上述临界线上，若
\[
       \int_0 |B-(B\cdot\omega)\omega|\,du<\infty,                  \tag{27}
\]
则这个实现不可能。只需 (11)、(12)、(7)，不依赖 §5 的额外角导数条件。(27) 容许非零横漂。例如当下述图和标记关于 $\omega$ 轴有反射对称且标签位于其固定轴上时，此项为零。这里说的是取了额外几何条件的一种候选。

由 $\mathscr L_Y g$ 的 $uu$ 分量中 $v$ 的系数
\[
       2q''+h q'+q h_u + \partial_\omega h=0,\qquad
       q=-\frac{g}{2\alpha(m+1)}u^\alpha+O(u^{\alpha+1}).
\]
图内 $|du|_{h_\Sigma}=1/N$，$Y$ 保持诱导度量，故 $Y\log N=-q'$。记 $B_\parallel=B\cdot\omega$。由 (17) 和 $\partial_i\log N=-K(X_i,e)$，
\[
 (1-qB_\parallel)\partial_u\log N
                 = B_\parallel q'+O(1+N+|B-B_\parallel\omega|).
\]
而 $qB_\parallel\to k=2\beta/(m+1)>1$，$u B_\parallel q'\to\alpha k$。余项可积。固定标签积分即得
\[
             \frac{\log N}{\log(1/u)}
                    \longrightarrow\frac{\alpha k}{k-1}>\alpha,
\]
已与 $N\le a\sim b u^{-\alpha}$ 相悖，更与 $\int Ndu<\infty$ 相悖。其余分量的 Killing 方程无须另解。

### 6.2　为什么临界系数本身未导出矛盾

(26) 在 $uu$ 项要求的主系数其实能复制 (16)。例如取
\[
 \partial_\omega=\partial_{y_1},\quad z=y_1+i y_2,\qquad
 q(u)=-c_0 u^\alpha,\quad
 h(u,y)=\operatorname{Re}
        \frac{2c_0\alpha(\alpha-1) u^{\alpha-2}z}
                 {1-c_0(\alpha-1)u^{\alpha-1}z}
 \quad (c_0>0).
\]
这是光滑到边的调和函数。直接代入可核 $2q''+h q'+q h_u+\partial_1 h=0$。在零标签，$g=2c_0\alpha(\alpha-1)$，于是二次、三次射流恰给 (16)、(22)。这只是该项方程的检验，没有要求 $A,H$ 的其余真空方程和图的适配。因而只看有限阶调和性会留下一个很自然的递推；在精确对称且一维漂移的实现中，真正发生矛盾的是实际初片法向标度。



### 6.3　当 $m=0$，可用端上两项系数替代 (27)

继续假定 (26) 与初片相容，取正交坐标使 $\omega=(1,0)$。现在去掉 (27)。在该线上若
\[
             \partial_u\partial_2 h(0,y)=0,\qquad
                                      F_{12}(0,y)=0,                \tag{28}
\]
则仍不可能有上述临界退出。这里 $F_{12}$ 用 (3) 的约定。证明中不得先将 $N$ 的积分有界替换成 $uN\to0$，先控制可能的尖峰。

写 $P=B_2$，$k=6$，$p=2k/(k-1)>2$。$Y$ 保持图，且在图上 $Y=q\partial_u+\partial_1$。图内 $h_\Sigma= N^2du^2+|dy-Bdu|^2$，对混合分量用 Killing 方程得
\[
       Y P=-q'P .
\]
因此
\[
        DP=(1-qB_1)\partial_u P-B_1q' P+P\partial_2P .
\]
由 (17) 前的精确计算，$DB_2=fG_2/2+h B_2/2+2F_{2j}B_j+O(1+N^2)$，其中 $O(1)$ 包括光滑 $A,H$ 贡献。事实上将 (4) 中的两式相加即得。$G_2=O(u)$，(28) 下 $G_2=O(u^2)$。由 $|\partial_2P|\lesssim N+1$ 及 §6.1，推出
\[
 \begin{split}
    \partial_u P+\left((p+o(1))/u+O(1+N)\right)P
                               &=E(u)+O(N^2),\\
           |\partial_u\log N|&\lesssim u^{-1}+|P|+N ,
 \end{split}                                                        \tag{29}
\]
其中 $E=O(u^{-2})$，在 (28) 下改善为 $O(u^{-1})$。

先只用较弱的 $E$ 界。由 (10)、(12)，
\[
            Z(U)=\sup_{0<u\le U}u^2(N+|P|)\longrightarrow0 .
\]
固定 $2<p_0<p$。在 (29) 第一式用积分因子从零起积分，核由 $C(t/u)^{p_0}$ 控制，因为 $\int Ndu$ 有限。齐次边项由 $P=o(u^{-2})$ 消失。所以
\[
       u^2|P(u)|\lesssim u+ Z(U)\int_0^U N(t)\,dt,\qquad 0<u\le U .
\]
若沿一列 $Z(U)/U\to\infty$，可在 $0<u\le U$ 找到 $u^2 N(u)\ge Z(U)/2$。取其左侧长 $u^2/Z(U)=o(u)$ 的区间，由 $Z$ 的定义和 (29) 第二式，$\log N$ 振幅一致有界。故该区间上 $\int N\,du$ 有一致正下界，矛盾。于是 $Z(U)=O(U)$，即 $N+|P|=O(u^{-1})$。回到 (29) 第二式得 $\partial_u\log N=O(u^{-1})$。再用 $\int Ndu<\infty$ 排除相对宽度固定的尖峰，遂有 $uN\to0$。

在 (28) 下，(29) 第一式的右边现在是 $o(u^{-2})$，故同一积分给 $P=o(u^{-1})$。这虽尚未推出 (27)，但足以在 §6.1 末式得到 $u\partial_u\log N\to-p$，矛盾不变。证毕。

故要利用一参数漂移临界机制且不在初片出现无穷体积，甚至允许二阶倾角漂移时，也需在与滑动正交的方向保留确实的源。反过来，(29) 仅有 $O(u^{-2})$ 源时，$P$ 可以有 $1/u$ 主项；这里没有把它删掉。



### 6.4　真空恰好消去余下的源

再核 (26) 的 $ui$ 方程后，§6.3 的 (28) **可以完全去掉**。事实上，该方程为
\[
          q\partial_u A_i+\partial_1 A_i+q'A_i=\partial_i C .
\]
取屏幕旋度，记 $F=F_{12}$，得到
\[
                 \partial_1 F+q F_u+q' F=0 .
\]
又真空给 $\partial_1 F=-G_2/2$。于是 $G_2=2(q F_u+q' F)$，当 $m=0$ 有 $G_2=-g u F(0,y)+O(u^2)$。在 (29) 的来源中
\[
 \lim_{u\to0} u^2(fG_2/2+2F_{21}B_1)
              =(-F_*g/2+2b)F(0,y)=0 ,
\]
因为 $F_*g/2=2b$。因此 $E=o(u^{-2})$ 已无条件成立。同样先按粗界除去 $N$ 尖峰，再按小 $o$ 界得 $P=o(u^{-1})$，§6.3 末段矛盾成立。

**结论。** 对 (1)、(2) 满足 (26) 保图且初片投影重数局部可积的局部实现，只要沿某个开盘 $G(0,y)\ne0$ 且 (26) 的屏幕平移沿其单位方向，整盘真退出不可能。这里不需要正交漂移控制，也不预设任何关于初片 $N$ 的点态界。该论证使用的是保持实际初片的一参数等距；只有一次离散回返还不允许使用它。


### 本轮停点

UTC 11:33:21 后写本停点，按负责人 11:33:34 转轮口径，在原席暂停后的本段自 11:06:26 约 27 分钟。§§5–6 新得有限阶三阶射流、实际倾角下界和一参数候选的排除。最直接的下一步是把 §6.4 用到 $m>0$，注意此时 $F_*g/2=\alpha b$ 与 $q'$ 含 $1/(m+1)$，表面系数未必仍消掉；更重要的是一般离散漂移与无对称管。仍缺能承受全 X 扰动的真实反例，也未普遍排除这类出口。不据特殊结构断言原题泛型性。按派单在此停笔待续。
