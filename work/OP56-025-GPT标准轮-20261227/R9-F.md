# F 第九轮　从真实时距和相流寻找回返的能量输入

10:24:23 UTC 接单，读 R9 分工、席位说明末段以及 [R8-L §§6–9](R8-L.md)、[R3-L §8](R3-L.md) 的交点。以下仍以原光滑真空发展和一般未来延拓图为背景，先不引入任何方向散度的附加控制。原图 $t=f(x)$，$w=f(x)-t$，$\partial_t$ 一致未来类时，$dt$ 类时。$P_x$ 是发展内以趋顶竖线为代表的时序过去集，$T_P(o)=\sup_{q\in P}d_M(o,q)$。

## 1　先从一个真实标量取得临界指数

假定 $P$ 是一个固定终端过去集，在内盘 $E=\{x:P_x=P\}$ 有正测度，并在某个 $o_*\in P$ 有 $T_P(o_*)<\infty$。取 $O=I^+(o_*)\cap P$。用 [R3-F 引理 3](R3-F.md) 的可微源，选 $o\in O$。写
$$
          h=T_P(o),\quad T(q)=d_M(o,q),\quad e=T_t .
$$
在 $I^+(o)$ 中 $T$ 局部 Lipschitz，几乎处处有单位陡峭性 $-g^{-1}[dT,dT]=1$。在 $E$ 上真实顶值是常数 $h$。至多删去一零测源集，$T_P$ 局部可作半凸，$o$ 有二次上支撑；对于 $q\in P$ 且 $0<h-T(q)<s_0$，全部极大类时段的初单位速度满足
$$
                         |V-V_P(o)|\le C\sqrt{h-T(q)} .
\tag{1}
$$
该处的二次上支撑只在源端使用。

**命题 1。** 对几乎每个这样的 $o$ 和 $E$ 中几乎每根竖线，有
$$
             \int_0^\delta e(f(x)-w,x)^{5/3}\,dw=\infty
\tag{2}
$$
对每个充分小的正 $\delta$ 均成立。只需图度量连续、非退化。更定量地，令 $u(s,x)$ 为 $T(f-u,x)=h-s$ 的解。在已有统一起始余量的任一底集 $F\subset E$ 上
$$
             \int_F u(s,x)\,dx\le C s^{5/2},\qquad
             |\{x\in F:u(s,x)>A s^{5/2}\}|\le C/A .
\tag{3}
$$
所谓统一余量是某固定正深度 $\delta$ 的点在 $I^+(o)$ 且 $T\le h-s_0'$，$s_0'>0$ 可依 $F$。可数分片即覆盖 $E$。

证明。从 $o$ 用四维类时极坐标，首割以前 $J\le T^3$。由 (1) 在 $T=h-r$ 允许的初单位速度只占 $O(r^{3/2})$ 的双曲体积。故
$$
         {\rm Vol}_g\{q\in P: h-s<T(q)<h\}\le C s^{5/2}.
\tag{4}
$$
这是 R3-L (24) 证明中已有的体积估计。竖线 $0<w<u(s,x)$ 全在这个集合内，图坐标体积与真实体积相当，故 (3)。任一正测子集 $F'$ 上沿竖线 Hölder 给
$$
 \int_{F'}\int_{u(s/2)}^{u(s)} e^p\,dw\,dx
       \ge \frac{(s|F'|/2)^p}{(\int_{F'} u(s)\,dx)^{p-1}}
       \gtrsim_{F'} s^{(5-3p)/2}.
\tag{5}
$$
在 $p=5/3$ 二进和发散。若 (2) 有正测例外，先把逐线有限积分按上界分片，再与统一余量片相交，和 (5) 矛盾。证毕。

这里 $e$ 是真实全局时距的末速，不是后来对坐标量作的重标。这个结论不能凭空推出 $e^2$ 可积，反而是任何相应构造必须支付的下界。

## 2　来自紧初相中任意小开块的实际第一能量

仍在 §1 的情形。取一张固定光滑 Cauchy 面 $\Sigma$ 在所用小源块以前，取质量一未来单位切向壳。以 $K$ 表示 $\Sigma$ 上一个相对紧开相块。设有一个紧正四维测度源集 $A\subset O$，对其上每个 $o$，(1) 可用且 $V_P(o)$ 的测地线向过去到 $\Sigma$ 时初相在 $K$ 内。$A$ 可缩小成正测度的紧集，使 (1)、$h(o)$ 正下界和有限上界一致，$h$ 在 $A$ 连续，所述初相留在 $K$ 内的共同紧集。由可数覆盖和 Lusin 即可。特别，对几乎每个好源的初相，任一开邻域都可这样用，因推前测度的支集有满测度。

取质量一 Vlasov 方程在给定真空背景上的光滑非负紧支初值 $F_\Sigma$，支在 $K$，在该紧集邻域至少一。令 $F$ 为真实无碰撞输运解，$d\pi_q$ 为未来单位双曲面体积。记
$$
    B_p(q)=\int F(q,v)(-g(v,\partial_t))^p\,d\pi_q(v),\qquad
    \mathcal E=B_2 .
$$
$\mathcal E$ 是该探针的应力张量在 $\partial_t,\partial_t$ 上的值。

**定理 2。** 在 $E$ 中几乎每根竖线的任意末段上有
$$
       \int B_{5/3}\,dw=\infty,\qquad
            \int\mathcal E^{5/6}\,dw=\infty .
\tag{6}
$$
这里可用一组任意小初相开块构造的探针，不要求 $P$ 在 $\Sigma$ 上的整个初影紧。不要求从紧相送出的探针只有第一次经过被观测。

证明。对固定 $x\in E$，$T_o(q)=d_M(o,q)$ 沿竖线单调趋于 $h(o)$，在 $A$ 上一致。因为每个内点的时距对 $o$ 连续，且 $h|_A$ 连续，可用 Dini。于是可把 $E$ 分成可数片，每片上存在统一固定正深度，使再往上对每个 $o\in A$ 的极大段均满足 (1)，且其在 $\Sigma$ 上的初相属于 $F_\Sigma\ge1$ 的区域。也可保证在该正深度 $h(o)-T_o$ 有统一正下界，逐 $x$ 先用紧性，后按下界分片。各片用 $A$ 的可数稠密子集即可作可测检验。

固定一片 $E'$。对每个所用的内点 $q$，用 $q$ 的**过去**单位类时极坐标向源端换元，至首割前 $J_q(\tau,v)\le\tau^3$。所有源的时距有共同上界，几乎处处的 $o$ 对应唯一割前段，故
$$
           \int_A |\partial_t T_o(q)|^p\,do\le C B_p(q).
\tag{7}
$$
$do$ 为物理体积，$q$ 的导数可在割前计算。真实极段越过 $\Sigma$ 时均在已选相块，故上式的常数不计经过次数。由 (2)、Fubini 得 (6) 第一式。第二式可由
$$
        \int_A |\partial_t T_o(q)|^{5/3}do
           \le |A|^{1/6}\left(\int_A |\partial_t T_o(q)|^2do\right)^{5/6}
           \le C'\mathcal E(q)^{5/6}
$$
和同一 Fubini 论证。这里未假定 $B_0$ 一致有界。证毕。

### 2.1　正份额的频带下界

沿用 $E'$，对小 $s$ 把 $u_o(s,x)$ 对 $o\in A$ 平均，(3) 对 $o$ 一致。固定 $0<\eta<|E'|$，有常数 $R_\eta$，使除 $E'$ 中测度至多 $\eta$ 以外的 $x$，每个都有至少半数 $o\in A$ 满足 $u_o(s,x)\le R_\eta s^{5/2}$。把所用层记为 $0<w<R_\eta s^{5/2}$。在每个这样的 $x$ 上，
$$
       \int_{\rm 层}\sqrt{\mathcal E}\,dw\ge c_A s,\qquad
       \int_{\rm 层}\mathcal E\,dw\ge c_{A,\eta}s^{-1/2}.
\tag{8}
$$
更确切地，令 $\Lambda=(2R_\eta)^{-1}s^{-3/2}$，$B_{p,\ge\Lambda}$ 为只对 $\omega=-g(v,\partial_t)\ge\Lambda$ 积分的量。则
$$
      \int_{\rm 层} B_{1,\ge\Lambda}\,dw\gtrsim_A s,\qquad
      \int_{\rm 层} B_{2,\ge\Lambda}\,dw\gtrsim_{A,\eta}s^{-1/2}.
\tag{9}
$$
因为在好源的长度 $u_o(s,x)$ 上总增量为 $s$，频率小于 $\Lambda$ 的增量至多 $s/2$。在 (7) 中保留同一频率截断便得 (9)。 (8) 第一式直接用 $p=2$ 的 (7) 及源 Cauchy，第二式由第一式或 (9)。各小 $s$ 的例外集可不同。

以上是在固定背景测量真实第一动量及应力的发散，不把无碰撞物质当作真空初值，也没有声称应力必须对真空度量反作用。

## 3　转向真零线。过去锥穿过有界固有时的仿射长

10:39 UTC。结合 [R2-J 命题 4](R2-J.md) 真空改切公式和 [R8-L §7](R8-L.md) 类时时距的纵向 Hessian，下面给一个只用发展内量测的对数预算。先给光滑完整锥版，后面讨论局部化。这里的“完整锥”只在一张初面和一个内点之间，不指零线仿射完备。

取固定光滑类空 Cauchy 面 $\Sigma$ 和其紧块 $K$。令 $q$ 是其未来一点，$S=\Sigma\cap\partial I^-(q)$。假设

* 从 $q$ 向过去全方向到 $\Sigma$ 均未割未焦，至端截面亦如此，$S\subset K$。锥顶按通常的顶点处理。
* $0<T_*\le T(q)=d(\Sigma,q)\le T^*<\infty$。$T(p)=d(\Sigma,p)$ 是全局时距。
* 所用 $q$ 均在一个固定内紧小管以后，以致从 $K$ 先有同一长度的正则 Gaussian 小时段才可能到 $q$。在本节第一条成立时，由 $T_*$ 和缩短小管即可保证。

沿锥取 $k$ 从 $S$ 向 $q$ 的仿射切向，$-g(k,n_\Sigma)=1$，$s$ 自 $S$ 起，$\Lambda(y)$ 为到 $q$ 时的 $s$，$y\in S$。视屏度量 $\gamma_s$，面积比 $J=dA_s/dA_0$，$\chi$、$\theta$ 为 $k$ 的二基形及迹，$b=-\theta/2$。在 $S$ 取另一未来零法 $l$，$g(k,l)=-1$，记其扩张为 $\vartheta_0$，$K_0$ 为 $S$ 的 Gauss 曲率。$S_f$ 为 $s=f(y)>0$ 的图截面，$\vartheta_f$ 为同样归一的另一未来零法的扩张。

**定理 3。** 上述条件下
$$
             \int_S\log(1+\Lambda(y))\,dA_0\le C .
\tag{10}
$$
常数只依赖 $K$ 和其一个固定小时段邻域的光滑几何以及 $T_*,T^*$，不要求 $\Sigma$ 和 $q$ 之间有曲率、扭率、剪切或终速上界。不要求 $T$ 在大时段内光滑，也不要求 $S$ 有一致二基形界。证明分列如下。

### 3.1　权 $1/f$ 的精确平方

取 [R2-J (11)–(14)](R2-J.md) 记号，$M=J\gamma^{-1}$，$a$ 由 $\nabla_A k=\chi_A{}^B X_B+a_A k$ 给出，$\xi=a-\chi df$。写 $z=\log f$。则
$$
\begin{split}
 \frac{J(f)}{f}\vartheta_f
 &= -K_0+\vartheta_0/f+\mathcal H_f+\operatorname{div}_0 W_f,\\
 \mathcal H_f
 &=\frac1f\int_0^f |a+(I-s\chi)dz|_M^2\,ds,\\
 W_f&=(1-2fb_0)\nabla_0 z-a_0^{\sharp_0}+Z_f/f,\qquad
 Z_f=2\int_0^f M(I+(f-s)\chi)\xi\,ds .
\end{split}
\tag{11}
$$
范数平方按初始余向量和 $M$ 配对。验证时将 R2-J (11) 除以 $f$，散度分部产生 $dz\cdot W_f$。初扭率一次项抵消，初梯度项总系数为 $1-fb_0$。R2-J (14) 的第二式给
$$
 (1-fb_0)|dz|_0^2
     ={1\over f}\int_0^f |(I+(f-s)\chi)dz|_M^2\,ds .
$$
和交叉项及 $\xi$ 的模方合并，正好是 $\mathcal H_f$。这里没有用 $b_0$ 的符号；在 $k$ 扩张为正时直接不加权会留下负的初梯度平方。另有一个有用的形式
$$
 W_f=M(f)\,dz-a_0^{\sharp_0}
       +\frac2f\int_0^f M(I+(f-s)\chi)a\,ds
     =-\nabla_0 z-a_0^{\sharp_0}
       +\frac2f\int_0^f M(I+(f-s)\chi)(a+(I-s\chi)dz)\,ds .
\tag{12}
$$
依次用 R2-J (14) 两式即可。各初始标号与面积配对，散度对 $dA_0$。

### 3.2　内在类时钟与锥的截面

取 $0<t<T(q)$。把 $T$ 限在锥上，逆解
$$
                 T(f(t,y),y)=t,\qquad z(t,y)=\log f(t,y).
$$
在内紧子带上，$f$ 局部 Lipschitz、半凹，$f_t$ 有正的上下界（此处可依 $q$ 和子带）。确实到任一内点有从 $\Sigma$ 的极大类时线，取其最后一段起点 $p'$，则 $T(p')+d(p',\cdot)$ 给局部光滑下支撑。紧带上极大线的初点留在 $\Sigma$ 紧集，光滑单位法向给初速紧性，末段亦在内紧且速度有界。因而下支撑可取一致二阶界且在 $k$ 上导数有一致正下界。$T$ 严格递增，且这些下支撑的逆图给出半凹性。用任意紧带的正时间下界，可令所取最后一段长为一个固定 $\delta>0$，只要在极大线内部切出；此时支撑在接触点附近光滑，因有更早无割余量，若需在极大端点避开从 $p'$ 的割，内部起点已经保证。

取 $t\ge t_0>0$，取上述支撑 $U$ 且 $d(p',p)=t_0/2$，有 $\Box U\ge-6/t_0$，$n=-\nabla U$ 是未来单位向量。用其光滑逆图 $\hat f$ 算式，在接触点
$$
  k U=1/\hat f_t,\qquad n=\tfrac12\hat f_t k+\hat f_t^{-1}l_{\hat f}.
$$
屏幕上 $\nabla^2U$ 的迹为 $-\hat f_t\theta/2-\vartheta_{\hat f}/\hat f_t$。在 $n^\perp$ 的余下单位方向 $E=\hat f_t k-n$ 上，$\nabla^2U(E,E)=\hat f_t^2 k^2 U=-\hat f_{tt}/\hat f_t$。于是
$$
  \hat f_{tt}+\tfrac12\theta\hat f_t^2+\vartheta_{\hat f}\le C\hat f_t .
\tag{13}
$$
这在 $f$ 的二阶展开点给相同的不等式。上支撑逆图 $\hat f$ 的 Hessian 更大，且 $\vartheta_f$ 中二阶项为 $\Delta_{\gamma(f)} f$，正号。将 (13) 乘 $J(f)/f$，套 (11)，并用 $J'=\theta J$，得到分布不等式
$$
 \partial_t(J z_t)+\operatorname{div}_0 W_f
    +J(1-f\theta/2)z_t^2+\mathcal H_f
 \le C J z_t + K_0-\vartheta_0/f.
\tag{14}
$$
未写参数的 $J,\theta$ 在 $f$ 处计算。分布奇异部分由半凹性为非正，因 (12) 第一式中乘角二阶导的为 $M(f)/f>0$，时间方向为 $J(f)/f>0$。对 Lipschitz 系数与 BV 梯度的乘积直接分部即得。由 $\sqrt J$ 凹及 $\sqrt J(0)=1$，实际有 $1-f\theta/2\ge J^{-1/2}$。

### 3.3　起始截面的控制和证明收束

在一个共同的很小时段 $[0,3t_0]$ 内可用 $\Sigma$ 的正则法向时钟，沿各条锥线 $s\asymp T$，$kT\asymp 1$。在 $S$ 和 $S_{f(t_0)}$ 有统一面积上界。事实上两截面均在固定紧块，每一点有一个统一大小的向 $I^-(q)$ 内的切球，由同一生成元向未来再走短距离的点的过去光锥切片给出。在固定小坐标块内，这给统一大小和开角的内锥。将锥轴按有限个方向分类再缩小空间块，同类边界点不能落在彼此的稍窄锥中，故在相应底面上是 Lipschitz 图的一部分，面积上界即得。

同一小光锥给 $\chi_0\ge-C I$，用未来向内的约定。在平行屏幕里，至 $s=f(t_0,y)$ 的 Jacobi 矩阵为
$$
       I+O(s^2)+(sI+O(s^3))\chi_0
$$
常数只用小时段几何。右乘 $(I+s\chi_0)^{-1}$，误差为 $O(s^2)$，因 $s\chi_0(I+s\chi_0)^{-1}$ 有界。取 $t_0$ 足够小给
$$
       J(f(t_0,y))\ge c(1+t_0(\theta_0)_+).
$$
故 $\int_S (\theta_0)_+\,dA_0\le C$。而 $\vartheta_0=\operatorname{tr}_S(\nabla n_\Sigma)-\theta_0/2$，从而 $\int_S(\vartheta_0)_-\,dA_0\le C$。完整锥条件给 $S$ 微分同胚于二球，$\int_S K_0\,dA_0=4\pi$。

记 $A(t)=\int_S J(f)z_t\,dA_0$。在 $t_0$ 用面积上界即有 $A(t_0)\le C$。在 $[t_0,T(q))$，(14) 积分并用 $f\ge c t_0$，得
$$
 A'(t)+\int_S \left(J(1-f\theta/2)z_t^2+\mathcal H_f\right)dA_0
          \le C A(t)+C.
\tag{15}
$$
Gronwall 给 $A$ 本质有界且左侧非负积分项对 $t$ 的总量有界。沿每个 $y$ 令 $t\uparrow T(q)$，则 $f\uparrow\Lambda$，因 $T$ 在顶点连续且沿锥严格增。由 (15)
$$
 \int_S\int_{f(t_0,y)}^{\Lambda(y)}J(s,y)\frac{ds}s\,dA_0\le C .
\tag{16}
$$
在 $0<s<\Lambda/2$ 有 $J(s)\ge(1-s/\Lambda)^2\ge1/4$，得 (10)，证毕。

只要求每条所用法线从 $S$ 至顶点无内焦，(13) 自身不要求锥嵌入。上面使用全方向和初截面光滑，主要在初面积、初扩张、总曲率及消除角边缘四处。

## 4　同一批真光线的两次换元

10:55 UTC。以下检验可以允许任意过去锥割迹。它从没有零线信号推出每个真实横盘上绝大多数光线的仿射时都必须逃逸。关键是把正向的点锥换元与逆向的目标锥**整个扫过体积**合用。后者多给一次仿射长。

设 $E$ 为正测度公共 $P$，如 §1。另要求在发展内的 $\partial P$ 有一小块位于某个 $T_P(o_*)<\infty$ 的点 $o_*$ 的严格未来。取其中 Alexandrov 二阶点附近的一小块。在小因果凸盒里取光滑类时三面 $\mathcal Z=\{z(y,\tau)\}$，$y$ 为二维小盘坐标，$\partial_\tau$ 一致未来类时。它横切附近边界零生成方向。令 $p_y=z(y,b(y))$ 在 $\partial P$，可使几乎每个 $p_y$ 为 $\partial P$ 的二阶点。具体用光滑类时轴所写的边界半凸图，围绕可微点将一个空间坐标取为沿生成元投影有正分量的方向，再用此空间坐标几乎任一附近水平作 $\mathcal Z$。半凸图可微点附近各支撑斜率一致近于中心斜率，故可固定横截角。以下取正测度 $Y$ 使二阶展开的上界和尺度一致。

记 $q=q(x,w)=(f(x)-w,x)$。对 $x\in E$ 且 $w$ 足够小，用
$$
       \tau=b(y)-u_y(q)
$$
表示在 $\mathcal Z$ 的第 $y$ 条线上还能因果到达 $q$ 的最晚时刻。则 $u_y(q)>0$，随 $w$ 严格递增，且 $\lim_{w\downarrow0}u_y(q)=0$。趋零在 $y$ 的紧盘上一致，由 $z(y,b(y)-\epsilon)\in P$ 和有限覆盖。按统一尾段可把 $E$ 可数分片，以下固定正测度片 $E'$，小深度范围对该片一致。可令 $q$ 晚于相关紧小盒，从而射线必须走过近处固定短时段。因 $q$ 沿共尾竖线逃出紧集，这只需再按深度分片。

达到者为无内割零线，令
$$
 -g(k,\partial_\tau z)=1,\qquad L=L(q,y)\text{ 为到 }q\text{ 的仿射长},
 \qquad \omega=-g(k(q),\partial_t).
$$
在几乎处处的 $(q,y)$，线唯一，两端无焦，$u_y$ 局部 Lipschitz，$\partial_w u_y=\omega$。这是 [R3-F (11)](R3-F.md) 逐 $y$ 的换元，端焦情形亦可用从类时线的点锥参数映射去掉，因其雅可比正是点锥屏幕行列式。对 $y$ 变动的局部光滑支可直接在无割无焦处取。这里 $u_y$ 的 $y$ 方向只需 Lipschitz，$b(y)-u_y(q)$ 在正则支光滑。由 R3-F 引理 7，
$$
    \angle(k_{\rm in},k_{\partial P}(y))\le C\sqrt{u_y}
\tag{17}
$$
按连续标架的相应天球量角。

### 4.1　两种代价

记 $\mathcal D$ 为 $x\in E',\,0<w<\delta,\,y\in Y$，体积用 $dm=dx\,dw\,dy$。缩短 $\delta$ 以使盘与所选尾段满足前述条件。则有
$$
                    \int_{\mathcal D} L\omega\,dm<\infty .
\tag{18}
$$
若从紧初相出发的单位归一仿射零段满足
$$
                \int_{\gamma\cap V_0}\omega^2\,ds\le B
\tag{19}
$$
且覆盖这里的源相位，则
$$
 \int_{\mathcal D\cap\{u_y<r\}}\frac{\omega^2}{L^2}\,dm\le C B r^2,
 \qquad
 \int_{\mathcal D\cap\{u_y<r,\ L\le K\}} dm\le C_K r^2.
\tag{20}
$$
第二式不需要 (19)。$V_0$ 取包含所用尾段的小延拓图，初相可取在源盒稍早的固定 Cauchy 面上，紧性只改归一常数。

证明 (18)。固定 $x$，把竖线上 $q(x,w)$ 的过去光锥，以它们在 $\mathcal Z$ 上的截面 $b-u_y$ 为起面，沿 $k$ 向前扫至 $q$。起面面积与 $dy$ 一致可比，因 (17) 和横截角给出法 $k$ 在类时三面上的投影一致类时。在 $(w,y,s)$ 中实际四维体积因子是
$$
                       \omega\, J_q(s,y)\, dA_{\rm 起}\,ds\,dw.
$$
这是 $|g(k,\partial_w z)|=\omega$ 沿仿射变分守恒，$J_q$ 为起面到中间的屏幕面积比。无割支到顶点前无面焦点，因是从 $q$ 反推的过去光锥。故
$$
                 J_q(s,y)\ge (1-s/L)^2,\quad 0<s<L .
$$
不同 $w$ 的前沿在物理内互不相交，因为目标严格类时有序。固定 $w$ 的两段若在各自内部相遇，反推同一锥线，源盒和 $\mathcal Z$ 取得足够小且横截，这条线不能两次穿过所用源面。这里也可用凸正规小盒与稍大的因果凸盒，两个穿点之间仍在小标架可控区，横向坐标导数不变号。整批段都在 $P$ 和固定内起点 $o_1$ 的严格未来，可取 $o_*\ll o_1$。其四维体积由 [R2-G 定理 3](R2-G.md) 及 $T_P(o_*)<\infty$ 统一控制。面积公式及 $\int_0^L J_q\,ds\ge L/3$ 即给固定 $x$ 的上界，再对 $x$ 积分。

证明 (20)。现在固定 $y$，从 $z(y,b(y)-u)$ 作未来点锥换元，参数 $u$、初天球、仿射 $s$。体积因子 $J_{\rm 点}\le s^2$，$\omega^2/L^2$ 乘体积因子后至多 $\omega^2$。用 (19)，再由 (17) 对 $0<u<r$ 积分的发出参数总测度至多 $C r^2$。取 $s\le K$ 直接积分 $s^2$ 即得第二式。证毕。

### 4.2　没有信号就必须逃逸

**定理 4。** 若 (19) 成立，则
$$
 \frac{u_y(q(x,h))}{\sqrt h}\longrightarrow0
       \quad\text{依 }E'\times Y\text{ 上的测度},
 \qquad
 \frac1h\int_{\mathcal D\cap\{w<h,\ L\le K\}} dm\longrightarrow0
            \quad\text{每个 }K<\infty .
\tag{21}
$$
第一个极限还可取到几乎处处的对数密度形式。

证明。固定 $A>0$，令 $h=Ar^2$ 且 $G_r=\{(x,y):u_y(q(x,h))\ge r\}$。在 $\mathcal R_r=\mathcal D\cap\{w<h,\,r/2<u_y<r\}$，
$$
 \begin{split}
 (r/2)|G_r|
 &\le\int_{\mathcal R_r}\omega\,dm\\
 &\le \left(\int_{\mathcal R_r}\omega^2/L^2\,dm\right)^{1/4}
       \left(\int_{\mathcal R_r}L\omega\,dm\right)^{1/2}
       |\mathcal R_r|^{1/4}
 \le C_A r\left(\int_{\mathcal R_r}L\omega\,dm\right)^{1/2}.
 \end{split}
\tag{22}
$$
即得依测度趋零。由 (18) 和各 $u_y$ 层的可加性，$\sum_j |G_{2^{-j}}|^2<\infty$。特别对几乎处处 $(x,y)$，坏指标自然密度为零。确实 $\sum_{j\ge1} |G_{2^{-j}}|/j<\infty$，用 Fubini 即可。对 $A$ 可数取值并用单调性可得逐点对数密度形式。这里不把平方和当绝对和。

固定 $\epsilon>0$，除去 $u_y(q(x,h))>\epsilon\sqrt h$ 的纤维。其余在 $w<h$ 都有 $u_y\le\epsilon\sqrt h$。由 (20) 第二式，(21) 第二项的上极限至多 $C_K\epsilon^2$，令 $\epsilon\downarrow0$ 即证。

**定理 5。** 若 (21) 第二式不成立，特别是对于一列 $h\downarrow0$，在 $E'\times(0,h)$ 固定正比例的 $q$ 上有下述完整锥条件，则有紧初相发散，R2-F 推论 22 的真零线输入成立。

完整锥条件取一张在源盒以后的固定 $\Sigma$，对这些 $q$ 满足定理 3，常数一致。要求各段从 $\mathcal Z$ 到 $\Sigma$ 的交点在统一内紧段，且余下到 $q$ 的仿射长占比统一有正下界。取过局部小截面的 $\Sigma$ 即可安排这一要求。由 (18) 证明中的 $J_q\ge(1-s/L)^2$，这些线在 $\Sigma$ 上占据的足点面积支配 $dy$ 的固定倍；变长截面不改变屏幕 Jacobi 密度。不同 $y$ 的足点互异，由前述源盒内的横截和锥的正则性。到 $\Sigma$ 时频率有统一双边界，故
$$
             \int_Y\log(1+L(q,y))\,dy\le C
$$
由 (10) 成立。取 $K$ 大而固定，至少半数 $y$ 有 $L\le K$，从而 (21) 第二式不成立。否定 (19) 时，所有线可统一反推至源盒稍早的另一张固定 Cauchy 面上的紧初相，改参有统一双边界。证毕。

定理 4 比完整锥版本更直接。可有割、有焦、有无数分支，只要无割源中正比例保持有界仿射长便得到净发散。它还允许将不同 $x,w$ 的好 $y$ 取为完全不同的集合。

## 5　去掉完整锥，按发出时间的双向面积条件

本节回到 §4 的实际横盘，仍允许割迹。记 $D(q,y)$ 为从 $z(y,b-u_y)$ 按该处归一作未来**点锥**，到 $q$ 时的屏幕 Jacobi 面积密度，初始角度在源观察者标架中量。源观察者无需单位，作固定光滑归一只改双边常数。与之相对，记 $J(s)=J_q(s,y)$ 为 §4.1 从目标过去锥的起盘算的面积比，
$$
              A=\max_{0\le s\le L}J(s),\qquad I=\int_0^L J(s)\,ds .
$$
从 $q$ 沿延拓图内 $\partial_t$ 观察的天球面积记为 $d\Omega_q$。只在无割无焦好点上取值，$D>0$。与 (18)、(20) 同样的换元，保留真实雅可比，给
$$
 \int_{\mathcal D} I\omega\,dm<\infty,\qquad
 \int_{\{u_y<r\}}\frac{\omega^2}{D}\,dm\le C B r^2,\qquad
 \int_Y\frac{dy}{\omega(q,y)^2D(q,y)}\le C .
\tag{23}
$$
第二式使用 (19)，第三式在几乎每个 $q$ 成立，其余两式均无须 (19)，这里“其余”指第一、三式。

验证第三式。平行屏幕标架中取 Jacobi 矩阵 $U,V$ 分别有 $U(0)=0,U'(0)=1$ 及 $V(L)=0,V'(L)=-1$。由 Wronskian 恒等式 $V(0)=U(L)^\top$，两端按相同仿射切向量 $k$。故 $|\det V(0)|\asymp D$。从 $q$ 的天球按频率一反推，其归一化仿射切向量是 $-k/\omega$ 的有界常数倍，反向仿射长度是 $\omega L$ 的相应倍数。于是
$$
 dA_{\rm 起}\asymp\omega^2D\,d\Omega_q,\qquad
 J(s)=\frac{|\det V(s)|}{|\det V(0)|}.
$$
变动起面的时刻对屏幕没有贡献。由源面横截唯一性和 $dA_{\rm 起}\asymp dy$ 即得。最后 Raychaudhuri 应用于反向点锥及 $\sqrt J$ 的两段弦线给
$$
                A D\le C L^2,\qquad I\ge LA/3 .
\tag{24}
$$
后式分别在最大点前后取弦，再积分弦平方。

将 (23) 改用 $d\nu=dx\,dy\,du$ 计，在每根 $x,y$ 纤维以 $u=u_y(q(x,w))$ 换元。可继续缩小 $E'$ 取统一正下端余量，使各 $u\in(0,r_0)$ 都能反解 $w$。这由正深度的过去截面对紧横盘的严格正余量以及可数分片得出。在每个远离零的内紧纤维区间，$u(w)$ 局部双 Lipschitz，由紧因果块内两个方向的频率界得到。记 $r_j=2^{-j}$，$H_j=\{r_j/2<u<r_j\}$，$\langle\ \rangle_j$ 是在 $H_j$ 用 $d\nu$ 的平均。令
$$
 a_j=\int_{H_j} I\,d\nu,\qquad b_j=\int_{H_j}\frac{d\nu}{\omega^3D}.
$$
则 $\sum_j(a_j+b_j)<\infty$，而 (19) 给 $\int_{H_j}\omega/D\,d\nu\le CBr_j^2$。

**定理 6。** 若没有紧初相的 (19) 发散，则
$$
 \sum_j\left\langle
       \left(\frac{I}{D^2}\right)^{1/3}\right\rangle_j^2 <\infty,
 \qquad
 \sum_j\left\langle\frac{A}{L}\right\rangle_j^2 <\infty,\qquad
 \sum_j\left\langle\frac1{\sqrt{r_j}D}\right\rangle_j^4<\infty .
\tag{25}
$$
特别地，假如有无穷多个发出时刻层，固定正比例的这批线在**任何**中间位置达到 $J(s)\ge c L$，则必有 (19) 的发散。这里 $s$ 可逐线选取，光束可以无限长，还可以在各个层选取完全不同的初方向。更一般只须这些层中比例的平方和发散。

证明用两个精确配比
$$
 \left(\frac I{D^2}\right)^{1/3}
   =I^{1/3}\left(\frac{\omega}D\right)^{1/2}
             \left(\frac1{\omega^3D}\right)^{1/6},
 \qquad
 \frac1D=\left(\frac{\omega}D\right)^{3/4}
             \left(\frac1{\omega^3D}\right)^{1/4}.
$$
分层 Hölder 给第一、三式的平均分别至多 $C a_j^{1/3}b_j^{1/6}$、$C b_j^{1/4}$。由 (24)，$A/L\le C(I/D^2)^{1/3}$。再对 $j$ 用 Hölder 即证。

本节只从发展内部换元，无须假定极限的 $\partial P$ 有光滑截面。其局限也很具体。若 $A$ 有界而 $D$ 与 $L^2$ 同阶，(25) 第一项的被积量仅为 $O(1/L)$，仍不足以排除。仅有初始严格正膨胀，可能在余下时段逐步消耗，并没有直接给出 $A\gtrsim L$。


### 本轮停点

负责人本轮主攻原从 10:29:11 起。暂停前记录至 §4，11:00:53–11:05:16 全组暂停，重启后本席 11:06:46 接单续推，11:33:54 UTC 完成 §5，跨目标约 20 秒自然收尾。下轮若接续，首先看能否以 (23) 的 $I$ 总量和 $AD\lesssim L^2$ 处理 (14) 的局部化，直接测试 (12) 第二式会有 $(1-fb_0)|d\phi|^2$，初膨胀为正时随 $f$ 增长，目前无界。§§1–2 为真实输运探针，§§3–5 给零线信号的充分条件，均尚未把信号变成原拓扑中的真空扰动，未解决原题。
