# R6 L　无穷时距、退化回返与覆盖中的传播

研究入口见 [R6 全局审视](R6-全局审视.md)。本轮仍只讨论 R1 规定的原题。先研究 R5-C §§10–14 的开带及其必要全局几何，区别有限基本群像、无限基本群像、真实紧过去与无穷远输入。以下为候选论证，时间记 UTC。

## 1　任意晚事件可接收多少个绕数

设 $(M,g)$ 为四维光滑整体双曲，$\operatorname{Ric}(V,V)\ge0$ 对单位类时 $V$ 成立，$\Sigma$ 光滑类空 Cauchy 面，$\rho=d(\Sigma,\cdot)$。在其未来取 $o\ll y$，$L=d(o,y)>0$。任一连通覆盖连同拉回度量仍整体双曲，$\Sigma$ 的全逆像为 Cauchy 面（不可延曲线投影若在有限端有极限，提升在均匀覆盖邻域内给极限，矛盾）。覆盖上的 $\rho$ 恰是原 $\rho$。以下可对万有覆盖作。

给 $q\ll q'$，取 $\tilde q'$ 一次提升，记
\[
 {\cal N}(q,q')=\#\{\tilde q\in\pi^{-1}(q):\tilde q\ll\tilde q'\}.
\]
在万有覆盖它是时序曲线实现的相对两端同伦类数（同伦在整个时空中），与所取提升无关。这个数有限，由全局双曲和 $\pi^{-1}(q)$ 落在同一提升 Cauchy 面可知。令
$F(q)=\operatorname{Vol}(I^-(q)\cap I^+(\Sigma))$。

**命题 1。** 若 $q'\ll q''$，$T=\rho(q'')$，$l=d(q',q'')>0$，则
\[
 {\cal N}(q,q') F(q)\ \le\ 4\pi T^6/l^2.
 \tag{1}
\]
若 $D\subset I^-(q)\cap I^+(\Sigma)$ 是固定光滑紧块，$\Lambda$ 为其时距直径（允许略加正常数），则另有
\[
       {\cal N}(q,q')\,\operatorname{Vol} D\le C \Lambda\,T^5/l^2.
 \tag{2}
\]
还可用 $D$ 上 $\rho$ 的振幅代替 $\Lambda$。

对每一 $z\ll q$ 任取从 $z$ 到 $q$ 的一条类时曲线，反向提升给出 $\tilde q'$ 时序过去里至少 $\mathcal N$ 个互异的 $z$ 提升。按重数积分即有相应的体积下界，毋须 $I^-(q)$ 单连通。在覆盖中从 $\tilde q'$ 提升到 $q''$ 的最大类时段。R2-G §2 定理 3 的时反式立即给 (1)。为看 (2)，在这段上取点 $a(s)$，按每个 $z$ 的反向距离 $r=d(\tilde z,a(s))$，至少半数 $s$ 上 $\partial_s r\le2T/l$。对固定 $s$ 作过去单位类时点锥极坐标，未割前体积密度至多 $r^3$，由第一变分可用角量不超过 $2\pi(2T/l)^2$。对每个方向，$r$ 满足投影在 D 内的参数集全长至多 $\Lambda$，因为沿投影的两次出现仍由单位类时段相连，即便提升落在不同副本。先积分 $r$，再对 $s$ 平均即得。这一步比直接使用整个圆锥的体积省去一幂。

此外任取 $P$ 为过去集、$\Sigma\cap P$ 相对紧。若 $q\in P$ 且 $\rho(q)>2$，则
\[
                            F(q)\ge c_P\,\rho(q)
 \tag{3}
\]
对足够大的 $\rho$ 成立。选从 $\Sigma$ 达到 $\rho(q)$ 的法线段，起点及单位初向在紧集，一致小正时间后仍有统一内紧余量。在其前一小段上取固定尺度的因果钻石 $D\subset I^+(\Sigma)$，使每点到 $q$ 的时距在 $[\rho(q)-C,\rho(q)]$，且体积有统一正下界。从 $q$ 向过去沿最优线将 $D$ 的距离同时按 $\lambda\in[1/2,1]$ 收缩，时空体积至少原来的 $\lambda^4$，因割前的点锥 $j$ 不增。选 $\gtrsim \rho(q)$ 个缩放使上述长度窗互不交，所有像还在 $I^+(\Sigma)$，得 (3)。若足点逃向 AF 外部半径 $r\to\infty$，在半径 $\asymp r$ 的重标外部局部平直发展中，同一证明给 $F(q)\gtrsim \rho(q)\min(r,\rho(q))^3$。后一论断只用固定比例的外部光滑短时存在和锥界。


## 2　退化开带中必有的年龄幂律

设晚端有一片坐标 $(u,x,y)$，$u>0$ 向未来减小，$x\in\mathbb R/\mathbb Z$，$y$ 在二维开盘。以下只需在固定内盘上
\[
   |g_{uu}|\le C,\quad g_{ux}\le-c<0,\quad |g_{xx}|\le C u^2 .
 \tag{4}
\]
取向要求下文类时向量在 $du<0$ 一侧向未来。R5-C 的仿射退化圆带及其例子属于此型，适当调整 $x$ 方向即可。固定 $y$，写 $q_s=(e^{-s},0,y)$，允许角标也随 $s$ 任取。在任意固定小正区间的常数 $a_1<a<a_2$ 内，
\[
        \frac{dx}{du}=\frac a{u^2}
 \tag{5}
\]
给固有时至少 $c\,|d\log u|$ 的类时路径，因 $g_{uu}+2a g_{ux}/u^2+a^2g_{xx}/u^4\le-c'a/u^2$。$a$ 连续变化，第 $s$ 层至第 $s+h$ 层可实现长度 $\gtrsim e^s (e^h-1)$ 个连续整数绕数，只差端点的取整误差和给定角差。

**命题 2。** 若圆周在 $\pi_1(M)$ 中有无限阶，则
\[
       \rho(q_{s+2})^5\gtrsim e^s,\qquad
       \rho(q_{s+2})^6\gtrsim e^s F(q_s).
 \tag{6}
\]
同样可在包含整个晚带的开过去集 $P$ 内以 $\pi_1(P\cap I^+(\Sigma))$ 计算，不要求在 $M$ 中有非平凡同伦。若 (4) 对横向内盘一致且同一早层已有共同先行小钻石，估计常数亦一致。证明只用 (1)(2) 取 $q=q_s,\ q'=q_{s+1},\ q''=q_{s+2}$，后两者的时距有固定正下界。过去集版本用因果凸开子时空的万有覆盖，所涉 $\rho$ 仍在底空间计算。对任意固定开未来集与过去集的交同样成立，只要含固定早期小钻石与整个晚带，$F$ 相应限于该域。对有限阶 $m$，指数因子要截在 $m$，不能据此排除可缩圆周。

若 $F(q_s)\gtrsim\rho(q_s)^k$ 最终成立，$0\le k<6$，则
\[
                 \rho(q_s)\gtrsim e^{s/(6-k)} .
\tag{7}
\]
确实令 $a(s)=\log\rho(q_s)$，则 $a(s+2)\ge s/6+(k/6)a(s)-C$，迭代即得。特别达到通常四次体积时年龄至少 $u^{-1/2}$。若仅在一子列成立，不可直接迭代。


### 2.1　未来长线的标量亏损

对 $p\in I^+(\Sigma)$ 定义
\[
 b(p)=\lim_{A\to\infty}\ \inf_{\{z:\,d(p,z)\ge A\}}
                        \big\{\rho(z)-d(p,z)\big\}\ \in[\rho(p),\infty].
\]
可只取指定过去集内的 $z$。若 $b(p)<\infty$，对任意 $L>0$ 有 $z_L\gg p$ 满足
\[
       d(p,z_L)=L,\qquad \rho(z_L)\le L+b(p)+1 .
\]
从使亏损足够小的远点沿最优线退回即得。取 $L=1+b(p)$，在 (1)(2) 中置 $q'=p,\ q''=z_L$，则
\[
  {\cal N}(q,p)\le C_D(1+b(p))^3,\qquad
  {\cal N}(q,p)F(q)\le C(1+b(p))^4 .
\tag{8}
\]
前式仍假定 $q$ 严格晚于固定内钻石 $D$。因此
\[
      b(q_{s+1})\gtrsim e^{s/3},\qquad
      (1+b(q_{s+1}))^4\gtrsim e^s F(q_s).
\tag{9}
\]
紧初影内的极小无界过去集若就是该带的过去，由 R1-G 定理 12，$b$ 在其中处处有限。任何完整 $\Sigma$ 法极大线给出的有限 Busemann 上限也都不小于 $b$。若带的过去只是严格包含一个极小过去集，不能断言 $b$ 有限。

### 2.2　过去类空截面上的范围

令 $P=\bigcup_s I^-(q_s)$，可只取大整数层，(5) 保证逐层包含。取 $D_0\Subset P\cap I^+(\Sigma)$，所有点被同一层严格接收。故 (6) 中用到的拓扑已可限制在 $I^+(D_0)\cap P$。若连续连接到带的完整初值位于更早时刻，勿把局部圆管的整数直接视为全域无限阶。估计的实际含义是只要某个固定未来截断以后该绕数仍能区分，长时间区就必有较快的时距供应，仅有 (5) 给出的对数时长尚不够。


## 3　双侧时距放大。短带两端的时距能否接续

本节的结论与基本群无关，也不要求时距处在割轨之前。令 $s=-\log u$，在某个内盘 $B$ 有全圆周的晚带。对任意 $s_i\to+\infty$，令
\[
 u=e^{-s_i}e^{-t},\qquad x=x_i+e^{s_i}\xi 
\]
（解开圆周，$\xi$ 的实际周期 $e^{-s_i}$）。假定固定有界的 $(t,\xi,y)$ 盒上重标度量 $g_i$ 局部一致收敛于光滑非退化度量 $g_0$，后者与 $\xi$ 无关，$\sqrt{|g_0|}=e^{-t}\mu(y)$，且
\[
 g_0^{tt}=a(y),\quad g_0^{tA}=B^A(y),\quad
 g_0^{AB}=q^{AB}(y)>0 .
 \tag{10}
\]
只对不依赖 $\xi$ 的函数这样记逆度量块。假定 $g_0$ 有投影到 $(t,y)$ 后为 $\partial_t$ 的严格未来类时向量，紧块上一致。可允许子列、平移及更一般的缩放，只须有同一局部极限和周期趋零。光滑仿射退化圆带在首项与角标无关时有这种缩放。这里不从任意弱出口断言这些条件。

称某内点通过下列检验，若在它的一个邻域有光滑函数 $f(y)$ 使
\[
          G=t-f(y),\qquad |dG|_{g_0}^2=0,\qquad \Box_{g_0}G=0 .
 \tag{11}
\]
此检验只对极限度量，实际物理侧无需具备任何 Killing 场。

**定理 3。** 若内点 $y_0$ 不通过 (11)，可取内邻域 $V$、$\delta>0$、$C<\infty$ 与足够晚的起层，使对任意晚带内的
\[
 p=(s,x,y),\quad p'=(s',x',y'),\qquad
 y,y'\in V,\quad |s'-s|<\delta
\]
和任意时空事件 $o,z$，只要 $d(o,p'),d(p,z)>C$，就有
\[
              d(o,p')+d(p,z)\ \le\ d(o,z)+C .
 \tag{12}
\]
无须预设 $p,p'$ 或 $o,z$ 的时间顺序，圆周角标完全任意。$d$ 全取原光滑整体双曲真空时空中的时距。结论同样适用于 $o$ 是过去 Cauchy 面，以最大时距计。

### 3.1　把反例的两个长段分别变成单调阶跃

若否，取 $s_i\to\infty$，$y_i,y_i'\to y_0$，$s_i'-s_i\to0$，
\[
 A_i=d(o_i,p_i'),\quad D_i=d(p_i,z_i),\quad
     \min\{A_i,D_i,A_i+D_i-d(o_i,z_i)\}\to\infty .
\]
令 $w_i\to\infty$ 比这个最小值小一个无穷小因子。选光滑非降 $\chi$，在 $(-\infty,0]$ 为零，$[1,\infty)$ 为一。定义
\[
 h_i(v)=\chi\big((d(o_i,v)-A_i+2w_i)/w_i\big),\qquad
 k_i(v)=\chi\big((D_i-w_i-d(v,z_i))/w_i\big).
\]
两者沿未来不降，$k_i$ 在 $p_i$ 的过去为零，$h_i$ 在 $p'_i$ 的未来为一，且
\[
                   0\le h_i\le k_i\le1 .
\]
事实上 $h_i>0,k_i<1$ 若同时成立，则两段时距皆正且和大于 $A_i+D_i-4w_i$，违反反三角不等式。全部在原时空定义，随后才拉回解开的短带。

由类时时距比较，在分布意义下
\[
 \Box_{g_i} h_i\ge-o(1),\qquad \Box_{g_i} k_i\le o(1),
 \tag{13}
\]
用 $h_i^2,k_i^2$ 亦成立。确实沿正时距处点锥比较为 $\Box d\ge-3/d$，割轨的奇异项方向相同，链式法则的二阶误差至多 $C/w_i^2$，一阶误差至多 $C/(w_i\min(A_i,D_i))$。在零时距附近截断函数恒定。可在各自光滑时空中用正时距局部半凸性和几乎处处 eikonal 等式证明，见 [R1-G 第一节](R1-G.md)。取 $o=\Sigma$ 时也可先取使 $d(o_i,p_i')$ 最大的一点，从点情形直接推出。

固定短盒上可用张成空间的四个常系数严格未来方向。单调与 $[0,1]$ 给局部 BV 一致界，故子列在 $L^1_{\rm loc}$ 强收敛，记为 $h,k$。周期趋零使两者都不依赖 $\xi$。在弱散度形式中，$\sqrt{|g_i|}g_i^{-1}$ 一致收敛已足以传 (13)，不必控制 $g_i$ 的任一导数。两个平方的结论也同时传递。

缩短盒。在 $t<-C_0|y-y_0|$ 时有 $k=0$，在 $t>C_0|y-y_0|$ 时有 $h=1$。为此用 (10) 后的严格类时锥，允许小的横向速度。沿严格的投影曲线可在 $\xi$ 速度上再容许一小区间。两端角差只需模 $e^{-s_i}$ 接合，在任一固定正长度小段上都能接合。起止点收敛以及度量一致收敛保留严格余量，足以得到上述几乎处处结论。相同理由给 $h,k$ 对投影的窄未来锥单调，亦可由分布导数的符号传递。



### 3.2　用二维椭圆最小原理锁住两侧

令 $W=k-h\ge0$。在足够小的横盘内 $W$ 支于 $|t|\le C_0|y-y_0|$，且 $\Box_{g_0}W\le0$。作用于与 $\xi$ 无关的分布时
\[
 \Box_{g_0}=a\partial_{tt}+2B\cdot d_y\partial_t+
     (\operatorname{div}_\mu B-a)\partial_t+\Delta_\mu-B\cdot d_y,
 \quad \Delta_\mu=\mu^{-1}\partial_A(\mu q^{AB}\partial_B).
\]
把标量不等式按 $dt$ 积分，所有时间导数消去，得到
\[
  (\Delta_\mu-B\cdot d_y)\bar W\le0,\qquad
       0\le\bar W=\int W\,dt\le 2C_0|y-y_0| .
\]
这是二维光滑一致椭圆算子。非负分布上解的强最小原理给 $\bar W=0$。也可直接求解 $-(\Delta_\mu-B\cdot d_y)\bar W$ 的任一内紧非零部分的零边值势，以正 Green 核在 $y_0$ 的小邻域给严格正下界，矛盾。于是 $k=h$，(13) 与其平方版给 $\Box h=\Box h^2=0$。对 $h-h^2\ge0$ 再用刚才的论证，得 $h$ 只取零与一。

沿窄锥单调且有上界下界两层，因此 $h=\mathbf1_{\{t>f(y)\}}$，$f$ Lipschitz，$f(y_0)=0$。对 $\Box h=0$ 按 $dt$ 积分（截断放在恒值层），得
\[
       \Delta_\mu f-B\cdot df=\operatorname{div}_\mu B-a .
\]
故 $f$ 光滑。再看 $\Box h$ 的 $\delta'(t-f)$ 系数，得 $|d(t-f)|^2=0$，即 (11)，矛盾。以上证明只用了点锥比较与极限的短带几何。∎

### 3.3　无膨胀零面及全局后果

对真空极限，(11) 的零梯度场仿射测地、无旋，展开为零，Raychaudhuri 迫使剪切也为零。故这些水平面全测地。一个便于辨别的形式是，在
\[
 g_0=2\,dU\,d\xi+U^2 F(y)d\xi^2+
                  2U A_A(y)dy^A\,d\xi+q
 \tag{14}
\]
中，$U=e^{-t}$，或 $U$ 再乘某个正横向函数。置 $U=l(y)r$，使 $r$ 为 (11) 的 $e^{-G}$，$l>0$。则 (11) 等价于可写为
\[
    g_0=2l\,dr\,d\xi+q_{AB}(dy^A+rW^A d\xi)(dy^B+rW^B d\xi),
 \qquad W^\flat=dl+l A,\quad |W|^2=l^2F,\quad \mathcal L_W q=0 .
 \tag{15}
\]
确实 $r$ 为零坐标给平方等式，零生成元与 $\partial_\xi-rW$ 成比例，全测地性即给 Killing 条件。反之该条件使零面无膨胀，$-\log r$ 的梯度为仿射零梯度，故同时满足波方程。横向场 $W$ 是极限屏幕的等距场。

对不通过 (11) 的处所，任一指定常数 $C$ 取为 (12) 中充分大的数。若 $\rho(p')-\rho(p)>C$，则从 $\Sigma$ 至 $p$ 的任何极大段都不能再继续极大超过 $C$ 固有时。更强地，所有 $d(p,z)>C$ 的点都满足
\[
   \rho(z)-d(p,z)-\rho(p)
                 \ \ge\ \rho(p')-\rho(p)-C .
 \tag{16}
\]
在有 (6) 的情形，每个固定小步长都存在一列任意晚层，使右边至少是 $\rho(p)$ 的一个固定正比例。否则以 $s$ 作等步长迭代就与指数下界冲突。即使只知年龄除以 $s$ 无界，也会出现无界的绝对亏损。本节没有假设 $\rho$ 本身可微，所得亏损是全局时距间的不等式。这里还允许远处赶来的最大线在到达开带以后很快失去极大性，不由此排除开带。



## 4　旋转带和非平坦静态带都不能通过 (11) 的若干实例

[R6-C §7](R6-C.md) 给出真实旋转退化模型
\[
 g_0=\Gamma(-2du\,d\xi+u^2d\xi^2)
             +E^{-1}dz^2+E(d\phi+k u\,d\xi)^2,
\quad \Gamma=z^2+b^2,\quad E=(z^2+cz-b^2)/\Gamma,\quad k=2b>0,
\]
在 $E>0$ 的内区间上取任意小块。写 $u=e^{-t}$。若通过 (11)，令 $u=l_0(y)r$，则同 (15) 的推导给
\[
 W^\flat=-\Gamma\,dl_0 + k E l_0\,d\phi,\qquad
 |W|^2=l_0^2(\Gamma+k^2E),\qquad
 \mathcal L_W(E^{-1}dz^2+E d\phi^2)=0 .
\]
横向曲率 $-E''/2$ 在每一开区间上都非常数，故 $W$ 必为常数倍的 $\partial_\phi$。于是 $l_0$ 与 $z$ 无关。但范数条件要求 $\Gamma/E$ 与 $z$ 无关，不可能。这里用的是局部 Killing 方程，对 $\phi$ 是否周期没有任何要求。度量确实具有 (10) 所需的严格类时投影，因为取 $\dot t=1,\dot y=0$，取 $\dot\xi$ 为足够小的负数即可。

同样的证明适用于静态非平坦型
\[
   g_0=f^2(-2du\,d\xi+A u^2d\xi^2)
                  +(A-c/f)^{-1}df^2+(A-c/f)d\zeta^2 ,
 \qquad A>0,\quad c\ne0,\quad A-c/f>0.
\]
若有 (11)，则 $W$ 是 $\partial_\zeta$ 的常数倍，$l_0$ 与 $f$ 无关，而 $|W|^2=A f^2 l_0^2$ 不成立。故上述两族即使只出现在缩放极限，也有 (12) 与 (16)。

对 [R5-C §12](R5-C.md) 的平坦首项
\[
   g_0=dR^2+dz^2+R^2(-2du\,d\xi+u^2 d\xi^2)
\]
则 $G=-\log(uR)$ 确实满足 (11)。不能把刚才的非平坦族直接连续到平坦处。这也提示应继续研究极限中 $r=uR$ 作为仿射零坐标时，物理时距是否可以在其水平面上集中。



## 5　一般时空的局部极限定理

定理 3 的机制也适用于**没有任何周期、对称、整体坐标或特定退化阶**的区域。令任意一列光滑整体双曲、类时收敛时空，在固定盒内由局部微分同胚拉回，度量一致收敛于光滑 Lorentz 度量 $g_0$，取时间方向一致。允许每个时空事先乘常数，所有时距都用相应单位。设 $p_i,p'_i$ 在盒内趋于同一点 $p$，而在各自原时空内有 $o_i,z_i$ 满足
\[
 \min\{d(o_i,p_i'),\ d(p_i,z_i),\
        d(o_i,p_i')+d(p_i,z_i)-d(o_i,z_i)\}\to+\infty .
 \tag{17}
\]
则 $g_0$ 中经过 $p$ 有一片光滑零超曲面，膨胀为零。若极限本身满足零收敛条件，该面全测地，并在其上有 $\operatorname{Ric}(L,L)=0$。这里的结论是单片，而非 (11) 的一族。特别在 Minkowski 极限中得到一个零超平面。注意 (17) 的最后一项是两段之和**超过**直接时距的量，两段之间允许有短缺口。

**证明。** 取盒内的 $(t,y)$，$y$ 三维，$\partial_t$ 严格未来类时，$t$ 切片严格类空。沿用 §3.1 的 $h_i,k_i$，窄锥单调及两端锥也保持。这次无需对 $\xi$ 作任何处理。上述构造事实上满足 $h_i(1-k_i)=0$，且复合任意固定光滑非降函数仍有 (13)，常数可以依赖该函数。强收敛后逼近阶跃，得对几乎每对 $0<\alpha,\beta<1$，
\[
 H=\mathbf 1_{\{h>\alpha\}},\quad K=\mathbf 1_{\{k>\beta\}},
 \qquad H\le K,\qquad \Box_{g_0} H\ge0,\quad \Box_{g_0} K\le0.
\]
缩小盒，分别写成 $t>f(y),\ t>j(y)$ 的指示函数。两个图都 Lipschitz，$f\ge j$ 且在 $p$ 处相等。

令 $A^{\mu\nu}=\sqrt{|\det g_0|}\,g_0^{\mu\nu}$。按 $dt$ 积分散度式，得到
\[
   \partial_a\big(A^{ab}(f,y)f_b-A^{a0}(f,y)\big)\le0,\qquad
   \partial_a\big(A^{ab}(j,y)j_b-A^{a0}(j,y)\big)\ge0 .
\]
空间块因 $\partial_t$ 类时而正定。相减后 $v=f-j$ 满足
$\operatorname{div}(A(f,y)D v+bv)\le0$，其中 $b$ 有界，由 $A$ 的时间差商和 $Dj$ 产生。非负上解的弱 Harnack 不等式（[Sirakov–Souplet (1.1), (2.1)](https://arxiv.org/pdf/2010.08511#page=6)，这里只需有界低阶项、零右端）给 $v=0$。这对任意两侧的几乎全部阈值成立，故 $h=k$ 为同一阶跃并有 $\Box H=0$。

等式的空间散度形式由 Lipschitz 系数的内域椭圆正则性逐步给 $f$ 光滑。时空散度式的 $\delta'$ 系数给零性。若 $F=t-f$，则 $\Box\mathbf1_{F>0}=0$ 的 $\delta$ 系数为
\[
           (\Box F-\partial_t |dF|^2)|_{F=0}=0 .
\]
核对其几何含义时，取 $L=\nabla F$，$\nabla_L L=\kappa L$。有 $\partial_t|dF|^2=2\kappa$，零架分解给 $\Box F=2\kappa+\operatorname{tr}\chi_L$。于是膨胀为零。Raychaudhuri 给最后的结论。平直中全测地性使局部法向直线平行，故面是超平面的一片。∎

若极限只是连续非退化，则 (13) 对 $h,k$ 仍有意义，分别对其阈值作散度不等式，并有接触。此时不可直接使用上面的差商有界步骤。另须注意各近似度量真空并不在本证明中自动给极限零收敛条件。定理 3 的平移极限另有一个好处，空间方程线性，直接消去差商。



## 6　平直盒内的定量版本。仅以一阶能量计误差

令固定盒 $\mathcal C=(-6,6)\times B_2^3$ 在原整体双曲真空时空内，允许如上作常数缩放与局部拉回。设度量一致接近平直度量，足以使图斜率有界于 $2$。下式取
\[
 A^{\mu\nu}=\sqrt{|\det g|}g^{\mu\nu},\qquad
 \epsilon=\|A-\eta\|_{L^2(\mathcal C)}
                         +\|\partial A\|_{L^2(\mathcal C)} .
\]
可以先在稍大盒以平均系数作常线性归一化，用 Poincaré 将 $\epsilon$ 控在一阶能量范数之内。无须以一致连续模估计误差率。

设 $p,p'$ 均在中心 $\delta$ 内，$a=d(o,p'),\ b=d(p,z),\ D=d(o,z)$，
\[
 \min(a,b,a+b-D)> 8w,\quad w>1,\qquad
          \lambda=\delta+\epsilon^{2/3}+w^{-2}.
\]
定义
\[
 h=\chi((d(o,\cdot)-a+2w)/w),\qquad
 k=\chi((b-w-d(\cdot,z))/w),\qquad
 f=6-\int_{-6}^6h\,dt,\quad j=6-\int_{-6}^6 k\,dt .
\]
缩小 $\delta$，则两阶跃在上端恒一、下端恒零，$0\le h\le k\le1,\ h(1-k)=0$。函数 $f,j$ 为 Lipschitz，斜率至多 $2$，且 $|f(0)|+|j(0)|\le C\delta$。这些都由常窄锥和反三角不等式直接得到。

**命题 6。** 在 $B_{1/2}$ 上有一个仿射函数 $\ell$，$|D\ell|=1$，使
\[
 \|D(f-\ell)\|_2+\|D(j-\ell)\|_2\le C\sqrt\lambda,\qquad
             \sup(|f-\ell|+|j-\ell|)\le C\lambda^{1/3}.
 \tag{18}
\]
故所有中间水平面 $d(o,\cdot)=\tau$，
$\max(0,D-b+2w)<\tau<a-2w$，在该内盒内都位于同一零平面厚 $C\lambda^{1/3}$ 的邻带内。对 $d(\cdot,z)$ 的对偶区间同样成立。该结论定位整个中间区间，(18) 的导数结论则只用在给出的平均图上。

### 6.1　两个已知误差的椭圆上解

令 $L=\partial_\mu(A^{\mu\nu}\partial_\nu)$。由 (13) 有 $Lh\ge-C w^{-2},\ Lk\le C w^{-2}$。对 $h$ 或 $k$，分布导数的总变差在每条竖线上积分有统一界，因为 $\partial_t h\ge0,\ |D_yh|\le 2\partial_t h$，且两个端值固定。又
\[
       \left\|\sup_t|A-\eta|\right\|_{L^2_y}\le C\epsilon .
\]
因此把散度中的系数换为常系数，按 $dt$ 或 $t\,dt$ 积分时，每个误差通量的 $L^2_y$ 范数至多 $C\epsilon$。先积分 $dt$，可写
\[
   -\Delta f=\nu_1+\operatorname{div}e_1+e_0,\qquad
    \Delta j=\nu_2+\operatorname{div}e_2+e'_0 ,
\]
其中 $\nu_i\ge0$ 为测度，取 $Lh$ 与 $-Lk$ 各加上 $Cw^{-2}$ 后限制在固定时间区间再作投影，$\|e_1\|_2+\|e_2\|_2\le C\epsilon$，$|e_0|+|e'_0|\le Cw^{-2}$。

令 $v=f-j\ge0$。在 $B_2$ 内解 $-\Delta m=\operatorname{div}(e_1+e_2)+e_0+e'_0$，零边值。散度误差给 $L^6$ 界 $C\epsilon$，零阶误差给一致界 $Cw^{-2}$。对超调和函数 $v-m$ 用同心球平均的单调性，小球半径 $r<1$，得
\[
       \int_{B_{3/2}} v\le C(\delta+r+\epsilon r^{-1/2}+w^{-2}).
\]
取 $r=\epsilon^{2/3}$（零时取极限，大误差时结论显然）。以固定截断测 $-\Delta v$，得到
\[
       \int_{B_{3/2}}v +(\nu_1+\nu_2)(B_{4/3})\le C\lambda .
 \tag{19}
\]


### 6.2　第二矩给出零斜率条件

令 $m_2=\int t^2\partial_t h\,dt$。把 $\partial_t h$ 视为每根竖线上的概率分布，均值为 $f$。用两份独立样本的差表示方差及绝对一阶差，得
\[
 0\le m_2-f^2\le C\int h(1-h)\,dt\le Cv
\]
（$h(1-h)\le k-h$）。对 $Lh$ 积分 $t\,dt$，在平直常系数下精确得到 $1-\tfrac12\Delta m_2$，由时间积分分部及两端值即知。由 (19)，对任意支于 $B_{4/3}$ 的光滑测试函数 $\psi$，
\[
 \left|\left\langle 1-\tfrac12\Delta f^2,\psi\right\rangle\right|
                \le C\lambda\|\psi\|_{C^2} .
 \tag{20}
\]

在 $B_{5/4}$ 取 $f$ 的调和替代 $F$。由零边值势估计与上面的测度质量界，
\[
       \|F-f\|_1\le C\lambda,\qquad \|D(F-f)\|_2^2\le C\lambda.
\]
前者由 Green 核对空间变量可积一致及散度误差的能量界，后者在方程中测试有界的 $F-f$，必要时内逼近。$F$ 有界，故 (20) 对 $F$ 也成立（支于 $B_{5/4}$）。即 $1-|DF|^2$ 的弱误差为 $O(\lambda)$。取 $\psi=\Delta\psi_0$，其中 $\psi_0$ 是内区等于一的非负截断，用 $\Delta |DF|^2=2|D^2F|^2$，得到 $\int_{B_1}|D^2F|^2\le C\lambda$。再取积分一的固定非负测试，知 $DF$ 在内区逼近单位向量，$L^2$ 误差 $C\sqrt\lambda$。对 $j$ 相同，由 (19) 两个仿射拟合可共用一个。用 $W^{1,2}\to L^6$ 及统一 Lipschitz 界在 $B_{1/2}$ 得 (18)。最后，中间水平的未来指示函数夹在 $h,k$ 之间，故其图在 $j,f$ 之间。竖线在正时距区严格单调，得到整个水平面的位置。∎

若在连续 $W^{1,2}$ 出口图内沿趋向图顶的内盒应用 (18)，半径 $r$ 的 $\epsilon^2$ 可由 $Cr^{-2}\int_{\mathcal C_{Cr}}|\partial g|^2$ 控制。在 Lipschitz 图上以三维标签平均，这是 $O(r)$，故几乎处处对二进尺度的任意固定正次方都可和。要同时控制 $\lambda$，还须有相应的短缺口和长时距差。不能把整个顶面都当成满足 (17) 的接触面。


## 7　任意连续出口、任意共同过去的无源定理

回到任一连续非退化未来延拓图，下方为光滑原时空，表示和坐标取 [R3-L §8](R3-L.md) 的约定。写 $t=f(x)$ 为 Lipschitz 顶，$A^{ab}=\sqrt{|\det g|}g^{ab}$，$P_x$ 是相应内竖线在原时空的严格过去，$P$ 是任意一个未来无尽类时曲线的严格过去，$E_P=\{x:P_x=P\}$，并写
\[
 X^a(x)=A^{ab}(f(x),x)\partial_b(f-t).
\]
在顶图上用几乎处处的导数。$E_P$ 可由原时空可数稠密集检测，等号按严格过去集理解。

**定理 7。** 在整体双曲光滑真空时空的任一这样的图内，对每个 $P$ 均有
\[
 \partial_a\!\left[\mathbf1_{E_P}(x)X^a(x)
                                  \delta_{t=f(x)}\,dx\right]=0 .
 \tag{21}
\]
从而顶图在 $E_P$ 上几乎处处为零超曲面，$\operatorname{div}_x(\mathbf1_{E_P}X^i)=0$。不需可微延拓、紧初影、给定视界、对称或全图同一个过去。对 $E_P$ 恰为零测者该式为空，不可任意相加不可数个这样的等式。

若 $T_P(o)=\sup_{v\in P}d(o,v)$ 对某个 $o\in P$ 有限，由 R3-L 定理 3.7 的证明即得。以下处理其余全部情形，即
\[
                   T_P(o)=\infty\qquad(o\in P).
 \tag{22}
\]
证明只用类时收敛条件。

### 7.1　两个方向各截一次

固定 $o_j\in P$ 沿同一生成曲线共尾地上升，因果紧性保证这列最终离开任一固定点的因果过去。先取
\[
        h_j(v)=\chi\big((d(o_j,v)-j)/j\big),\qquad
        {\cal H}_j=-\mathbf1_P\, A\,d h_j .
\]
这里及下文，流写成坐标向量密度，$\chi$ 如 §3。光滑时空内 $\operatorname{div}{\cal H}_j\le C j^{-2}\sqrt{|g|}$。因为 $-A\,dh_j$ 向未来，乘过去集指示函数只可能减少散度。在图内延零过顶后不等式仍成立，先乘一个随全局 Cauchy 时间下降的截断即可。测试支集可以落在某个底部紧集的未来，截到一张 Cauchy 面以前是内紧的。撤截断由下述总变差界。乘过去集的严格作法可用全局体积时间函数的近似，或在局部用过去集的 Lipschitz 图。对指示函数卷积，导数属于未来因果协锥的 $O(\varepsilon)$ 邻域乘变差卷积，因物理内紧块上度量光滑，方向误差积分趋零。原流在每个物理内紧块局部有界。

第二个方向取 $p_i\in P$ 共尾，$z_i\in P$ 使 $D_i=d(p_i,z_i)\to\infty$，这由 (22) 可行。置
\[
 k_i(v)=\chi\big(2-4d(v,z_i)/D_i\big),\qquad
       {\cal K}_{ij}=-\mathbf1_{I^+(o_j)} A\,dk_i .
\]
同理 $\operatorname{div}{\cal K}_{ij}\ge-C D_i^{-2}\sqrt{|g|}$，因为这次乘未来集。这个方向无需在未来作额外截断，非零部分已落在 $J^+(o_j)\cap J^-(z_i)$，是原时空内紧集的子集。两式的误差在固定盒内的总量分别趋零。注意 $k_i=0$ 在 $I^-(p_i)$ 上，而 $k_i=1$ 在 $I^-(z_i)$ 外。


### 7.2　识别同一个向量测度

两类未截断的函数 $h_j,k_i$ 均沿竖线单调，$\int \partial_t h_j\,dt,\int\partial_t k_i\,dt\le1$，其余方向导数受该正测度乘常数控制。因此在任意标签集上两类流的总变差都至多是其三维测度的固定倍数，竖线逐点的取舍可在积分中进行。以下在内底盘做，底端置于固定内紧块内，测试离开底端。

对 $x\in E_P$，$h_j$ 在竖线到顶以前达到一，因为到该顶点的时距上确界等于 $T_P(o_j)$，而流动区在任一内点以后（最终 $o_j$ 不在该点的过去）。全线都在 $P$ 中。若 $P_x\subsetneq P$，则最终 $o_j\notin P_x$，此线无贡献。若 $P_x\not\subset P$，竖线某个内点已不在 $P$，流动区最终在这个点以后，也无贡献。故第一列流只保留 $E_P$。

对第二列先固定 $j$，再令 $i\to\infty$。未截断的 $k_i$ 在 $P$ 内每个固定内点最终为零，在 $P$ 外恒为一。每条竖线的顶端附近，对固定 $i$ 都为一，否则不可延竖线的末段留在紧因果钻中。对 $x\in E_P$，转变层因此趋于顶，且对固定 $j$ 最终全在 $I^+(o_j)$ 内。对 $P_x\subsetneq P$，固定充分大的 $j$ 后整线都不在 $I^+(o_j)$。若 $P_x\not\subset P$，取该线一个已不在 $P$ 的内点 $v$，它之后 $k_i=1$。对充分大的 $j$，$o_j$ 已不在 $J^-(v)$，转变层与截断不相交，且这对所有 $i$ 成立。故在 $E_P$ 以外，取 $j\to\infty$ 时总贡献趋零，对 $i$ 一致。

最后要核对空间分量。任取两序列中一个未截断的阶跃 $H$，以 $t_0$ 为公共底，置
\[
               F_H(x)=f(x)-\int_{t_0}^{f(x)} H(t,x)\,dt .
\]
沿实际内域竖线用缩短上限及锥单调性，$F_H$ 有共同 Lipschitz 界。具体地，取上限 $f-\eta$ 后，积分的空间微分项由 $C\int\partial_t H\,dt\le C$ 控制，端点项也有界。$H$ 沿竖线有迹 $H^*$，故
\[
 \int_{t_0}^{f(x)}\partial_a H\,dt
     =(1-H^*)\partial_a f-\partial_a F_H,\qquad a=1,2,3 .
\]
在 $E_P$ 上 $H^*=1$，$F_H\to f$，任何一致收敛子列的极限在这集合上几乎处处有与 $f$ 相同的梯度，故可对集合指示作弱星配对。系数与测试函数均可由顶值替换，因为支撑层逐线趋于顶且竖线变差有界。时间分量的竖线积分趋于一。由此两种流都给出 (21) 方括号中的同一极限（第二个按先 $i$ 后 $j$ 的意义，或取对角列）。相反的散度不等式证明 (21)。测试空间函数及其乘 $f-t$，用 Lipschitz 逼近即可得两个推论。∎


**与前稿的关系。** 复核组内旧稿发现，[R3-G §§9–9.4](R3-G.md) 的定理 13 已证 (21)，其定理 14 更给所有 (22) 标签同时的可测分解。故本节为用 §3 的双侧阶跃直接得到的另一证明，不重复计为新结论。须区分混合支上未知的逐点标签守恒与此前已有的无穷支可测分解。


## 8　弱无膨胀面何时真的没有剪切

这一步比 (21) 更强。在一个附加坐标假设下有两条独立的正面结论。为免偷用到边界的可微坐标，明确设**原来就有**以下连续非退化 $W^{1,2}$ 图，内侧光滑真空，
\[
   g=2\,dr\,dv+H(r,v,y)\,dv^2+q_{AB}(r,v,y)dy^A dy^B,\qquad
          r>0,\quad H(0,v,y)=0,\quad \mu=\sqrt{\det q}.
 \tag{23}
\]
无交叉项是额外几何限制。设 $\mu(0,v,y)=\mu_0(y)$，如 (21) 在全图几乎处处成立时。以下都在小内盘。写
\[
 L=\partial_v-\tfrac12 H\partial_r,\quad N=\partial_r,\quad
 U=\tfrac12q^{-1}\partial_r q,\quad V=\tfrac12q^{-1}\partial_v q,
 \quad B=V-\tfrac12H U,\quad \ell=\operatorname{tr}U,\quad
 \Theta=\operatorname{tr}V,\quad\theta=\operatorname{tr}B .
\]
这些矩阵在 $q$ 下自伴，$B$ 是沿 $L$ 的屏幕形算子。记
\[
                           K=H_r-2\theta .
\]
在内区有三个等式
\[
 \partial_r\ell=-|U|^2,\qquad
 \partial_r K=2\operatorname{tr}(UB),\qquad
 L\theta=-\tfrac12 H_r\theta-|B|^2-\tfrac12\Delta_q H .
 \tag{24}
\]
前两式分别用 $R_{rr}=0$ 和
$R_{rv}=\tfrac12 H_{rr}-\partial_r\Theta+\tfrac12H_r\ell-\operatorname{tr}(UV)=0$。最后一式需留意 $L$ 一般并非测地。直接算 $\nabla_N L=0,\ \nabla_L L=-H_r L/2-\operatorname{grad}_q H/2,\ \nabla_A L=B_A{}^C\partial_C$。于是 $\operatorname{div} L=\theta-H_r/2$，$\operatorname{tr}((\nabla L)^2)=|B|^2+H_r^2/4$，代入 $\operatorname{Ric}(L,L)=0$ 的散度式即得。

**命题 8.1。** 若对某个固定内层 $r_0$，
\[
                   m(v,y)=\int_0^{r_0}|\operatorname{tr}(UB)|\,dr
                                     \ \in L^2_{\rm loc}(dv\,dy),
 \tag{25}
\]
则 $q(0,v,y)$ 与 $v$ 无关。可以直接以 $K(r,\cdot)$ 在 $L^2_{\rm loc}$ 强收敛代替 (25)。这里对原坐标连接仍只给局部平方可积，不要求一致有界的表面引力。由 (24)，(25) 保证了所用强收敛。若只有 $W^{1,2}$，直接的 Fubini 只给 $m$ 可积。

证明。用 (24) 写成
\[
  \operatorname{div}_g(\theta L)
          =-|B|^2-\theta^2-K\theta-\tfrac12\Delta_q H .
 \tag{26}
\]
令 $\zeta_R(r)=R^{-1}\zeta(r/R)$，$\zeta$ 为 $(1,2)$ 内光滑非负、积分一。用 $\zeta_R\phi(v,y)$ 测 (26)，$\phi$ 为内紧光滑非负。分部左边出现的径向项由
\[
        C R^{-2}\int_{R<r<2R}|H\theta|
            \le C R^{-1}\|H_r\|_{L^2(r<2R)}
                                      \|\theta\|_{L^2(r<2R)}
\]
直接估计会**损失一幂**。下面给出所需的处理，不将此式误判成趋零。


改用 $w_\epsilon(r)=1/\max(r,\epsilon)$，在固定小 $r_0$ 处截止，记 $D_\epsilon=\log(r_0/\epsilon)$。其下端可一直抵达零。严格说，对每个固定 $\epsilon$，先从零截去 $\delta$，由
\[
 \delta^{-1}\int_{\delta<r<2\delta}|H\theta|
       \le C\|H_r\|_{L^2(r<2\delta)}\|\theta\|_{L^2(r<2\delta)}
                         \longrightarrow0
\]
可撤去。固定上端之边界项有界。关键的径向项为
\[
     \int_\epsilon^{r_0}\phi\mu\,\theta
           \big(\mathcal A\theta+\tfrac12\mathcal A K\big)\,\frac{dr}{r}\,dvdy,
 \qquad \mathcal A u=r^{-1}\int_0^r u(s)\,ds .
 \tag{27}
\]
这里按分部后的符号记录，因 $H_r=2\theta+K$ 且 $H(0)=0$。对每条竖线，Jensen 与 Fubini 精确给
\[
 \int_\epsilon^{r_0}|\mathcal A u|^2\,\frac{dr}r
                     \le\int_0^{r_0}w_\epsilon |u|^2\,dr .
 \tag{28}
\]
由 $\mu/\mu_0\to1$ 一致，缩小 $r_0$ 后 (27) 的纯 $\theta$ 项代价至多 $(1+\delta_0)\int w_\epsilon\phi\mu\,\theta^2$，$\delta_0$ 可任意小。左侧 $|B|^2+\theta^2\ge\tfrac32\theta^2$，这就有严格余量。

其他各项逐一核对。任一固定光滑紧支 $\psi$ 均有
\[
       D_\epsilon^{-1}\int w_\epsilon\mu\,\theta\psi\longrightarrow0.
\]
确实 $\mu\theta=\partial_v\mu-H\partial_r\mu/2$，首项按 $v$ 分部用 $\partial_v\mu_0=0$，次项由一维 Hardy 的 $\|H/r\|_2\le2\|H_r\|_2$ 给分子有界。这也处理 (26) 分部的 $\phi_v$ 项。对 $\Delta_q H$ 按 $y$ 分部两次，所得积分由 $\int |H/r|(1+|\partial_yq|)$ 控制，分子仍有界。两个 $K$ 项先用 Cauchy 吸收，强收敛给 $\int w_\epsilon\phi\mu |K|^2=O(1+D_\epsilon)$，(28) 处理平均项。由此
\[
           \int w_\epsilon\phi\mu (|B|^2+\theta^2)=O(1+D_\epsilon).
\]
在稍大内块亦成立。归一化以后 $\mu\theta$ 的径向平均就弱 $L^2$ 趋于零。因 $K,\mathcal A K$ 都强 $L^2$ 趋于同一固定函数，两个混合项除以 $D_\epsilon$ 也趋于零。去掉 $r<\epsilon$ 对固定函数配对的影响由该段权质量一及 Cauchy 保证。再用一次严格余量，得
\[
              D_\epsilon^{-1}\int w_\epsilon \phi\mu |B|^2\to0 .
\]
最后 $\partial_v q=2q B+H\partial_r q/2$，后一项仍有 Hardy 界，故归一化平均的 $\partial_v q$ 分布趋零。连续性给 $\partial_v q_0=0$。∎


**命题 8.2。** 在 (23) 中若 $H$ 与 $y$ 无关，则可完全去掉 (25)。更一般地，只须对几乎每个 $y$，在每个紧 $v$ 区间上 $\sup_{0<r<R}|\Delta_q H|$ 的 $L^1_v$ 范数随 $R\to0$ 趋零。

固定 Fubini 好的 $y$。由 (24)，$K$ 由一个 $L^1_v$ 函数控制，$\ell$ 沿 $r$ 非增，故
\[
 \sup_{r<r_0} |H\ell|
 \le C\|H_r\|_{L^2_r}\|\ell\|_{L^2_r}+C\sup |H|\,|\ell(r_0)|
 \in L^1_v .
\]
正部用 $\sqrt r\,\ell_+(r)\le\|\ell\|_{L^2_r}$。令 $s=\int_0^r\mu(p,v,y)\,dp$，则沿 $L$ 的曲线有
\[
 Ls=-\tfrac12\int_0^r\mu(K+2H\ell)\,dp .
\]
因 $\mu$ 一致正且有界，Gronwall 保证这些投影曲线从固定 $v$ 的充分小初值出发可双向走满所取时间窗，且 $r$ 一致趋零。沿线 $\theta=d\log\mu/dv$，故 $H_r=K+2\theta$ 在任一子区间的有号积分有统一界。取正积分因子 $a$ 使 $a'/a=H_r/2$，则 $a,a^{-1}$ 一致有界，
\[
                   (a\theta)'=-a |B|^2-a\Delta_q H/2 .
\]
另一方面 $\theta$ 在任一子区间的积分一致趋零，由 $\mu$ 的端迹与 $v$ 无关。这迫使每个内窗的 $a\theta$ 一致趋零，因为正值可传向左、负值可传向右，所付误差趋零。因此 $\int |B|^2dv\to0$ 于内窗。沿线 $dq/dv=2qB$，令初值趋零得 $q_0$ 恒定。最后用连续性推至每个 $y$。∎

### 第六轮停点

§§3–6 给出双侧短缺口比较及其带内应用。§7 与 R3-G 重叠。§8 的无剪切结果限于 (23) 与命题各自的附加条件。下一步可研究 $K$ 的强迹条件、允许屏幕平移和不用适配图时的替代，以及如何用真实扰动破坏由面积传到剪切的限制。负责人 06:59:11–07:59:11 UTC 主攻。§8 末段轮界前推导，跨界保存，不重计。
