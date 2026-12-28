# R8 负责人　实际物理零面上终时可异的仿射截断

UTC 2026-12-27 18:44–19:14。按[原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)。只在光滑物理侧计算。接 [R7-L §5](R7-L.md) 的极大变频，审视时先试以原片零相体积排除。归一化光流有三次频率因子，极端红移本身会降低原片上反推到的相体积，单靠 Liouville 不起矛盾。故转向逆锥上真实走过的仿射长。主攻 [R14-F §§1–2](../OP56-025-GPT标准轮-20261227/R14-F.md) 已能处理正面积母线共终值。本稿不取共同终值，也不在原图上求联络迹。

## 1　可用的物理片及原始预算

取物理未来无尽曲线的过去 $P$，$H=\partial_M P$。沿用 [主攻 R13-F §1](../OP56-025-GPT标准轮-20261227/R13-F.md) 的有限时钟 $\tau$，可取紧初影有限原年龄的 $d(\Sigma,\cdot)$，也可用有早侧余量的有限点时距 $d(o,\cdot)$，只在其严格未来测。取 $H$ 上一片光滑无焦、无重的实际未来零面，初始开屏 $S$ 在正时钟区，$s$ 为仿射时，初始屏在 $s=0$，$k=\partial_s$，待测自 $s=1$ 起。暂假设所有母线都仿射完备，几何支撑只需在下文所取的内紧角盘。各线 $\tau$ 的极限允许不同。

按 [主攻 R2-J §4](../OP56-025-GPT标准轮-20261227/R2-J.md) 在等 $s$ 截面用角标 $y$，屏度量 $\gamma$，面积比 $J$，$M=J\gamma^{-1}$，$\rho=\sqrt J$，$\theta=2\rho'/\rho$。取另一个未来零法向 $l$，$g(k,l)=-1$，记 $\vartheta=\operatorname{tr}\chi_l$，$a_A=-g(\nabla_A k,l)$。于是 $\nabla_k l=a^\sharp$。取
\[
 x=\log s,\quad v=\partial_x\tau,\quad p=d_y\tau\big|_s,\quad
 c=1-\tfrac{s}{2}\theta,\quad \omega=\exp(-C\tau).
\]
角面积元固定 $dA_0$，所有散度对该面积元取。$\rho$ 凹且 $\rho(0)=1$，故完备时 $1\ge c\ge J^{-1/2}$，$J\ge1$。令 $K\Subset S$。R13-F 引理 1 对**任意有限段**的证明直接给
\[
  R(x)=\int_K\omega Jv\,dA_0,\qquad \int_0^\infty R(x)\,dx<\infty.                \tag{1}
\]
确实每条极大类时线在无时序面上至多命中一次，命中换元给 $J\partial_s\tau\,ds\,dA_0$。只须把该引理的共同 $t$ 上限改在各线截断。也可按内紧片穷竭。这里及以下退后或前进一个固定内紧短段均可。

## 2　固定仿射上端的正通量

取 $C$ 为正则区 $N=-\nabla\tau$ 满足 $\operatorname{div}N\le C$ 的常数。原片钟用早段及 Raychaudhuri，点钟用 $3/\inf\tau$。有分布式
\[
 \boxed{\quad
 \partial_x\!\left(\omega J\frac{1+|p|_\gamma^2}{v}\right)
    +c\,\omega J\frac{1+|p|_\gamma^2}{v}
 \ \le\ \operatorname{div}_0(\omega M p)
       +2\omega\,a\cdot M p-\omega Jv\,\frac{\vartheta}{s}.
 \quad}                                                                    \tag{2}
\]
特别是最上面的时间通量始终非负。测的是 $s$ 常值的截口，不经过 $\tau$ 的逆图角边界。式中 $\vartheta$ 只罚负部。

**证明。** 先在时钟光滑处算。写 $E=\partial_s\tau$，则
\[
 N=\tfrac12 A k+E l-p^\sharp,\qquad A=(1+|p|_\gamma^2)/E .
\]
由 Hessian 对称，
\[
 \operatorname{div}N=\partial_s A-2\langle a,p\rangle_\gamma
                    +\theta A/2+ E\vartheta-\Delta_\gamma\tau .
\]
首两项为 $-2g(\nabla_kN,l)$。乘 $J\omega$，在角散度中带入 $\omega$，所得 $C\omega |p|_M^2$ 及 $C\omega J$ 之和与 $\partial_s\omega$ 所给项恰抵。最后 $\omega JA/s=\omega J(1+|p|^2_\gamma)/v$，给 (2)。

为覆盖极大割迹，在任一内紧块上 $\tau$ 限制于零面局部半凸，$E$ 在正上下界间，均可依内紧块。极大线终向紧性来自内紧端点、全局双曲及固定源。用自极大线最后一段的起点作下支撑，在任一二阶展开点，支撑的二阶形式不超过 $\tau$ 的。可取末段固有时统一正下界，支撑在端点光滑，内移起点已留割前余量，点源比较给同一个放大的 $C$。在 $s,y$ 变量，未乘正权的 $\partial_s A-\Delta_\gamma\tau$ 对方向 $(\lambda,\zeta)$ 的主符号为
\[
      -\lambda^2/E^2-|\zeta-(\lambda/E)p|_\gamma^2 .
\]
故从下支撑换回展开点的不等式方向正确。半凸函数 Hessian 奇异部为正半定矩阵测度，BV 链式在跳处对连接两个梯度的线段积分此负定符号，沿线仍有 $E>0$；其余奇异部同号。因此 (2) 成立。也可直接以局部半凸梯度的 BV 链式作光滑系数分部。$\square$


## 3　终值不齐时的长度障碍

**定理 1。** 令 $0\le\eta\in C_c^1(\mathrm{int}\,K)$ 非零。取任意光滑正非减函数 $w(x)$，写 $\nu=w'/w$。定义
\[
 \begin{split}
  B(x)&=\int_K\eta\,\omega J\sqrt{c+\nu}\,dA_0,\\
  q(x,y)&=\frac{|\eta a-d\eta|_\gamma^2}{c+\nu}
           +\eta^2\,\frac{\vartheta_-}{s} .
 \end{split}
\]
在 §1 的实片上必有
\[
 \boxed{\quad \int_0^\infty {B(x)\over\sqrt{w(x)}}\,dx<\infty
  \qquad\text{若}\qquad
 \int_0^\infty\int_K \omega Jv\,\frac{q}{w}\,dA_0\,dx<\infty .\quad}             \tag{3}
\]
特别若 $q\lesssim w$ 则前式必须成立。可把 $|\eta a-d\eta|_\gamma$ 换为所需方向的光学量，不必先控屏幕最大轴。全程的精确上界在 (4)。

证明。用 $\eta^2/w$ 测 (2)，时间分部产生 $\nu$，角交叉项是 $2\omega\eta(\eta a-d\eta)\cdot M p$。用完整的 $(c+\nu)\omega\eta^2 |p|_M^2/v$ 作平方项，右边正好剩 $q$。设
$F(x)=\int\eta^2\omega J(1+|p|_\gamma^2)/v\,dA_0$，得几乎处处起止点 $x_0<X$ 上
\[
 \frac{F(X)}{w(X)}+\int_{x_0}^X\frac{B^2}{w R}\,dx
 \le \frac{F(x_0)}{w(x_0)}
      +\int_{x_0}^X\int_K\frac{\omega Jv q}{w}\,dA_0\,dx .                     \tag{4}
\]
时间项保留的 $1/v$ 用 Cauchy 和 (1) 即给左式。再与 (1) 用一次 Cauchy，得 (3)。可以用分段光滑连续非减权。$\square$

**例 1，慢变化。** 若在某内盘可取
\[
 \frac{\|\gamma^{-1}\|_0+|a|_\gamma^2}{c}
           +\frac{\vartheta_-}{s}
             \ \lesssim\ (1+\log s)^2[1+\log(1+\log s)]^2                    \tag{5}
\]
便不可能整片仿射完备。取右端作 $w$，则 $B\gtrsim1$，(3) 左边发散。可以继续迭代对数。这里 $\|\gamma^{-1}\|_0$ 是用初盘度量比较的最大特征值。也可仅需 (3) 中按实际 $d\tau\,dA_s$ 积分的条件。对无扭或法联络受控的有界屏幕，这排除的是**任意小开盘**，不用在 $\tau$ 末端同值、最早点有正测母线或大盘宽度。即使 $\tau$ 只趋向处处不同的上限也一样。

**例 2，增长的屏幕。** 设某盘上有
\[
 \int_K\eta J(s)\,dA_0\gtrsim s^j,\qquad
 |\eta a-d\eta|_\gamma^2+\eta^2\vartheta_-/s
       \lesssim s^{2j}(1+\log s)^2,\qquad j>0.                                \tag{6}
\]
亦排除整片完备。取右端作 $w$，此时 $c+\nu\ge2j$，故 (3) 左端至少有对数发散。即使 $c\downarrow0$ 也不罚。初屏截断项在 $j\ge(\sqrt 2-1)/2$ 自动合格，由 [R13-F (18)](../OP56-025-GPT标准轮-20261227/R13-F.md)。在 $1/5\le j\le(\sqrt2-1)/2$ 且 $J\lesssim s^j$ 时也自动合格，由该稿 (19)、(22)
\[
   \|\gamma^{-1}\|_0^{1/2}
        \lesssim s^{(\sqrt{j(2-j)}-j)/2}\le s^j .
\]
此处仍需法联络和另一膨胀的相应控制。不能由单独 $\operatorname{Ric}=0$ 宣称这两项都满足 (5) 或 (6)。


## 4　第二个通量。用真空交叉聚焦删去另一膨胀的点态要求

这里仍然不用同一终值。先从 (2) **去掉** $\omega$，在右侧放回 $CJ$。再除以 $v$。这个乘法会使角散度落到未知的一阶导数上，恰好和左侧一个时间导数抵消。记
\[
 u=1/v,\quad h=p/v,\quad
 \mathcal G=Ju^2+|h|_M^2,\qquad |b|_M^2=b\cdot M b .
\]
有分布不等式
\[
 \frac12\partial_x\mathcal G+\mathcal G-s\,h\cdot M\chi h
 \le CJu+\operatorname{div}_0(M h)+2a\cdot M h-\frac{J\vartheta}{s}.            \tag{7}
\]
这里 $\chi$ 取对余向量的形算子。光滑处令 $H_0=J+|p|_M^2$，用
\[
  u\partial_x(H_0 u)=
     \tfrac12\partial_x(H_0u^2)
      +\tfrac12 u^2(J_x+p\cdot M_x p)+u^2 p\cdot M d_yv,\qquad
  u\,\operatorname{div}_0(Mp)=\operatorname{div}_0(Mh)+u^2 p\cdot M d_y v .
\]
由 $M_x=2(1-c)M-2sM\chi$ 即得。在割迹处可直接对 (7) 左侧减去散度的复合通量用 §2 同样的 BV 链式。主符号是未加权一阶通量的主符号乘 $u>0$，包括沿跳段每个中间梯度。这里不把不连续乘子直接和奇异测度相乘。

用同一 $\eta$ 记
\[
 \begin{split}
 G(x)&=\int\eta^2\mathcal G,\quad Z(x)=\int\eta^2 J\vartheta/s,\quad
 D(x)=\int\eta^2 J,\quad R_0(x)=\int\eta^2 J v,\\
 A(x)&=\int|\eta a-d\eta|_M^2,\qquad
 K_\eta(x)=\int\big(\eta^2 J K_{\gamma}+|d\eta|_M^2\big),\\
 \lambda(x)&=\sup_{\operatorname{supp}\eta}
           \max(0,\lambda_{\max}(s\chi)).
 \end{split}
\]
以上积分均用 $dA_0$。真空交叉聚焦方程是
$\partial_s(J\vartheta)=-J K_{\gamma}+\operatorname{div}_0(Ma)+|a|_M^2$，见 R2-J (12)。据此有
\[
 \begin{split}
 G'/2+(1-\lambda)G+ Z
       &\le C\sqrt{D G}+2\sqrt{A G},\\
 Z'+Z&= A-K_\eta,\qquad
 D^3\le G R_0^2,\qquad \int_0^\infty R_0\,dx<\infty .                          \tag{8}
 \end{split}
\]
第二式连角截断依旧精确。第三式为相对于 $\eta^2 JdA_0$ 的 Hölder。闭屏上 $\eta=1$ 时 $K_\eta$ 恰是恒定的 Gauss–Bonnet 积分。开片只需其**有号积分上界**，不用曲率绝对值积分。也可借二维移动标架将该积分只落在角截断变化处。

**定理 2。** 在 §1 条件下，下列各式不能同时成立于某个内盘，或某个闭屏，$j\ge0$，$\delta>0$，$C_1$ 固定。
\[
 \begin{gathered}
 D(x)\ge c_* e^{jx},\qquad
 A(x)+(K_\eta(x))_+
   \le C_1 e^{3jx}(1+x)^2,\\
 \int_X^{X'}\lambda(r)\,dr
      \le (1+3j/2-\delta)(X'-X)+C_1
                          \quad(0\le X<X').                                    \tag{9}
 \end{gathered}
\]
第二项也可只对从 $x$ 到 $x+1$ 的积分成立，或把右侧 $(1+x)^2$ 增至 $(1+x)^2(1+\log(1+x))^2$。

证明。由 (8) 的精确第二式，$Z_-(x)$ 不超过
\[
     e^{-x}|Z(0)|+\int_0^x e^{r-x}(K_\eta(r))_+\,dr .
\]
在第一式右侧用 Young 吸收任意小倍 $G$，余下 $C_\delta(A+D)$。逐点由 $1\le\epsilon/v^2+C_\epsilon v$ 得 $D\le\epsilon G+C_\epsilon R_0$，故 $D$ 不需独立上界。置 $Y=e^{-3jx}G$，得到
\[
 Y'+(2+3j-2\lambda-\delta)Y
     \le C_\delta e^{-3jx}(A+R_0+Z_-).
\]
积分因子核从 $r$ 到 $x$ 至多 $C e^{-\delta(x-r)}$，因为 (9) 对全体子区间成立。由指数卷积和 (1)，对几乎处处充分大的 $x$ 有 $Y\lesssim (1+x)^2$，使用放宽的对数版则在右端多相同因子。(8) 迫使 $R_0\gtrsim1/(1+x)$，放宽版再除 $1+\log(1+x)$，两者均违反 (1)。$\square$

例子。闭屏上 $s\chi$ 的最大特征值一致小于 $1$ 且 $L^2(dA_s)$ 法联络至多按 $\log(2+s)$ 增长，取 $j=0$ 即得排除；面积可无上界，另一零膨胀及角曲率均无需点态控制。取 $j>0$ 时 (9) 允许某方向伸长快于一次幂，平均的条件是对各个角标取最大值**之后**才积仿射对数时。不能换成逐线 Raychaudhuri。


## 5　去掉对所有角先取最大值的形算子条件

这里给一个不需要逐面控 $\lambda$ 的版本，改为看角导数。适用于整个闭屏，也适用于不跟踪角边界的内盘。令 $m=s\theta/2$，$n=s|\widehat\chi|/\sqrt2$，点表示 $d/dx$。Raychaudhuri 给
\[
     \dot m=m-m^2-n^2,\qquad
       \lambda_{\max}(s\chi)=m+n,\qquad (\log J)^{\cdot}=2m .
\]
取 $j\ge0$，固定角截断 $\eta_0\ge0$，现在改用
\[
     \eta_x(y)=\eta_0(y)e^{3m(x,y)/2}
                           \big(e^{jx}/J(x,y)\big)^{1/4}.
\]
在 $\eta_0>0$ 处逐点有
\[
 \lambda_{\max}(s\chi)+\partial_x\log\eta_x
    =2m+n-\tfrac32(m^2+n^2)+j/4\le 5/6+j/4 .                                 \tag{10}
\]
在 $\eta_0=0$ 处将式子乘 $\eta_x^2$ 即可。这个选权是为 (7) 的时间导数所作，只加在通量上，不改变仿射标号。

**定理 3。** 若 $c_*s^j\le J\le C_*s^j$，则以下条件在仿射完备片上不可能同时成立。面积比较只需在 $\operatorname{supp}\eta_0$ 上。设 $b(x)=(1+x)^2(1+\log(1+x))^2$，
\[
 \begin{split}
  A_{\eta_x}(x)&\lesssim e^{3jx}b(x),\\
  \int_0^x e^{r-x}(K_{\eta_x}(r))_+\,dr &\lesssim e^{3jx}b(x) .                \tag{11}
 \end{split}
\]
第一行也只需单位窗积分的上界。$\eta_0$ 为盘内非零光滑截断。记号同 (8)，第二行用的是**冻结当前角权**在过去截面的积分。

证明。由于 $0\le m\le1$，$\eta_x\asymp\eta_0$，(1) 与 $D\gtrsim e^{jx}$ 均保留。取 $G$ 中的角权为 $\eta_x$ 时，左边求导多出的项从 $1$ 中扣去 $\partial_x\log\eta_x$，故 (8) 第一式中的 $\lambda$ 可取 $5/6+j/4$，满足 (9) 最后一行。估 $Z$ 不能径直给它的演化添加无号的 $\partial_x\eta_x$。固定当前 $x$，在整段 $[0,x]$ 上将 (8) 第二式用于同一个 $\eta_x(y)$，于是
\[
 Z_{\eta_x}(x)\ \ge\ -Ce^{-x}-\int_0^x e^{r-x}(K_{\eta_x}(r))_+dr .
\]
初项只用角权零阶上界。定理 2 的末段证明适用。$\square$

**一组易读的条件。** 若 $J\asymp s^j$ 且在初坐标中 $a,d_y m,d_y\log J$ 均一致有界，$\int_{\operatorname{supp}\eta_0}(K_\gamma)_+dA_s\lesssim s^{3j}b(x)$，则对任意 $j\ge1/5$ 即落入 (11)。确实由 R13-F §4 的短轴估计及 §3 例 2，
$\|M(r)\|\lesssim e^{3jr}$，而所有冻结角权一阶有界。若 $0\le j<1/5$，只要另有 $\int_K\|M\|\,dA_0\lesssim s^{3j} b(x)$ 也相同。允许 $d_y m,d_y\log J,a$ 同时按 $b(x)^{1/2}$ 增长时，前一情形仍成立，后一情形需对 $\int_K\|M\|$ 去掉 $b(x)$。这两种判据均没有要求另一膨胀 $\vartheta$ 的上界或下界。


## 6　真正接收事件的逆锥。长短不一的射线同时估，角权可随事件变

这是 (2) 的另一用法，直接接 [主攻 R14-F 续 (F15)](../OP56-025-GPT标准轮-20261227/R14-F-续.md)，不需物理面 $H$ 上有任何仿射完备片。

设 $q_*$ 是原侧内点的接收事件，$\mathcal N\subset\partial I^-(q_*)$ 取正则逆点锥上的初屏 $S$ 及从它到 $q_*$ 的全部母线，初屏可断开。取 $\eta\in C^1_c(S)$，$0\le\eta\le1$。各线仿射长 $L(y)>2$，穿过 $s=1$ 的内短段有统一正则几何。钟如 §1，所用整锥在 $P$ 和该钟一致正值区内。只要求 (1) 的右端上界和 $F(0)$ 一致有界，后者可在 $s=1$ 的一个固定小时段上取平均上界。现在 $0<x<\log L(y)$；$J$ 在最后可趋零，仍有 $c\ge J^{-1/2}$ 及 $\rho(s)\ge 1-s/L$，因 $\rho$ 凹且 $\rho(0)=1$。取 §3 任意权 $w$，$w(0)=1$，记
\[
 \begin{split}
 \mathcal C_{q_*}(\eta,w)
   &=\int_S\int_0^{\log L(y)}
         \frac{\omega Jv}{w(x)}
            \left(\frac{|\eta a-d\eta|_\gamma^2}{c+\nu}
                      +\eta^2\,\frac{\vartheta_-}s\right)\,dx\,dA_0,\\
 \mathcal L_w(L)&=\int_0^{\log(L/2)}\frac{dx}{\sqrt{w(x)}} .
 \end{split}
\]
则有
\[
 \boxed{\quad
  \left(\int_S\eta(y)\mathcal L_w(L(y))\,dA_0(y)\right)^2
                         \lesssim 1+\mathcal C_{q_*}(\eta,w) .\quad}             \tag{12}
\]
常数独立于 $L$ 的上下振幅、$\eta$ 的角导数和 $q_*$，只用上述共同界。$\mathcal C$ 是实际曲面上的量，右边允许无穷。

**证明。** 在 (2) 的测试中另乘 $\zeta(\tau)$，非负非增，近 $\tau(q_*)$ 截零。因 $\tau$ 在每条实射线上严格增加到 $\tau(q_*)$，测试在 $\operatorname{supp}\eta$ 上远离锥顶。导数项移到左侧恰给
\[
 -\frac{\zeta'(\tau)}{w}\eta^2\omega
      \left[J(1+|p|_\gamma^2)-p\cdot M p\right]
   =-\frac{\zeta'(\tau)}{w}\eta^2\omega J\ \ge0 .
\]
这一项不能只对 $x$ 求导而漏掉角向。丢弃后如 (4) 配平方，以 $\zeta\uparrow1$，在全段得 $\int\eta^2\omega J(c+\nu)/(vw)\lesssim1+\mathcal C$。和 (1) 作 Cauchy，再限于各自前半段，那里 $J\sqrt c\ge J^{3/4}\ge 2^{-3/2}$，即得 (12)。若从短段平均开始，$\mathcal L_w$ 少掉的有界常数由共同初面积上界支付。$\square$

**用于实际横盘。** 保持 [R9-F §4](../OP56-025-GPT标准轮-20261227/R9-F.md) 的起始横盘 $Y$ 和 [R14-F 续](../OP56-025-GPT标准轮-20261227/R14-F-续.md) 同一批有限原年龄接收者。对几乎每个实接收事件 $q_*=q(b,h)$，几乎每个 $y\in Y$ 的来源在逆锥正则支上。横盘面积与初屏面积可比，源面按固定类时场归一。可在各自正则支稍向未来作一次统一的内移，以保证起始预算。说明如下。

* 初始小盒的横截、频率和短时流控制一致。对每个源点沿实际来线先走公共短段，到稍后一个固定光滑局部类空截面。所用点离源及接收事件各有固定内段。截面上从同一条线前后取近邻点，两张短光锥从两侧支撑该真实逆锥，在固定盒内给截线二基形统一界。实锥为无时序面，两个支撑的方向由线的前后关系给出。截面缩小时可用有限个盒并作不交选取。
* 初面到内移截面的屏面积比先有统一正下界，因为 $J_{\rm old}(s)\ge(1-s/L_{\rm old})^2$，只用 $L_{\rm old}$ 充分大者。在新截面按其单位法向再归一，和先前定标相差固定倍率。新截面总面积有上界，所用截面可再给一段正则领。事实上由于同一较早标号上的前段余量，在这张截面上每点有统一大小的向一侧的切球；有限方向分组后为 Lipschitz 图的一部分，如 [R9-F §3.3](../OP56-025-GPT标准轮-20261227/R9-F.md)。也可在一固定紧盒中用 (1) 和短段上 $v,J$ 的下界估计面积。
* 把公共短段之一重标为 $s=1$。二基形界及按截面法向定标给 $k$ 的角一阶界。故短段的 $J,\gamma$ 有双边界，$\tau$ 的内紧 Lipschitz 界和正频率下界给 $F(0)$ 一致上界。锥的其余部分完全保留。不同射线内段无交，$S$ 可取包含相应正则射线的开片，角权的代价已记在 $\mathcal C$ 中，不要求统一正则盘半径。

特别取 $w=1$。在无共同响应的正测批次 $B'$ 上，[R14-F 续 (F15)](../OP56-025-GPT标准轮-20261227/R14-F-续.md) 取 $\beta=0$，对二进 $d\downarrow0$，按 $db\,dh/d$ 几乎全部 $d/2<h<d$ 的接收事件，除 $o(1)$ 面积横盘外均有 $L_{\rm old}\ge d^{-1/7}$。用该稿的逐 $(b,y)$ 结论再作 Fubini 和 Markov 即可。于是在内移屏上有固定正面积 $S_{\rm long}$ 由这些线组成。对每一此类事件，**所有**满足 $\int_{S_{\rm long}}\eta\,dA_0\ge c_0>0$ 的权，无论怎样随事件选取，均满足
\[
                  1+\mathcal C_{q_*}(\eta,1)
                       \ \gtrsim_{c_0}\ \log^2(1/d).                           \tag{13}
\]
常数可统一选择。故若每个可能的正测无响应子集上都能在一列相对正份额的真实事件中取得这样的权、使费用为 $o(\log^2(1/d))$，便得到共同响应。结论也允许直接检验对这些权的下确界。这里没从原题得到低费用的权。即使得到共同响应，绝对真空改动和原 $X$ 泛型破坏仍另有缺口。


## 7　达到对数平方量级时，必须有一整段有序的实际终止法线

这一节取紧初影、有限原年龄，$\tau=d(\Sigma,\cdot)$，不要求 $P$ 极小。记从原始初面出发的单位正法线 $N_z$ 及其初面 Jacobi 体积 $j_z$。令 $\mathcal D$ 为如下初足。该法线在 $P$ 中至实际有限寿命 $e(z)$ 都严格割前，在 $M$ 内无未来端点。置
\[
 \nu(dz)=\mathbf1_{\mathcal D}j_z(e(z)-)\,dV_\Sigma(z),\qquad
 Q_z=I^-_M(N_z).
\]
因 $\sqrt[3]{j_z}$ 凹及初影有紧包，$\nu$ 是有限测度。每个 $Q_z$ 的原年龄上确界恰为 $e(z)$。本段按严格过去集包含排序。

**定理 4。** 设 $q_i\in P$ 取在一条共同过去为 $P$ 的类时接收者上，沿线严格递进且共尾。取 §6 所述同一紧源盒内移后的正则逆锥，$L_i$ 可变，$R_i\uparrow\infty$。假定对某 $a_0>0$ 和一列变化的角权 $\eta_i$，
\[
 \int_{\{L_i\ge\exp(a_0 R_i)\}}\eta_i\,dA_{0,i}\ge c_0>0,\qquad
      1+\mathcal C_{q_i}(\eta_i,1)\le C R_i^2 .                                  \tag{14}
\]
则存在一个正长度固定原年龄区间 $I$ 和非零路径测度，几乎每条路径在几乎所有 $t\in I$ 对应真正 $\mathcal D$ 中的标号 $z(t)$，满足
\[
 e(z(t))=t,\qquad Q_{z(t)}\subsetneq Q_{z(t')}\subset P
                   \quad(t<t'\ \text{均在该路径的全测时刻集}).                 \tag{15}
\]
路径测度乘 $dt$ 在标号上的占用被 $C'\nu$ 支配。等价地可把 $\nu$ 按 $e$ 对 $dt$ 分解，几乎每个时刻都有同样正量的标号可按路径次序配对。这里使用其对 $dt$ 绝对连续部分的纤维，未给单个指定时刻的结论。特别若不存在这种链，(13) 右端的固定倍数须沿实际选取改为趋向无穷的倍数。

**证明第一步，抽固定的年龄窗。** 总初面积一致有界，故在长线中可留 $\eta_i\ge c_1$、初面积至少 $c_1$ 的集合。取固定
$0<a<b<b'<a_0$。在 $aR_i<x<b'R_i$ 有 $\rho\ge1-o(1)$，$cJ\ge\rho$。由 §6 证明的取上限以前一步，
\[
       \int_{\rm 留线}\int_{aR_i}^{b'R_i}
                     \frac{cJ}{v}\,dx\,dA_{0,i}\le C R_i^2 .                  \tag{16}
\]
再留固定正面积的线，使每线该积分 $\le C'R_i^2$。Cauchy 给每条线在 $[aR_i,bR_i]$ 上的钟增量至少 $c_2>0$。同时 (1) 可使所留线的 $\int Jv\,dx$ 一致有界。于是 $\int_{aR_i}^{b'R_i}J^{3/4}dx\le C R_i$。在任一早于 $bR_i$ 的正仿射时，面积平方根均不超过稍后段 $[bR_i,b'R_i]$ 上任一值的两倍，因可向 $L_i$ 画弦。故 $J$ 在整个较早前缀还有一致上界。钟值落在固定有界区，按有限网选子列并留固定正面积，获得共同的非退化闭子窗 $I$，其每次穿越都在 $[aR_i,bR_i]$。可取 $\sup I<\sup_P\tau$。

**第二步，记录实际过去。** 用时空可数稠密集的严格过去成员位作为编码 $\beta$，在开过去集上按位序等同包含。在每根所选射线上以时钟参数 $t\in I$ 记光线事件 $q_i(y,t)$。它的每一位关于 $t$ 非减。取 $dA_{0,i}(y)$ 推至这些编码路径，路径空间取各位单调示性函数在 $L^1(I)$ 中的可数乘积，故紧。子列得到正质量极限。任一连续柱函数关于 $t$ 的积分都是路径空间上的连续测试。

实锥上按 $dA_{0,i}\,dt$ 计的时刻与过去位占用被
\[
 C\,(t_i(z),\beta(N_z(t_i(z))))_{\#}
     \big(\mathbf1_{\{\text{在所取段命中}\}}\,
                          j_z(t_i(z))\,dV_\Sigma(z)\big)                        \tag{17}
\]
支配。用 $J\ge1/4$ 及 [主攻 R12-F (4)](../OP56-025-GPT标准轮-20261227/R12-F.md) 的极大法线穿面式即可。各法线至多命中一次，$t_i$ 是该次命中的原年龄，选择点处的多支不减少上界。可对各个锥分别略去零测例外。

若某 $z$ 有无穷多次这样的命中，则这些命中逃出所有物理紧集。否则紧源、紧命中及整体双曲将实段限制于固定因果紧块，初速在紧窗，仿射长度一致有界，与 $s\ge e^{aR_i}$ 矛盾。按同一法线的命中时刻随共尾序列递增，$t_i$ 必沿命中子列趋向其物理寿命；若能过极限时刻，末段即留在内紧块。更早时刻全在 $P$ 且极大割前，故 $z\in\mathcal D$。每一成员位都趋向 $\beta(Q_z)$ 的对应值。由初影紧包、$j_z$ 统一上界及对非负连续测试取上极限，(17) 的极限上界是
\[
                   C\,(e,\beta(Q_\cdot))_{\#}\nu .                           \tag{18}
\]
同一结论允许逐锥任意删线，未假定随 $i$ 选取同批角标。

极限路径的占用因而被 (18) 支配。沿 $(e,\beta(Q_\cdot))$ 分解 $\nu$ 即可给几乎每个路径时刻取实际初足。若需要一同可测的标号路径，可在路径空间添一个均匀变量，用标准 Borel 概率核的随机化，在所有时刻用同一变量抽上述条件分布。取各成员位的单调代表，Fubini 和可数交保证每条典型路径在全部好时刻有序。不同年龄使包含严格，证毕。$\square$

与 [本组 R2-C §5](R2-C.md) 的无界年龄链不同，这里起因是**有限年龄**内的正则逆锥具有至多二次对数费用。若要用于 (13)，取 $R_i=\log(1/d_i)$，沿同一接收者抽取。若在联合测度正份额上有共同上界，沿二进列用 Fatou 的上极限版即可选到这样的接收者；选择事件可先用可测的权，或在每张正则锥上用可数内片穷竭及光滑测试逼近。未从原题排除这批有序终止法线。


### 7.1　同一批实段上的形变补充

在 §7 第一步所留的每根线上，$J$ 在 $1\le s\le e^{bR_i}$ 有共同双边界，且
\[
       \int_1^{e^{bR_i}} s|\chi|^2 ds\le C .
\]
确实 $\theta'=-|\chi|^2$，早段有 $\theta(1)\le2$，晚端有 $\theta(s)\ge-2/(L_i-s)$，余项是首尾面积比的对数。因而平行屏中任一 Jacobi 标架 $A$ 在这段上满足
$\|A(s')A(s)^{-1}\|\le \exp(C\sqrt{|\log(s'/s)|})$。还可在固定短的对数长度内删去相对趋零的 $x$ 区间，使余下的所有这种局部比值趋于恒等，理由是对 $|s\chi|^2$ 用上式和滑动平均。这里仅断言对数仿射参数意义的份额，不能直接换成 (15) 中的原年龄份额。

**R8 停点。** 相对于共尾或全锥光滑的旧条件，(12)–(18) 允许不齐终时和变长实锥。$\mathcal C$ 中的真实角权、法联络及另一膨胀仍可能昂贵。没有证明这些量从原题取到上界，没有原 $X$ 的泛型结论或反例。
