# R9 C　实锥至顶的伸长下界与整开盘逆长度矩

UTC 2026-12-27 19:14–19:44，按[原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)保留所有初始拓扑、完整加权光滑真空空间 $X$、双向 Baire 剩余及连续非退化且联络局部平方可积的开延拓。接 [R8-L §§6–7](R8-L.md)，本稿全在光滑物理侧。先对一张实锥从头作局部计算。最后区分对偶无响应、相对改动及原题所需的绝对破坏。

## 1　钟与正则光锥

从内紧初屏 $S$ 发出真实光滑无焦无重零面的一块，未来仿射时 $s=0$ 在 $S$，速度 $k$，终长 $L(y)$ 可变化。不要求所有角度有统一光滑半径。记初始角标 $y$，屏度量 $\gamma$，$J=dA_s/dA_0$，$M=J\gamma^{-1}$。可取 [R8-L §6](R8-L.md) 的实接收事件过去锥，$S$ 在紧源内移后，后续允许换起始截面。假定钟 $\tau$ 取原年龄或正区的点时距，整段有一致上界 $T$，起段有共同正下界。先要求钟沿所用锥光滑，$N=-\nabla\tau$ 单位未来类时，$\Theta=\operatorname{div}N\le C$。后面另给处理割迹的解释。

用 $t=\tau$ 代替 $s$，写 $s=f(t,y)$，则
\[
 E=k\tau=1/f_t,\qquad r=\partial_t=f_t k=N+n,\qquad
 \ell=(N-n)/2,\qquad \kappa=\partial_t\log f_t,\qquad
 \nabla_r r=\kappa r .
\]
$n$ 在 $N^\perp$ 内为单位向量。$t$ 切面上定义
\[
 \theta=\partial_t\log J,\qquad
 \vartheta=\operatorname{tr}\chi_\ell,\qquad Y=-J\vartheta,\qquad
 a_A=-g(\nabla_A r,\ell),\qquad K=K_{\gamma(t)} .
\]
特别 $\vartheta$ 用当前归一，和 [R8-L (2)](R8-L.md) 中仿射切片的量不同。角导 $d$ 在固定 $t$ 作，$\operatorname{div}_0$ 对 $dA_0$ 作。两个式子为
\[
 \kappa=\Theta-\tfrac12\theta+Y/J,\qquad
 \partial_t Y+\kappa Y=JK-\operatorname{div}_0(Ma)-|a|_M^2 .
 \tag{1}
\]
第一式用 $N=r/2+\ell$，$\nabla_N N=0$，$g(\nabla_n N,n)=g(\nabla_r N,r)=\kappa$。第二式是非仿射交叉聚焦。可照[主攻 R2-J (12)](../OP56-025-GPT标准轮-20261227/R2-J.md) 的证明，对 $t$ 坐标角标 $X_A$ 有 $[r,X_A]=0,\ \nabla_r\ell=a^\sharp-\kappa\ell$，故比仿射版在 $\partial_t(J\vartheta)$ 多 $-\kappa J\vartheta$。

## 2　不要求任何法联络上界的乘子

取光滑 $G\ge0$，$G(z)=0$ 于 $z\le1/2$，$G(z)=1/z$ 于 $z\ge1$，$0\le zG(z)\le1$，可使 $\sqrt G$ 光滑。对 $\lambda\ge1$ 置
\[
 g_\lambda(Y)=\lambda^{-1}G(Y/\lambda),\qquad
 \Psi_\lambda(Y)=\int_0^Y g_\lambda(w)\,dw .
\]
$\Psi_\lambda\ge0$，只在大正值按对数增长。由 (1) 得
\[
 \kappa+\partial_t\Psi_\lambda(Y)
 \le C_+ +\tfrac12\theta_-+\lambda/J+
     g_\lambda(Y)\big(JK-\operatorname{div}_0(Ma)-|a|_M^2\big).
 \tag{2}
\]
事实上未乘 $g_\lambda$ 的项恰为 $(1-Yg_\lambda)\kappa$，$Y\ge\lambda$ 上为零，其余区域用 (1) 第一式。给任意角截断 $\phi$，由分部及平方配方，
\[
 \int \phi^2g_\lambda(-\operatorname{div}_0(Ma)-|a|_M^2)\,dA_0
 \ \le\ \int|d(\phi\sqrt{g_\lambda})|_M^2\,dA_0 .
 \tag{3}
\]
这里可以保留曲率的有号积分，甚至可对
$\mathcal Q_t(w)=\int (JK w^2+|dw|_M^2)dA_0$
整体估上界。没有用 $|a|$ 的积分。

取充分大的 $R>4$，$0\le\eta\le1$ 光滑内支，$\operatorname{supp}\eta\subset\{L>2R\}$。起始钟切面 $t_0$ 可取在共同短领内，$f(t_0,y)$ 有统一正上下界且小于 $\sqrt R$，$f_t(t_0,y)$ 有统一上界，$Y(t_0,y)$ 有统一上界。为简洁先以一致的短领为条件。令 $\chi$ 非负光滑非增，$z\le1/2$ 时为一，$z\ge1$ 时为零。写
\[
   \phi=\eta\,\chi(\log f/\log R),\qquad
   w=\phi\sqrt{G(Y/\lambda)} .
\]
测试只及 $s<R$，截面各量允许随 $t,y$ 变化。设 $A_\eta=\int\eta^2 dA_0$。

**定理 1。** 在以上条件下，
\[
 \boxed{\quad
  A_\eta\big(\tfrac12\log R-C_1-C_2\lambda\big)
       \le\frac1\lambda\int_{t_0}^T\mathcal Q_t(w)\,dt .
 \quad} \tag{4}
\]
特别取 $\lambda=c\log R$，$c>0$ 为只依 $T$ 等短领常数的充分小数，若初面积留有固定正量，则右边未除 $\lambda$ 的积分必须至少为 $\log^2 R$ 量级。$Y$ 的振幅、负大 $\Theta$、法联络和原仿射切面上的角导都没有单独付费。

**证明。** 记 $D=\log f_t+\Psi_\lambda(Y)$，用 (2)–(3) 对 $\phi^2$ 积分。各线 $\rho=\sqrt J$ 凹、$\rho(0)=1$，故 $s\le R$ 时 $\rho\ge1/2$，且 $\int_{t_0}^{t(R)}\theta_-dt\le2\log 2$。后一项用 $\rho'/\rho\ge-1/(L-s)$，不要求 $\rho$ 上界。因而右侧前三项至多 $A_\eta(C+C_2\lambda)$。时间分部后左侧为
\[
 \int\eta^2\left(\int D\,d\pi_y-D(t_0,y)\right)dA_0,\qquad
 d\pi_y=-d_t\{\chi(\log f/\log R)^2\}.
\]
初值有统一上界。以仿射时表示的 $d\pi_y$ 是支于 $[\sqrt R,R]$ 上的概率测度，密度至多 $C/(s\log R)$。因 $\int E\,ds\le T$，
\[
 \int D\,d\pi_y\ \ge\ \int-\log E\,d\pi_y
      \ \ge\ -\log\!\int E\,d\pi_y
      \ \ge\ \tfrac12\log R+\log\log R-C .
\]
这给 (4)。可保留 $\log\log R$，也可把 $1/2$ 换成任意小于一的固定正数，改变 $\chi$ 即可。$\square$

例如以下只列必要费用的一个较粗上界。$I_R$ 表所用锥中 $t\ge t_0,f<R$ 的部分，$I_R'$ 再要求 $\sqrt R<f<R$。则
\[
 \int\mathcal Q_t(w)\,dt\ \lesssim\
 \int_{I_R}\!\left[
     \eta^2 J K_+ + |d\eta|_M^2+
     \eta^2\mathbf1_{Y>\lambda/2}
         \frac{\lambda}{Y}|d\log Y|_M^2\right]dt\,dA_0
 +\frac1{\log^2 R}\int_{I_R'}\eta^2|d\log f|_M^2dt\,dA_0 .
 \tag{5}
\]
这里用 $|(\sqrt G)'(u)|\lesssim u^{-3/2}$ 于 $u>1/2$。允许 $Y$ 本身任意大或任意负；只测大正部的对数角差，且更大时权更小。

### 2.1　割迹处的读法

对一般时钟，(4) 可对右边加如下松弛。对每张实锥先固定 $R,\eta$，将 $f$ 在稍大内紧带上用正核光滑化为 $f_\epsilon$，以三维 $(t,y)$ 变量作。对 $f_\epsilon$ 形成相应的 $r,\ell,\kappa,\vartheta$，其中 $\ell$ 取切面另一未来零法且 $g(r,\ell)=-1$，无需给出环境光滑时钟。若初段时钟光滑，(4) 的右边可取这些表达式的下极限。理由是 (1) 第二式与任何环境延拓无关，第一式所需的
\[
 \kappa+\theta/2-Y/J\le C
\]
乘 $f_t$ 正是[主攻 R9-F (13)](../OP56-025-GPT标准轮-20261227/R9-F.md)。其二阶主部为 $f_{tt}+\gamma^{AB}(f)f_{AB}$，余为光滑系数及有界一阶量组成。由于 $f$ 局部半凹、$f_t$ 在各内紧带有正上下界，该分布不等式经光滑化后至多多出 $L^1$ 范数趋零的正误差。确实二阶导为局部有限测度，连续主系数同卷积交换误差在 $L^1$ 趋零，其余项由有界收敛。有限张图时用分割统一，分割导数项由一阶强收敛抵消。除以 $(f_\epsilon)_t$，(2) 只将误差乘 $[0,1]$ 的因子。可先将测试支撑放在稍宽于 $f\le R$ 的内紧带上，$\epsilon$ 逐锥趋零。此处不保证松弛费用有限。下节直接使用固定仿射切面，无需松弛或初段时钟光滑。

## 3　固定仿射切面上同时消去法联络和另一膨胀

以下重新用 [R8-L §§1、4](R8-L.md) 的**仿射**记号，$x=\log s$，原点在共同内移短段 $s=1$。$\chi,a,\vartheta,K$ 均在固定 $s$ 的角切面求，$d$ 也固定 $s$。置
\[
 v=\partial_x\tau,\quad p=d\tau,\quad u=1/v,\quad h=p/v,\qquad
 \mathcal G=Ju^2+|h|_M^2,\quad Z=J\vartheta/s,\quad
 B=s\chi .
\]
特别 $h=-d_y\log f|_t$，注意取法不同。允许时钟有任意割迹。用该稿 (7) 和交叉聚焦的逐角式，分布意义下有
\[
\begin{split}
 \tfrac12\partial_x\mathcal G+\mathcal G-h\cdot MB h
 &\le CJu+\operatorname{div}_0(Mh)+2a\cdot M h-Z,\\
 \partial_x Z+Z&=-JK+\operatorname{div}_0(Ma)+|a|_M^2.
\end{split}\tag{6}
\]
前式的奇异部由半凸性及复合通量的负主符号判号，见所引 (7)。以下只乘光滑权或其 Lipschitz 极限，故不会把梯度跳值直接与奇异测度相乘。

令 $W\ge0$ 在 $x\ge0$ 的所测正则锥上有紧支（可接触 $x=0$），$w=W-\partial_x W\ge0$，在 $W>0$ 处写 $r=w/W$，这里 $r$ 是标量。$W,w$ 取 Lipschitz 且右端各积分存在。初段可取 $\mathcal G$ 的通常迹，必要时在一个共同短段内选几乎处处好切面。记 $\int$ 默认用 $dx\,dA_0$，初边用 $dA_0$。有
\[
\begin{split}
 &\int (w-\tfrac12\partial_x w)Ju^2+
   \int W\,|a-\tfrac12 d\log W-rh|_M^2 \\
 &\ \le \int_{x=0}(w\mathcal G/2-WZ)+C\int wJu
       +\int (WJK+|d\sqrt W|_M^2)\\
 &\qquad+\int W\left\{
    r\,h\cdot MBh+\tfrac12(\partial_x r+r^2-r)|h|_M^2
                        -h\cdot M\,dr\right\}.
\end{split}\tag{7}
\]
含 $r$ 的项只在 $W>0$ 读。若有疑义，可先写成 $w,W$ 及导数的分式，再按非零集取极限。

**证明。** 第二式乘 $W$ 分部，把 $\int wZ$ 换成 $\int W(-JK+\operatorname{div}_0(Ma)+|a|_M^2)+\int_{x=0} WZ$。第一式乘 $w$，所有含 $a$ 和角散度的项一起变成
\[
 -W|a|_M^2+(2wh+dW)\cdot Ma-dw\cdot Mh
 =-W|a-\tfrac12d\log W-rh|_M^2+
     |d\sqrt W|_M^2+Wr^2|h|_M^2-Wdr\cdot Mh .
\]
再减去 $(w-\partial_x w/2)|h|_M^2$ 即得。这里必须配成同一个平方，若先对两条方程分别用 Young 就失去下面的小系数。$\square$

### 3.1　三次对数必要费用

令 $X\ge2$，取 $\eta\in C_c^1(S)$，$0\le\eta\le1$，$\operatorname{supp}\eta\subset\{L>2e^X\}$。记
\[
 z=(1-x/X)_+,\qquad W=\eta^2 z^3,\qquad
 w=\eta^2(z^3+3z^2/X),\quad r=1+3/(Xz).
\]
于是 $dr=0$ 是指角导为零，$\partial_x r=3/(X^2z^2)$，且
\[
 w-\tfrac12\partial_x w=\eta^2(z^3+\tfrac92 z^2/X+3z/X^2),\qquad
 \tfrac12W(\partial_xr+r^2-r)=\eta^2(\tfrac32 z^2/X+6z/X^2).
\]
取 $b=(\lambda_{\max}(B))_+$，照旧记
$K_\eta(x)=\int_S(\eta^2JK+|d\eta|_M^2)dA_0$。

**定理 2。** 在共同紧源短领、面积和时钟界下，
\[
 \boxed{\quad
   c A_\eta X^3\le
    C+\int_0^X z^3 K_\eta(x)\,dx
      + C\int_{0<x<X}\eta^2 (b+X^{-1}) |h|_M^2\,dx\,dA_0 .
 \quad}\tag{8}
\]
此处不需知道 $a,\vartheta$ 在长段上的任何正负部或大小。$K_\eta$ 可用有号积分，若为闭屏常权就只有拓扑项。$b$ 也可保留成 (7) 中对 $h$ 的方向二次型。只要求所测角度在两倍仿射截断前仍正则，$q$ 不必是所有射线共同的顶点。

**证明。** (7) 的初段由公共短领控制。$w\le w-\partial_x w/2$，故 $CwJu$ 可用一半左边的 $Ju^2$ 和 $C'wJv$ 支付，因 $C u\le u^2/2+C'/u$。后者由 [R8-L (1)](R8-L.md) 的真实命中预算控制，不用 $\int J\,dx$。前半段 $z\ge1/2,\ J\ge1/4$，而每根线上 $\int_0^{X/2} v\,dx\le T$，所以 $\int_0^{X/2}u^2\,dx\ge (X/2)^3/T^2$。余项是 (8)。$\square$

### 3.2　临界斜率

若在所用权支撑上
\[
        \int_0^X |B|_\gamma^2\,dx\le C_0
\]
逐线成立，如 [R8-L §7.1](R8-L.md) 的保留线，则最后一项至多
\[
 C(C_0)\int\eta^2\left(\int_0^X |h|_M^4\,dx\right)^{1/2}dA_0 .
\]
因此若 $A_\eta\ge c_0>0$ 且 $\int_0^X z^3 K_\eta\,dx=o(X^3)$ 或有此上界，则后一混合范数至少为 $cX^3$。特别在逐点上界意义下，$|h|_M$ 至少要达到 $cX^{5/4}$。这里 $h$ 是**时钟切面的对数仿射长度**的角斜率，$u$ 是其年龄导数。即使 $|h|_M=O(X)$，只要满足上述光学和边缘条件，也不能留正面积。这一判据只用了时钟一阶导。所称保留线在原文只保证正测集，尚不能无条件在该集内安置这样的光滑权。

## 4　长度可按角标截断

为免在所有角度共同正则至同一大仿射时的地方先找权，取 $H(y)\ge2$ 局部 Lipschitz 且 $2e^{H(y)}\le L(y)$。可把初始短段仿射单位共同缩小使保留线都满足 $L\ge 2e^2$，不影响固定倍率下的逃逸。写
\[
 z=(1-x/H)_+,\quad W=\eta^2 z^3,\quad
 {\cal K}(W)=\int (WJK+|d\sqrt W|_M^2).
\]
定义
\[
 {\cal B}(H,\eta)=C_*+{\cal K}(W)+
 C\int_{0<x<H}\eta^2\left[
     (b+H^{-1})|h|_M^2+\frac{z}{H^3}|dH|_M^2\right]dx\,dA_0 .
 \tag{9}
\]
$C$ 为下述估计允许的固定大常数。首项按短领及钟界取共同 $C_*$。$\eta$ 只在初屏正则片内紧支。不必在 $L$ 小于某个随事件增大的阈值处截断 $\eta$。

**定理 3。** 有
\[
\begin{split}
 c\int\eta^2 H^3\,dA_0
 &\ \le\ \int_{0<x<H/2}\eta^2 J u^2\,dx\,dA_0\\
 &\ \le\ C'{\cal B}(H,\eta).
\end{split}\tag{10}
\]
直接将 (7) 中的 $X$ 换为 $H$，$r=1+3/(H-x)$ 对角微分多出 $-3\,dH/(H-x)^2$，故新增项至多
\[
 3\eta^2 z |h|_M |dH|_M/H^2
 \le C\eta^2 z\left(|h|_M^2/H+|dH|_M^2/H^3\right).
\]
这给 (10)。若不用有号的 $\mathcal K$，其上界可取 $\int W J K_++2\int z^3|d\eta|_M^2+C\int_{x<H}\eta^2 z |d\log H|_M^2$。对于有光滑源初始参数的实锥，$H=\min(X,\log(L/2))$ 是一个选择，因每张正则支上仿射终长光滑。这样 $L\ge2e^X$ 的区域不付 $dH$ 的额外费用。

若想保留沿原 $h$ 的方向，可在 (9) 中把 $\mathcal K$ 和新增项一起按 (7) 合并。明确地，置 $D=1-x/H$（只在正部），则
\[
 |d\sqrt W|_M^2-Wh\cdot M\,dr
 =\left|D^{3/2}d\eta+\tfrac32\eta D^{1/2}x\,dH/H^2\right|_M^2
       + 3\eta^2D\,h\cdot M\,dH/H^2 .
\]
这条恒等式仅表示交叉项可以保留符号，不宣称角变长度的代价一律非正。

### 4.1　同一批接收者

在 [R8-L §6](R8-L.md) 及[主攻 R14-F 续 (F15)](../OP56-025-GPT标准轮-20261227/R14-F-续.md) 的紧初影、原年龄有限、共用实际过去 $P$ 的接收者上，若无 [R10-F 引理 1](../OP56-025-GPT标准轮-20261227/R10-F.md) 的共同响应，取同一个反例子集 $B'$。为免与 $h$ 冲突，本节以 $\sigma$ 记接收固有余时。在二进 $d/2<\sigma<d$ 内，除 $o(1)$ 的 $db\,d\sigma/d$ 量之外，几乎全源横盘的初标都有 $L\ge c d^{-1/7}$，具体为例外面积趋零。这里用 (F15) 的 $\beta=0$，再按同一横盘及接收者作 Fubini 和 Markov，按 R8-L §6 内移到共同短领，保留固定正初面积。置 $X=\tfrac18\log(1/d)$，用上段的 $H=\min(X,\log(L/2))$，则 $H=X$ 的初标集有正量。因此在这些真实事件中
\[
  \inf_{\eta}\ {\cal B}(H,\eta)\ \ge\ c_0\log^3(1/d),
 \tag{11}
\]
下确界取所有在该长线集上 $\int\eta^2\,dA_0$ 留有指定正量的初屏权。若换成自选的 $H$，只须在相应正量上 $H\ge c_1X$。初始锥面可有多支，用内紧穷竭及不交选片，短领初边常数使用总面积界。这里并未证明右侧定义的费用在某个原题给出的开片上小于三次对数。

### 4.2　临界情形的终止法线及逆年龄参数

设沿同一接收者的共尾事件列 $q_i$，$X_i\to\infty$，取 $H_i,\eta_i$ 如上，且
\[
 \int_{\{H_i\ge X_i\}}\eta_i^2\,dA_{0,i}\ge c_0>0,\qquad
              {\cal B}(H_i,\eta_i)\le C X_i^3 .
\]
则仍有 [R8-L 定理 4](R8-L.md) 的终止法线严格链结论。还可同时记录时间路径上的归一化对数仿射时
\[
                   \alpha_i(t,y)=\log f_i(t,y)/X_i
\]
在固定正长度年龄窗 $I$ 的极限，极限对几乎每一条所留路径都在 $W^{1,3}(I)$，有同一个范数上界。

证明取这里的钟为 $\tau=d(\Sigma,\cdot)$。总初面积有上界，先保留 $\eta_i$ 大于一固定正数的长线，由 (10) 和真实命中预算再留固定正面积的线，逐线有
\[
       \int_0^{X_i/2} J u^2\,dx\le C X_i^3,\qquad
       \int Jv\,dx\le C .
\]
任意固定 $0<a<b<b'<1/2$ 上，$[aX_i,bX_i]$ 内 $J\ge1/4$，故该窗的年龄增量有统一正下界。由 Hölder，$\int_0^{b'X_i} J\,dx\le C X_i$，故有 $[bX_i,b'X_i]$ 中一点 $J\le C'$，凹性向后给 $0\le x\le bX_i$ 上 $J$ 一致有界。按有限网抽固定年龄窗 $I$，仍可保留共同固定正面积的初标，使 $t\in I$ 对应的 $x$ 落在 $[aX_i,bX_i]$。在此
\[
 \int_I |\partial_t\alpha_i|^3dt
          =X_i^{-3}\int_{\{t\in I\}} u^2 dx\le C .
\]
按 R8-L 定理 4 的第二步编码并取路径极限，同时附加上述 $\alpha_i$。它们在一致范数下相对紧，弱下半连续性保留 $W^{1,3}$ 界。原占用推前上界 (17)–(18) 对投影不变，故得到相同的正质量终止链。此处 $\alpha$ 可有平段，未把极限的逆函数当作绝对连续。若需要非恒定，先用上面的估计在 $[a,b]$ 内选多个相互分离的小窗，再以有限网选 $I$ 包含某个中间整个小窗对应的年龄段并含在 $[aX_i,bX_i]$ 对应年龄段内。两侧均有年龄余量，故保留固定正面积，且 $\alpha$ 在 $I$ 上有统一正振幅。

## 5　走到真实锥顶。用标量权再消去全部时钟角斜率

这一节有不同于 (8) 的用途。只读初角到实接收事件的整根线，末端可以极度聚焦。最后条件只含沿线的屏幕形算子及屏幕曲率与截断，**不含钟的任何导数、法联络或另一膨胀**。特别当末段几乎径向收缩时不必在那里另付尖峰的绝对值费用。

从任一张实际逆点锥的初屏正则片开始，$\eta\in C_c^1(S)$，$0\le\eta\le1$。若按源盒定标的长度为 $L_{\rm old}(y)\ge L_*>4$ 于该片，只将 $k$ 改乘 $\lambda(y)=L_{\rm old}(y)/L_*$，使新仿射时 $\sigma$ 自初屏 $0$ 至真锥顶 $L_*$。以下的屏切面均对 $\sigma$ 定义。改置
\[
       s=1+\sigma,\quad x=\log s,\quad X=\log(1+L_*),\quad B=s\chi .
\]
仿射参数平移一单位后，(6)–(7) 原样成立，$J$ 仍相对初屏。$G_0$ 取 $\mathcal G$ 的初边迹。按源盒短领界
\[
   \int\eta^2(G_0+|Z_0|)dA_0\le C,\qquad
                  \int_0^X\!\int\eta^2 Jv\,dA_0 dx\le C . \tag{12}
\]
确实初屏的 $E$ 至少乘原来的一倍，固定 $\sigma=0$ 的 $p$ 不变，另一膨胀除 $\lambda$。初屏上不要求 $d\lambda$ 的一致界，初边迹也可在每张内紧正则片先取 $x\downarrow0$ 的上界。因为其原归一方向、切向和钟 Lipschitz 界一致，$k\tau$ 在共同紧块对原归一方向有正下界，故有此上界。第二项直接用真实命中换元。

### 5.1　上端项

虽 (7) 原先只对终支在正则锥内的 $W$ 写，这里可以取 $W=\eta^2 W_0(x)$，$W_0,W_0'$ 在闭区间有界，$w\ge0$ 且 $w$ Lipschitz。不要求 $W_0(X)=0$。确实在固定的内紧角片，$l=L_*-\sigma$ 趋零时，锥顶的光滑性和点锥 Jacobi 场给
\[
 \gamma=l^2\bar\gamma(l,y),\quad \chi=-l^{-1}I+O(l),\quad
 J=O(l^2),\quad M=O(1),\quad JK=O(1).
\]
其中 $\bar\gamma$ 光滑正定至零，因正则片与顶点天球间局部微分同胚。用顶点正规坐标写各线 $l\mapsto l\,\xi(y)$，因另一零法的归一与正交条件在将切向除以 $l$ 后仍正则，故 $\vartheta=O(l^{-1}),\ a=O(1)$。钟在内点 $q_*$ 邻域 Lipschitz，$p=O(l)$，$v$ 在正上下界内。所有这些常数都可以依该张锥。因而 $Z=O(l),\ \mathcal G=O(l^2)$，按 $x\uparrow X$ 截断的两项均消失，不需对不同事件一致。用几乎处处上端迹再穷竭即得所需的 (7)。特别这里没有在角变的终界上漏掉散度项。

### 5.2　权的选取及有号曲率

取任一非负有界函数 $\beta(x)$，逐面覆盖所用方向的最大正伸长率，即
\[
 \beta(x)\ge\sup_{y\in\operatorname{supp}\eta}
          \big(\lambda_{\max}(B(x,y))\big)_+ .
\]
只须对每张锥有界。临近顶点 $B$ 的两个特征值都为负，可以取零。令
\[
 A(x)=\int_0^x\beta,\qquad
 r'=r(1-r-2\beta),\quad r(0)=1,\qquad
 W_0=r e^{2A},\quad W=\eta^2 W_0 .
\]
于是 $0<r\le1,\ W_0'=(1-r)W_0$，$w=Wr$，特别
\[
 \frac12(\partial_x r+r^2-r)=-r\beta,\qquad
 w-\partial_x w/2=Wr(r+\beta).
\]
所以 (7) 末行全部非正。这里不需 $d\beta$。另记
\[
 D_\eta(x)=\int\eta^2J\,dA_0,\qquad
       \omega(x)=r(x)\exp\!\left(-\tfrac23[A(X)-A(x)]\right).
\]

**定理 4。** 下式的常数只依 (12) 的界及钟的比较常数，
\[
 \boxed{\qquad
  c\left(\int_0^X \omega D_\eta\,dx\right)^3
   \le C+\int_0^X r(x)e^{-2[A(X)-A(x)]}K_\eta(x)\,dx .
 \qquad}\tag{13}
\]
其中 $K_\eta$ 是本节归一下的固定仿射截面曲率与截断。证明中还保留左边同阶的 $\int\eta^2 J\omega^3u^2\,dx\,dA_0$。

由 (7) 丢弃平方及有利项，左边保留 $\int \eta^2 r^3 e^{2A}Ju^2$。对 $C wJu$ 用
\[
 C r^2u\le \tfrac12 r^3 u^2+C' v,\qquad v=1/u
\]
及 (12)，再除以 $e^{2A(X)}$ 得所述保留项的上界。对 $\omega=(\omega^3 u^2)^{1/3}v^{2/3}$ 用 Hölder 和 (12) 得 (13)。$\square$

### 5.3　相对缓慢增长时的排除

若 $A_\eta\ge c_*>0$，并且
\[
            \int_a^b (K_\eta)_+\,dx\le C_K
       \qquad(0\le a\le b\le X,\ b-a\le1),                         \tag{14}
\]
则必有统一界
\[
         \int_0^X \omega(x)\,dx\le C_*,\qquad
         \int_0^X \omega(x)D_\eta(x)\,dx\le C_* .                  \tag{15}
\]
事实上 $\psi=r e^{-2(A(X)-A)}=W_0 e^{-2A(X)}$ 满足 $0\le\psi'\le\psi\le1$，故右边曲率积分至多 $C(1+\int\psi)$，按单位窗分割即可，且 $\psi\le\omega$。在 $0\le x\le X-\log2$ 有 $J\ge1/4$，因 $\sqrt J$ 凹，故 $D_\eta\ge c_*/4$。末段长 $\log 2$ 且 $\omega\le1$，所以 (13) 右边至多 $C(1+\int \omega D_\eta)$。这就得到 (15)。在 (14) 中也可只要求有号积分 $\int_a^b K_\eta\le C_K$ 对上述全部子区间成立，用递增的 $\psi$ 在每个单位窗按尾区间分解即可。

举两个下界。由
\[
             \int_0^X(1-r)=2A(X)+\log r(X)\le2A(X)
\]
及 $\omega\ge r e^{-2A(X)/3}$，
\[
             A(X)\ \ge\ \tfrac32\log X-C .                       \tag{16}
\]
若有锥列 $X\to\infty$，则更不可能有
\[
 A(X)-A(x)\ \le\ C+\tfrac32\log(1+X-x)
                             \qquad(0\le x\le X) .                 \tag{17}
\]
否则 $\int(1-r)\le C\log(2+X)$，在 $X-x\ge C'\log(2+X)$ 的部分，$\omega\ge c r/(1+X-x)$，去掉 $1-r$ 造成的损失至多常数，其余积分发散。相同证明允许在 (17) 的右边再加 $\tfrac32\log(1+\log(1+X-x))$。所得发散较慢，仍与 (15) 矛盾。这里受控的是一直走到真实锥顶的**正方向伸长**，无限大的负膨胀不会增加 $A$。没有从逐根射线的 Raychaudhuri 推出所需的逐角上确界。

## 6　接收者取到整个开源横盘上的逆长度矩

本节给 (13) 的直接输入。只在**原来的类时横盘**上取面积，不先内移，允许原横盘二阶形状无上界。这会使统一仿射终长的定标不必剔除任何长度偏短的标签。先假定[主攻 R10-F §2](../OP56-025-GPT标准轮-20261227/R10-F.md) 的正相量类时接收者 $B$、同一严格过去 $P$、共同早侧有限点时距和紧源。所用初相开盒取足够大以覆盖紧源指定方向及固定频带，当前段讨论无共同响应的同一正测子集 $B'$，即该稿 (18)。还可取紧初影、有限原年龄。对每个接收者取剩余固有时 $\sigma$，本节不再用该字母表仿射时。$db$ 为接收者初相量。

### 6.1　同时扫源位置和方向

在物理边界 $H=\partial_M P$ 的可微点取小类时三面 $z(y,t)$，横切该点未来生成向，$y$ 为二维开盘 $Y$ 的标号。用稍宽的凸底盘留余量。写 $c(y)$ 为该轴上 $H$ 的高度；真实接收事件 $q$ 的逆锥最晚源高度为 $F_q(y)=c(y)-u_y(q)$。缩盘、取共同足够晚段，使所用来线在源端有统一横截角和短前程，起点在原片之后。简述一致性的理由。$c$ 及各 $F_q$ 皆有统一二阶下支撑，因在内紧源盒向未来沿一根实际首达线走固定短段，取该点的局部过去锥。不等式方向由短段在真路径上给出。$c$ 的支撑同理取 $H$ 的未来生成段。沿任一接收者 $F_q\uparrow c$，在紧盘上一致收敛。$H$ 在中心可微，所有靠近该点的真实来向极限均为其唯一生成向，闭性由源短段和 $P$ 的开性给出。也可先取任意趋向中心、$u\to0$ 的来线再作短段极限。因而可在较小盘、$u$ 统一小时取该横截角。正测接收者子集可再按最终适用的深度分片。各规则支初始面积与 $dy$ 一致可比。注意 $Y$ 这里是整个小开盘，非二阶上支撑常数一致的可测片。

在环境天球以 $-g(k,z_t)=1$ 定标。给定源 $y,u$，其方向 $\xi$ 在所用小帽内至多对应一个横盘斜率 $p=p(y,u,\xi)$，且 $d\xi$ 与 $dp$ 可比。确切地 $p_A=g(k,z_A)$，因 $z_A+p_A z_t$ 在源截面切空间中。斜率给回源三面上的协向量限制，横截性及同一侧给光滑逆，适当缩帽即可。令 $C(y)=c(y)+M|y|^2/2$，$M$ 充分大使 $C$ 在稍大闭凸盘上凸，并补偿全部 $F_q$ 的下支撑二次项。则任一真实来向都有
\[
 C(y')\ \ge\ C(y)+(p+My)\cdot(y'-y)-u
                                      \quad\text{对该盘所有 }y' . \tag{18}
\]
只用 $F_q\le c$ 和该根光线给的下支撑。较远 $y'$ 可放大共同 $M$ 处理。

令 $\mathscr P_r$ 为 $0<u<r$ 且 (18) 成立的所有上述源位置与方向，不依赖接收者。则
\[
            \boxed{\ \int_{\mathscr P_r}dy\,du\,d\xi\le C r^2 .\ }    \tag{19}
\]
证明。固定 $u$，令 $z_0=y+(p+My)$，$y_*$ 为 $C(y')+\tfrac12 |y'-z_0|^2$ 在闭盘的唯一极小点。由 (18)，在 $y_*$ 的目标值至少为在 $y$ 之值加 $\tfrac12|y-y_*|^2-u$。故每个 $z_0$ 对应的 $y$ 面积至多 $2\pi u$，而 $z_0$ 留在共同有界集。由 $(y,p)\mapsto(y,z_0)$ 的单位 Jacobian 得 (19)。这里没有逐源假设上支撑，甚至 (18) 对多支的每个到达方向都成立。

### 6.2　整盘的定量二次逆矩

写 $L$ 为原源定标的实仿射长度，$D$ 为发出事件未来点锥在 $q$ 的面积密度，$e=\partial_\sigma u_y=-g(k,U_b)$，$dm=db\,dy\,d\sigma$。正则首达量用 [R9-F §4](../OP56-025-GPT标准轮-20261227/R9-F.md) 的相流及面积公式，在乘积几乎处处存在。取定一批适用的共同末段，$L\ge l_0>0$。

**定理 5。** 在上述无响应子集，对 $0<d\ll1,\ K\ge l_0$ 有
\[
\begin{split}
 \frac1d\int_{\{\sigma<d,\ L<K\}}dm
    &\le C d^{1/8}K^{3/4},\\
 \frac1d\int_{\{\sigma<d\}}L^{-2}\,dm
    &\le C d^{1/8}.
\end{split}\tag{20}
\]
第一行在 $K\gtrsim d^{-1/6}$ 只给平凡界。这里 $Y$ 不必先删去角度不规则的小例外集。

证明。把 (19) 及所用方向的固定正倍率频带作为初相测试，按 [R10-F §4 (16)–(20)](../OP56-025-GPT标准轮-20261227/R10-F.md) 的同一真实测度上界得
\[
 \int_{\{u<r\}} e^2/D\,dm\le Cr^2,\qquad
 \int_{\{u<r\}} e^2\sqrt D\,dm\le C .                              \tag{21}
\]
第一式的测试为源相示性，第二式为该稿 (19) 的权 $\sup D^{3/2}$。明确地，固定 $y$ 按源轴点锥换元有 $\int_0^{r_0}\int\sup D^{3/2}\,du\,d\xi\le C$，因 $\sqrt D$ 凹且未来点锥随轴扫过的体积统一有界。再对 $y$ 积分。横截源相搬回原片时源盒内光流局部微分同胚，按 $du\,dy=dt\,dy$，密度一致有界；如有多支可按有限相块计重。对偶界 (18) 对非负可测权有效，目标天球换元给的下界正是测试权乘 $e^2/D$。因此原证明只用帽总代价的地方可用 (19) 替换。由 Hölder，
\[
                  \int_{\{u<r\}} e^2\,dm\le C r^{2/3}.
\]
沿接收者由 $u_y(b,0)=0$ 积至首次达到 $r$ 或 $\sigma=d$，故
\[
           (db\,dy)\{u_y(b,d)\ge r\}\le C \sqrt d\,r^{-2/3}.
\]
其余 $\sigma<d,\ L<K$ 部分，固定 $y$ 用接收紧速度窗相流换至四体积，再用源轴点锥换元，$D(s)\le C s^2$。据 (19)，总量至多 $C K^3r^2$。因而第一行的左边至多 $C(\sqrt d\,r^{-2/3}+K^3r^2/d)$。取 $r=d^{9/16}K^{-9/8}$ 即得。对 $K\in[l_0,\infty)$ 以 $2K^{-3}dK$ 分层给第二行。$\square$

### 6.3　取消 (13) 的逐线长下界和内移要求

取任意 $\delta\in(0,1/16)$，令 $L_*=d^{-\delta}$。由 (20) 和 Markov，除 $o(1)$ 的 $db\,d\sigma/d$ 外，同一张实际过去锥上有
\[
     \int_S (L_*/L)^2\,dA_0\le 1 .                                  \tag{22}
\]
这里 $S$ 取与整个 $Y$ 对应的正则初屏并，忽略零测支缝。仍按 §5 用 $\lambda=L/L_*$ 乘原来 $k$，这次允许 $\lambda$ 很小。于是 (12) 第一项把 $|Z_0|$ 换为 $(Z_0)_-$ 后一致成立，这已足供 (13) 用。

事实上 $G_0\le C\lambda^{-2}$，初屏与年龄的切向一阶界足够。另一条用于初值负部的事实只针对这个**类时三面**内的截口。令 $m$ 是三面单位类空法向，$T$ 是三面内垂直于当前源截面的单位未来类时向量。取 $m$ 的符号使旧 $k=\alpha(T+m)$，旧 $\ell=(T-m)/(2\alpha)$，则 $\alpha^{\pm1}$ 一致有界，
\[
 \vartheta_{\rm old}=\frac{\theta_{\rm old}}{2\alpha^2}
         -\frac1\alpha\,\operatorname{tr}_S g(\nabla_{\cdot}m,\cdot)
                       \ \ge\ -C .
\]
用无焦至接收事件给 $\theta_{\rm old}\ge-2/L$，三面本身光滑紧且截口一致类空。新 $Z_0=\vartheta_{\rm old}/\lambda$，故所需负部由 (22) 支付。没有用实际初切口另一侧的绝对二阶界。

因此对几乎全部这些事件，(13)–(17) 适用于整张正则源屏上**任意**内支角权，包括跨越许多短线者。$X=\log(1+d^{-\delta})$，若 (14) 有共同界并留固定正面积，则至少
\[
       \int_0^X \sup_{\operatorname{supp}\eta}
            \big(\lambda_{\max}(s\chi)\big)_+\,dx
                \ \ge\ \tfrac32\log\log(1/d)-C_\delta .           \tag{23}
\]
正则支的边缘仍要用 $\eta$ 或极限逼近支付，不因多支点零测而自动消失。(22) 也不控制重定标后的屏幕形变或角联络。这个判据的实际收益在于无需因有少数短线而另挖角孔，且不需先在源盘上选择有二阶上支撑的闭子片。

### 6.4　端点 $\delta=1/16$

(20) 第二行还可换成 $o(d^{1/8})$。在 (21) 第二式的证明中，右边用 $0<u<r$ 上 $\sup D^{3/2}$ 的源相积分，因该函数可积，故为 $o(1)$。于是 $P(u(d)\ge r)\le o(1)\sqrt d\,r^{-2/3}$。固定 $K$，先把原 $r$ 换成 $\varepsilon d^{9/16}K^{-9/8}$，$d\to0$ 后再令 $\varepsilon\to0$，得 (20) 第一行左端为 $o_K(d^{1/8})$。用该式原界以 $2K^{-3}$ 为权作支配收敛即证。因此 (22) 在 $\delta=1/16$ 也有相同结论。这个小量不要求已知体积衰减率。

## 7　按不同角标选择伸长率

仍按 §§5–6 的共同真锥顶定标。不再逐截面先取最大值。令 $b(x,y)=(\lambda_{\max}(B))_+$，取 $\epsilon>0$，$\beta(x,y)\ge b(x,y)+\epsilon$，可用 $\beta=b+\epsilon$。在每张锥的内紧角片上取有界且对角局部 Lipschitz 的上界，涉及的积分先限于该片。靠近顶点 $b=0$，因此这个选择有一致至顶的逐锥局部正则性。逐角令
\[
 A(x,y)=\int_0^x\beta,\qquad
 r_x=r(1-r-2\beta),\quad r(0,y)=1,\qquad
 \psi=r e^{-2(A(X,y)-A(x,y))},\quad
             \omega=r e^{-2(A(X,y)-A(x,y))/3} .
\]
于是 $\psi\le\omega\le1$，$\partial_x\psi=(1-r)\psi$。取 $W=\eta^2\psi$，这次不需在积分后除以共同的末端量。代 (7)，末行中头两项之和至多 $-Wr\epsilon|h|_M^2$，故第三项的损失至多 $W|dr|_M^2/(4r\epsilon)$。

**定理 6。** 在同一个实际截面上，
\[
 \begin{split}
 c\left(\int\eta^2\omega J\right)^3
 &\le C+\int\left(
 \eta^2\psi JK+|d(\eta\sqrt\psi)|_M^2+
 \frac{\eta^2\psi r}{4\epsilon}|d\log r|_M^2\right).
 \end{split}                                                       \tag{24}
\]
积分仍用 $dx\,dA_0$。初边项只用 (22) 及 §6.3 的负部，因 $W(0)\le\eta^2$。余同 (13)，$\eta^2\omega^3Ju^2$ 也有该上界。末项可进一步只看正伸长的**累积量**的角差。定义概率测度
\[
 d\pi_{x,y}(s)=
   \frac{\delta_0(ds)+{\bf1}_{0<s<x}e^{s-2A(s,y)}\,ds}
             {1+\int_0^x e^{s-2A(s,y)}ds}.
\]
直接解 $r^{-1}$ 的线性方程得
\[
 \begin{split}
 d\log r &= -2\int \big[dA(x)-dA(s)\big]d\pi_{x,y}(s),\\
 d\log\psi&= -2\int \big[dA(X)-dA(s)\big]d\pi_{x,y}(s).
 \end{split}                                                       \tag{25}
\]
这里 $dA$ 是角导，非面积元。这两式可用任意已给的累积上界函数 $A$，其角导不需经 $\chi$ 点态微分来估。

### 7.1　逐线后果

为示范 (24) 的定量含义，取 $\epsilon=1/X,\ \beta=b+1/X$，并设 $\eta$ 所用初盘面积一致有界，
\[
 \int |d\eta|_M^2\,dx\,dA_0\le C X,\qquad
 K_++|d\log\psi|_\gamma^2+|d\log r|_\gamma^2\le C .                 \tag{26}
\]
这些只是便于读取的一组充分条件，特别最后几何量在近顶需要核实，不能从 $\bar\gamma$ 逐锥光滑直接推出。(24) 右端不超过 $C X(1+\int\eta^2\omega J)$，故
\[
                     \int\eta^2\omega J\le C\sqrt X .              \tag{27}
\]
因逐线 $\int(1-r)\le 2A(X,y)$，$J\ge1/4$ 于 $x<X-\log2$，得
\[
 \int\eta^2 e^{-2A(X,y)/3}
                (X-\log 2-2A(X,y))_+\,dA_0\le C\sqrt X .
\]
所以对任意 $D>0$ 及充分大的 $X$，
\[
 \int_{\{\int_0^X b(x,y)\,dx\ \le\ (3/4)\log X-D\}}\eta^2\,dA_0
                     \le C e^{-2D/3}.                            \tag{28}
\]
特别在留正面积的假设下，正伸长只能由一条线上反复累计来承担，不能只由逐面轮换的坏角承担。

### 7.2　不在极小屏上求点态界的另一版本

设按固定初始度量比较 $\|M\|\le C$，$\int_0^X K_\eta^+(x)\,dx\le C X$，这里 $K_\eta^+=\int(\eta^2 J K_+ + |d\eta|_M^2)dA_0$。另设在 $\eta$ 支撑上
\[
 \|d_y A(x)\|_0\le C,\qquad
           \int_S\int_0^X\eta^2|d\log r|_0^2 dx\,dA_0\le C .        \tag{29}
\]
最后一式包括对所有角标积分。由 (25) 第一组界给 $|d\log\psi|_0\le4C$。现在 (24) 右边 $\lesssim X$，故 (27) 右边可换为 $CX^{1/3}$，(28) 中 $(3/4)\log X$ 可换成 $\log X$。这里无需 $\gamma^{-1}$ 在锥顶有上界，$\|M\|$ 计长短轴比。若只给 (29) 第一行的点态角界，去掉后一积分条件，仍得 (24) 右侧 $O(X^2)$，相应 (28) 的 $(3/4)\log X$ 换为 $(1/2)\log X$。所有这些结论继续由 (22) 作用于同一批原接收者的实际逆锥。

## 8　伸长下界饱和自身已迫使终止法线链

本节回到 §5 的逐面标量 $\beta$。它对接 [R8-L §7](R8-L.md) 时无须先有该稿的费用上界或本稿 (9) 的费用上界。取原年龄钟 $\tau=d(\Sigma,\cdot)$、紧初影及有限原年龄。同一条接收者上取严格递进的共尾事件列，对其各张过去锥取 §5 的角权与共同重标，允许使用 §6 版本 (22) 的短线。记每张锥的 $X\to\infty$，以下逐列缩写。

**定理 7。** 若 $A_\eta\ge c_0>0$，(14) 的有号版有共同常数，且
\[
             A(X)\le\tfrac32\log X+C ,                             \tag{30}
\]
则有以下两项。

1. 对任意固定 $0<a<1$，在全部所用角标的 $0\le x\le aX$ 上，屏 Jacobi 映射和逆有统一算子界，整个前段光学形算子的绝对积分一致有界。事实上
\[
 A(aX)\le C'+\tfrac32\log\!\frac1{1-a}
                   \qquad\big((1-a)X\ge C''\log(2+X)\big).
 \tag{31}
\]
这里 $C',C''$ 与 $a$ 无关。
2. 有 [R8-L (15)](R8-L.md) 的一整段严格有序的真实终止法线链。其路径占用受原终止测度 $J_z^*dV_\Sigma(z)$ 的共同倍数支配。沿路径可附记 $\log(1+\sigma_{\rm aff})/X$ 的极限，$\sigma_{\rm aff}$ 为共同终长归一后的仿射时。极限可在固定年龄窗内取非恒定，并有统一 $W^{1,3}$ 界。

**证明。** 由 (15)，且 $\int_0^X(1-r)\le2A(X)$，
\[
 C\ \ge\ \int_{aX}^X\omega\,dx
   \ \ge\ e^{-2(A(X)-A(aX))/3}\big((1-a)X-2A(X)\big).
\]
代 (30) 即为 (31)。沿任一线，Jacobi 场的对数增长率至多 $\beta$，故范数至多 $e^{A(aX)}$，又 $J\ge1/4$，得到逆界。另有
\[
   \int_0^{aX}\|B\|_{\rm op}\,dx
          \le 2A(aX)-\log J(aX).
\]
因为二维对称算子逐点满足 $\|B\|_{\rm op}\le2(\lambda_{\max}(B))_+-\operatorname{tr}B$，且 $\partial_x\log J=\operatorname{tr}B$。这证明第一项。

由 (13) 中保留的正项、(14) 和 (15) 得
\[
        \int\eta^2 J r^3u^2\,dx\,dA_0 \le C e^{2A(X)}\le C'X^3 .   \tag{32}
\]
这里不用 $r$ 的一致正下界。先由总初面积及 $\int\eta^2$ 留 $\eta$ 大于一常数的正面积线。由 (22) 可再留 $\lambda\ge c_1>0$，由 (32) 可在剩余正面积逐线取 $\int_0^X J r^3u^2\,dx\le C'' X^3$。对任意预先固定 $0<a_1<a_2<1$ 有
\[
 \int_{a_1X}^{a_2X}r\,dx\ge (a_2-a_1)X-O(\log X),
 \qquad
 \int_{a_1X}^{a_2X}v\,dx\ge c(a_1,a_2)>0 ,
\]
第二式在充分大 $X$ 由 Hölder 及 $J\ge1/4$ 给出。故可照 §4.2 选窗，且把该处 $\alpha_i$ 暂换成
\[
         \widetilde\alpha_i(t)=X_i^{-1}\int_0^{x_i(t)}r_i(\xi)d\xi.
\]
其导数三次积分由 (32) 的所留线界控制，且与原 $\alpha_i$ 的一致距离至多 $2A_i(X_i)/X_i\to0$。在所取窗内以旧仿射时读，已走长度至少 $c_1(e^{a_1X_i}-1)$，故全部交点逃出物理紧块。固定紧源盒、无时序实锥、原年龄命中预算及路径占用证明完全同 R8-L §7 第二步。特别此处不须假设极限终端本身有弱图，亦不需原来的源初标随 $i$ 不变。$\square$

在 §6 同批接收者上，若 (30) 和 (14) 在二进层的固定正份额上成立且角权可测选取，按上极限版 Fatou 即可选到上述同一接收者和共尾子列。反之若已排除该类受支配的有序终止链，则 (14) 下的 (23) 可沿每条共尾实选列加强为 $\tfrac32\log\log(1/d)$ 加上趋于正无穷的余量。该加强要求每次所选 (22) 均成立。

### 8.1　同一物理边界上存在正面积有界的 Jacobi 张量

使用 §6 的固定类时源盒和整个开盘 $Y$。在定理 7 的条件下，存在正 $dy$ 面积的 $H=\partial_M P$ 的源标号，沿相应真实极限生成线 $\Gamma_y$ 的**整个物理未来寿命** $0\le s<l_y$，有平行屏中的无旋 Jacobi 矩阵 $D_y(s)$，$D_y(0)=I$，令 $U=D_y'D_y^{-1}$，则有共同常数
\[
 \begin{split}
 \|D_y(s)\|+\|D_y(s)^{-1}\| &\le C,\qquad
                  \operatorname{tr}U(s)\ge0 ,\\
 \int_0^{l_y}\big(\|U\|+(1+s)|U|^2\big)\,ds &\le C .
 \end{split}\tag{33}
\]
这里 $s$ 回到原源归一，起点零。故 $D_y$ 在寿命末有可逆极限。若 $l_y=\infty$，满足这些条件的 $D_y$ 唯一。$l_y$ 有限时也有同一面积结论中的 (33)，未断言唯一。

证明。按定理 7 第二步留下 $\lambda\ge c_1$ 的正面积标号，初屏面积与 $dy$ 一致可比，故上极限集仍有正面积。舍去 $c$ 不可微的零集。对其中任意 $y$ 取其入列子序，真实最晚源点及初向趋于 $H$ 的给定点及唯一前向生成线方向。沿任意仍在物理侧的内紧未来初段，真实光线趋于该极限线，且该段在 $H$ 上。确实各实际段留在 $P$，极限从 $\partial P$ 出发不能进入开过去集 $P$。旧仿射长度 $L\ge c_1 L_*\to\infty$，不存在内紧段超出实锥仿射终长的问题。

把 (31) 固定用于 $a=1/2$，则旧仿射时 $0\le s\le c_1(e^{X/2}-1)$ 上的实屏 Jacobi 矩阵及其逆均一致有界，且 $\int\|\chi_{\rm old}\|_{\rm op}ds\le C$。重标在每个固定截面上改变的切向都是 $k$ 的倍数，商屏不变，故这一范数积分的变换没有角导损失。初 $\chi_{\rm old}$ 也一致有界。具体地在固定源短段 $s=s_0$，Jacobi 矩阵为
\[
             U_0(s_0)+V_0(s_0)\chi_{\rm old}(0),
 \qquad U_0=I+O(s_0^2),\quad V_0=s_0 I+O(s_0^3),
\]
由紧源光滑性及 $V_0$ 可逆即得。抽初矩阵收敛子列，常微分方程给各内紧初段的 Jacobi 收敛，因初形算子对称，极限无旋。以上界保留。又实线在旧仿射时 $s$ 总有 $\operatorname{tr}\chi_{\rm old}(s)\ge -2/(L-s)$，故极限迹非负，哪怕其自身物理寿命有限。沿极限线用 $(\operatorname{tr}U)'=-|U|^2$ 及 $\int\|U\|\le C$，以 $1+s$ 分部即得 (33)。

可逆末极限由 $\int\|D_y'\|<\infty$ 及逆界给出。若寿命无穷，另一有界 Jacobi 矩阵与该解同初值，则差为
\[
     D_y(s)\left(\int_0^s D_y^{-1}D_y^{-{\mathsf T}}\,dr\right) C_0 .
\]
因矩阵积分至少按 $cs I$ 增长，故 $C_0=0$。这证明唯一性。此处只取得沿真实 $H$ 生成线的张量，未将其初导当作 $H$ 的 Alexandrov 二阶数据。即使初向收敛，也不能直接把所算光学界换成 $H$ 的整片角导控制。

### 8.2　对截面面积增长的补偿

(15) 还允许把已经发生过的伸长去掉。在 §5.3 条件下，对每个 $0\le x_0\le X-\log2$，
\[
   D_\eta(x_0)\,e^{-2[A(X)-A(x_0)]/3}
       [X-x_0-\log 2-2A(X)]_+\le C.                               \tag{34}
\]
事实上在 $[x_0,X-\log2]$ 上，由向锥顶画弦逐线得 $J(x)\ge J(x_0)/4$，而 $r$ 的总亏损至多 $2A(X)$。将 (15) 第二项限在该区间即证。例如若 $A(X)=o(X)$，则对任意固定 $0<a<1$，
\[
      A(X)-A(aX)\ \ge\
         \tfrac32\log X+\tfrac32\log D_\eta(aX)-C_a .
\]
故凡有一个固定比例以前的截面满足 $D_\eta(aX)\ge e^{jX}$，$j>0$，正伸长积分必须至少与 $X$ 同阶，不能只按 (16) 的 $\log X$ 发散。该结论对有号 (14) 同样有效。

## 9　收卷范围

主结果是 (13)、(19)–(23) 和 (30)–(33)。在共同过去、紧源及有限时距分支，若对任意正相量无响应候选子集，都能在一列接收余时层的固定正份额实际事件上找到留正面积的角权，满足 (14) 及 (17)，则由 §§5–6 排除该反例子集，取得 [R10-F 引理 1、推论 2](../OP56-025-GPT标准轮-20261227/R10-F.md) 的共同响应。若只满足 (30)，则终止链和 (33) 代替这一步的直接矛盾。§7 给不先取逐角上确界的替代条件。

原题没有给出有号截面曲率连同角边缘费用的统一上界，也没有给出 (17) 或排除 (33) 的条件。未能从一般无响应推出矛盾。共同响应即便成立，仍只保证有限前缀上可实现的相对增益，不能由此推断任意小原 $X$ 真空改动的绝对破坏，更没有取得双向 Baire 判定或完整空间内的非贫乏反例。
