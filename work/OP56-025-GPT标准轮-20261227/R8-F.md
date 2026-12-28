# F 第八轮　原回返图的单层检验

本稿仍只推候选局部结论，不作原题泛型性判决。先给出在原 $C^0\cap W^{1,2}$ 图中直接可用的真空消项。它不要求平顶规、光学层或 R7-F 的横向标量迹为测度。重点是把同一半径的平均法向导数取出来，**只在一个深度截面**计算锥差，不取带上的上确界。

## 1　原始图及一阶资料

用 R6-F §§7–9 记号。内侧 $t<f(x)$ 光滑真空，延拓图度量连续非退化且有局部平方可积的一阶弱导数。$\partial_t$ 未来类时、$dt$ 类时，必要时缩小图。$f$ 是 Lipschitz 零图，即下式 $C(0,x)=0$ 几乎处处。用 $w=f(x)-t$ 只作积分换元。置
$$
 \nu=df-dt,\quad J=\sqrt{|\det g|},\quad G=Jg^{-1},\quad
 A^{ij}=G^{ij},\quad B^i=G^{ib}\nu_b,\quad C=G[\nu,\nu],
 \quad X=B(0),\quad m=\operatorname{div}_x X .
$$
场的自变量均为 $(f(x)-w,x)$。$A$ 一致正定。用三个嵌套底盘，以下代价取在外盘，估计取在内盘或中盘，允许进一步缩小，均是相对原图的紧内盘。

允许 $m$ 不是测度。对 $0<R\ll1$ 置
$$
 D_R=1+\inf_{m=\sigma+\operatorname{div}_x q}
            \{\|\sigma\|_{\mathcal M}+R^{-1}\|q\|_2^2\},
 \qquad
 F_R(x)=C(R,x)/R,\qquad
 N_R^\pm=\int (\pm F_R)_+\,dx .
\tag{1}
$$
$\sigma$ 为有限签名测度，$q$ 为 $L^2$ 向量。$D_R$ 总有限，可取 $q=X$。按 R7-F §9 末尾的凸对偶，也可以用 $1+\sup\{\langle m,\phi\rangle-R\|D\phi\|_2^2/4\}$ 定义，其中取光滑紧支 $|\phi|\le1$。下文取总费用不超过 $2D_R$ 的分解。实常数记为 $c_*,C_*$ 等，与锥差 $C$ 区别。

对任意小 $\rho$ 及 $|h|\le\rho$，在中盘有
$$
       \|\Delta_h Df\|_2^2+\|\Delta_h X\|_2^2
                 \lesssim \rho(1+\|\sigma\|_{\mathcal M})+\|q\|_2^2 .
\tag{2}
$$
确实，取内截断 $\eta$，用 $\eta^2(2f-f(\cdot+h)-f(\cdot-h))$ 测 $m$。Lipschitz 测试可作光滑逼近。$\sigma$ 项至多 $O(\rho)\|\sigma\|_{\mathcal M}$，$q$ 项至多 $O(\|q\|_2)(\rho+\|\eta\Delta_h Df\|_2)$，平移 $\eta$ 产生的 $O(\rho)$ 已计入。差分分部后 $X$ 项主部为 $-\int\eta^2\Delta_h X\cdot\Delta_h Df$，其余由 $O(\rho)$ 控制。用 $A$ 的椭圆性和 $G(0)\in H^{1/2}$ 给出的 $\|\Delta_h G(0)\|_2^2\lesssim\rho$ 吸收，即得 (2)。若有 R6-F §1 的双侧实现，$\sigma$ 项系数还可换成 $o(\rho)$，以下用不到。

## 2　减去径向平均的真空公式

**引理 1。** 在 $0<w<R$ 有分布等式
$$
       \partial_w C=F_R+\operatorname{div}_x p_R+e_R,\qquad
       \Big\|\sup_{0<w<R}|p_R|\Big\|_2=o(\sqrt R),\qquad
       \int_0^R\!\int |e_R|=o(R\sqrt{D_R}).
\tag{3}
$$
上确界可取逐线连续代表或本质上确界。注意 (3) 中 $p_R$ 的界与 $D_R$ 无关。

用 R2-F §8.2 的真空量 $Q^\alpha_{tb}$，分量依然在原光滑坐标中计算。所需性质是 $Q\in L^2$，$\partial_\alpha Q^\alpha_{tb}\in L^1$ 及 R2-F (21) 后的代数式
$$
       2G^{bc}\nu_c\,\nu_\alpha Q^\alpha_{tb}
                      =\partial_w C + C\,\partial_w\log J .
\tag{4}
$$
置 $H_b=\nu_\alpha Q^\alpha_{tb}$，$S_b^i=Q^i_{tb}$。换元使 $\partial_w H_b+\operatorname{div}_x S_b=E_b$，$E_b\in L^1$。此步只对向量密度换元，未微分 $\nu$。记 $\bar v=R^{-1}\int_0^R v(w)\,dw$，$I v(w)=\int_0^w v(s)\,ds$，则
$$
       H_b-\bar H_b=\operatorname{div}_x(\overline{I S_b}-I S_b)
                                  + I E_b-\overline{I E_b}.
$$
取 $P_R$ 为 $2G(0)\nu$ 在 $x$ 中尺度 $R$ 的标准平滑。由 (2)，
$$
 \|P_R\|_\infty\lesssim1,\quad
 \|D P_R\|_2\lesssim\sqrt{D_R/R},\quad
 \|P_R-2G(w)\nu\|_{L^2((0,R)\times K)}\lesssim R\sqrt{D_R}.
$$
最后一项的径向变化部分由一维 Cauchy 控制。故 (4) 中第一因子可换 $P_R$，层内 $L^1$ 误差 $o(R\sqrt{D_R})$。$C\partial_w\log J$ 以 $C(0)=0$ 逐线估计只付 $o(R)$。从 (4) 两边各自减去其平均，取
$$
           p_R=P_R^b(\overline{I S_b}-I S_b).
$$
把 $P_R$ 移入散度的代价至多 $O(\sqrt{D_R/R})\,R\,o(\sqrt R)$，$E_b$ 原函数的层积分为 $o(R)$。这就证明了 (3)。这里用的是 $Q$ 的真实体内散度，不需要其在底上的负阶迹与 $Df$ 相乘。

## 3　单截面、单侧、无横向迹条件

设内区有局部 Lipschitz 时间 $T$，$T_t>0$，$-g^{-1}[dT,dT]\ge c_*>0$ 几乎处处，竖线顶值 $h$ 局部 Lipschitz 且 $X\cdot Dh=0$ 几乎处处。最后一式在 R5-E §§1、8 的一般双侧回返分支，若 $T$ 沿全域未来曲线单调，由实际回返段的顶值传递推出。令
$$
             d(w,x)=h(x)-T(f(x)-w,x),\qquad e=\partial_w d=T_t .
$$
陡峭性和 $\partial_t$ 一致类时给 $e\ge c>0$，且 $|D_x d|\le C_*e$。若只在几乎所有竖线上给定顶值，以下取该代表即可。

**定理 2。** 若 $e$ 在每个内盘上一直到顶都平方可积，则对 $R_j=2^{-j}$ 的任意选择 $R_j/2\le r_j\le R_j$，均须有
$$
       \sum_{j\gg1}\frac1{D_{r_j}+N^-_{r_j}}<\infty,\qquad
       \sum_{j\gg1}\frac1{j+D_{r_j}+N^+_{r_j}}<\infty .
\tag{5}
$$
因此即使 $m$ 本身不是测度，只要 $D_R=O(1+|\log R|)$，每层某一个截面上的任取一侧 $N^\pm=O(1+|\log R|)$ 就足以否定这种陡峭时间。允许逐层交换选哪一侧。$N^\pm$ 可分别改为带平均的相应正负部。

证明。固定一个深度 $R$，取 (1) 的分解和 (3)。在 $(w,x)$ 变量用向量密度
$$
 W^\parallel=X-q-p_R/2,\qquad
 W^w=C/2-K_R,\qquad
 K_R=M\left(|q|^2+\sup_{0<w<R}(|p_R|^2+|B-X|^2)\right)
\tag{6}
$$
其中 $M$ 为足够大固定数。$K_R$ 不依赖 $w$，$\int K_R\lesssim RD_R$。关键恒等式为
$$
       \operatorname{div}_{w,x} W=\sigma+F_R/2+e_R/2
\tag{7}
$$
其中 $\sigma$ 按 $dw$ 延伸。纵向取 $C/2$ 正是为了在任一符号下用平方误差处理偏向，不用估计 $\sup C_+$ 或 $\sup C_-$。

确实置 $p=D_x T(f(x)-w,x)$ 为固定 $w$ 的导数。则原时间微分是 $-e\nu+p_i\,dx^i$，故
$$
       2 B\cdot p-C e\ \ge\ (c'+A[p,p])/e .
$$
由 (6) 和 Young 不等式，
$$
              WT=W^\parallel\cdot p-W^w e\ \ge\ c''(1+|p|^2)/e .
\tag{8}
$$
在 $\{\epsilon<w<R\}$ 对 $\Phi=\min(d,s)$ 分部，乘非负固定内截断 $\chi$。$d$ 在该闭带上 Lipschitz，故 (7) 在此可照常用。再令 $\epsilon\downarrow0$，$C(\epsilon)\to0$ 几乎处处且有界，$\Phi(\epsilon)\to0$ 几乎处处，底通量趋零。纵向 $K_R e$ 若未先知可积，保持非负项整体用 Fatou 即可。于是由 $WT=W^\parallel\cdot Dh-Wd$，
$$
\begin{split}
 c''\int_{\{0<w<R,\,d<s\}}\chi/e
  \ \le\ &
   O(R^{3/2}\sqrt{D_R})+O(sRD_R)\\
   &+\tfrac12\int\chi F_R
                 \left(\int_0^R\Phi(w,x)\,dw-R\Phi(R,x)\right)dx .
\end{split}
\tag{9}
$$
第一项因 $X\cdot Dh=0$，只付 $q,p_R$ 的层 $L^1$；其余散度、截断和端面 $K_R$ 用 (1)、(3)、(6)。$F_R$ 后括号介于 $-sR$ 与零，故这里仅用 $N^-_R$。并且此处并未把符号估计用在区间内部的不同半径。

取非零 $\chi$，固定其为一的一个小盘 $K$。置 $s_R=C_0\int_K d(R,x)\,dx$，$C_0$ 足够大。至少半盘的线上都有 $d(R,x)<s_R$，逐线 Cauchy 给左边下界 $cR^2/s_R$。故
$$
          1\lesssim \sqrt{D_R}\,s_R/\sqrt R+
                       (D_R+N^-_R)s_R^2/R .
\tag{10}
$$
$e$ 平方可积推出 $\sum_j s_{r_j}^2/r_j<\infty$，直接把 $\int_0^{R_j}\int_K e$ 按二进带分开作 Cauchy，再用几何卷积的 $\ell^1$ 界即可。这证明第一式。

### 3.1　换到另一侧

对任一固定内支光滑测试 $\chi$，有
$$
        \left|\int\chi F_R\right|
             \lesssim_\chi 1+\sqrt{(1+|\log R|)D_R}.
\tag{11}
$$
用 (4) 的 $H,S,E$，取 $P(w)$ 为 $2G(0)\nu$ 在尺度 $w\vee R$ 的标准平滑。由 (2) 对同一组 $\sigma,q$ 在全部 $\rho\ge R$ 上的估计，固定柱 $0<w<c_0$ 上
$$
 \int |\partial P|^2\lesssim
         (1+|\log R|)(1+\|\sigma\|_{\mathcal M})+\|q\|_2^2/R .
$$
这是在每个 $\rho$ 带对导数核减均值，$\rho=R$ 的界用于整个最底带。$P H$ 以 $\chi$ 测试时的径向总变差由 $\partial_w H+\operatorname{div}_x S=E$ 和 Cauchy 控制，至多是 (11) 的右边。$c_0/2<w<c_0$ 取平均控制绝对值，得到 $0<w<R$ 平均也有此界，再用引理 1 中 (4) 的同一替换误差即得 (11)。若 $D_R$ 一致有界，右边还可换成 $o(\sqrt{|\log R|})$，见 R6-F §9。

把 (11) 用在 (9) 的 $\chi$ 上，$\int\chi(F_R)_-\le \int\chi(F_R)_++|\int\chi F_R|$，并用 $\sqrt{jD_R}\le(j+D_R)/2$。这证明 (5) 第二式和所述交换符号的版本。每个二进带上可取不大于带平均值的截面，且 $D_R$ 在同一带至多差二倍。证毕。

### 3.2　通量本身和真实弧

若有一列 $R\downarrow0$ 使 $D_R+\int|F_R|$ 有界，则 $m$ 是局部有限签名测度。$W/R$ 在整段 $0<w<R$ 上有有界质量和有界总散度，零延拓时两端的法向通量也有统一质量界，任取内截断不影响此结论。层平均意义下 $W^\parallel\to X$，$W^w\to0$ 的 $L^1$ 收敛由 (6) 和 $C(0)=0$ 得到。因而这次可以直接实现物理流 $X$，无须改作面密度的平方。

更精确地，(8) 的代数对所有未来递增的类时协向量成立，故在原图推前后 $W$ 是未来因果的。且 $dt(W)=Df\cdot W^\parallel-W^w$ 可取在 $c(1+K_R)$ 与 $C_*(1+K_R)$ 之间。确实 $Df\cdot B-C/2$ 在 $w=0$ 一致正，往内的变化由 $G$ 的一致连续性控制，$O(\sqrt{K_R/M})$ 的偏移以 $K_R$ 吸收。加 $-R\partial_w$ 可保证严格类时。对加截断的零延拓流用 R7-F 定理 6 的有界散度分解，按图时 $t$ 参数化。若要求全弧留在真实内侧，先从 $\epsilon_R<w<R$ 作此分解，$\epsilon_R=o(R)$ 取到 $\int|C(\epsilon_R)|\le R$。这不改变极限或界。所得极限弧是内因果段的极限，按 $dt$ 的占据密度恰为 $\chi Df\cdot X\,dx$，几乎每条弧在几乎处处的空间速度为 $X/(Df\cdot X)$。最后一式在 $Df$ 仅可测时，先以连续场在 $L^1(dx)$ 中逼近该有界速度。极限占据密度有界，近似占据的空间投影密度在 $L^1$ 强收敛，故两边同时可撤去逼近。原图弧端点之间的过去包含按 R7-F 定理 6 处理。这里没有声称两个过去集相等。

同理，在内盘所有 $0\le T_1\le1$ 的未来单调标签，若内侧局部 Lipschitz、有竖线顶值 $h_1$，则 $\operatorname{div}_x(h_1 X)$ 同时受某一有限测度从下控制，按 (7) 分部并抽取控制测度的同一子列即可。

## 4　两侧锥差都可以很大的情形

式 (9) 的右端还可以按负阶代价而非绝对值来估计。设
$$
 H_R=1+\inf_{F_R=\tau+\operatorname{div} b}
                \{\|\tau\|_{\mathcal M}+\|b\|_2^2/R\},
$$
代价统一在外盘定义。则在定理 2 的条件下，另有
$$
             \sum_{j\gg1}(D_{r_j}+H_{r_j})^{-1}<\infty .
\tag{12}
$$
允许 $F_R$ 有很大的高频正负振荡。换言之，本节消掉锥差包络和任何一侧 $L^1$ 上界，代价是检验锥差的一个负阶范数。

证明。以下可直接用 $T$ 的陡峭不等式。为免端面上微分 $\Phi$，直接取 $\theta=(1-w/R)^2$ 于 $[0,R]$，其余为零，则 $|\theta'|\le2\sqrt\theta/R$。用引理 1 积回 $C$ 有
$$
       C(w)=wF_R+\operatorname{div}_x I p_R(w)+I e_R(w).
$$
在 (7) 中先不用 $K_R$，取向量 $\widehat W=(C/2,X-q-p_R/2)$。其对 $T$ 的导数下界为
$$
       c(1+|p|^2)/e-C_*\big(|q|^2+|p_R|^2+|B-X|^2\big)e .
$$
后一项在 $d<s$ 的积分为 $O(sRD_R)$，因每根竖线 $\int_{\{d<s\}}e\,dw\le s$。照 (9) 乘 $\chi\theta$ 分部，$\theta' C/2$ 中代上式，$F_R$ 的总系数为 $\chi(\theta+w\theta')\Phi/2$。代 $F_R=\tau+\operatorname{div}b$。$\tau$ 项代价 $O(sR H_R)$。新出现要对 $\Phi$ 的空间导数积分的两项，其系数绝对值和受
$$
       C_*\chi\sqrt\theta
                     \left(|b|+\sup_{0<w<R}|p_R|\right)
$$
控制。$\Phi$ 的空间导数为 $1_{\{d<s\}}(Dh-p)$。因而以 Young 吸收半数主项，余下至多
$$
 C_*\int\chi\,\big(|b|^2+\sup|p_R|^2\big)
                      \int_{\{d<s\}} e\,dw\,dx\lesssim sR H_R .
$$
测试导数打到 $\chi$、$I e_R$ 和所有端面项也在原有代价之内。可先在 $\epsilon<w<R$ 计算再取极限，此时 $\Phi$ 的 Lipschitz 代表可合法与 $\tau$ 相乘。结论为
$$
        \int_{\{d<s\}}\chi\theta(1+|p|^2)/e
                \lesssim sR(H_R+D_R)+R^{3/2}\sqrt{D_R}.
\tag{13}
$$
选同一个 $s_R$，只在 $w<R/2$ 用下界，便得 (12)。关键是把 $P^2 e$ 先在每根竖线上积分，不以 $e$ 的空间上确界控制。

若 $F_R$ 只在符号坏的一侧有分解，同法以两个半带而非一个端面测试也有改善。确切地说，若 $F_R\ge-\tau+\operatorname{div} b$，$\tau\ge0$，则也可用 $\|\tau\|+\|b\|^2/R$ 代替 $H_R-1$。为此用 $\int(\theta+w\theta')\Phi=-\int w\theta\partial_w\Phi\le0$，测量 $F_R$ 的正余项可丢掉，对 $b$ 仍按原式先在空间分部。

## 5　仿射零图中把物理膨胀全部放进对数

以下结果不需要 §1 的 $D_R$，不需要 $F_R$ 或锥差的任何符号和速率，也不需要内侧有零叶族。其几何额外条件是已找到仿射高斯零图及一个对顶面方向的可积分条件。仍不要求视界紧致、生成弧闭合或有统一回返时间。

### 5.1　条件及结论

采用 R7-F §3 的记号，度量
$$
      g=2\,dr\,dv+H\,dv^2+q_{AB}(dy^A+b^Adv)(dy^B+b^Bdv),
      \qquad H(0)=0,\qquad
      Y=\partial_v-b\cdot D_y .
$$
$r>0$ 内光滑真空，闭侧 $C^0\cap W^{1,2}$ 且非退化，$q$ 正定，$Y_0$ 未来。置 $\mu=\sqrt{\det q}$。$\partial_r$ 是过去零向。$Y_0=\partial_v-b_0\cdot D_y$，$b_0$ 是任意连续顶平移，不预设可微性。

**定理 3。** 假定在一个内开盘上，有有界正密度 $\rho$，局部下界正，$\rho\in L^2_v H^{1/2}_y$，使
$$
      n=\operatorname{div}_{v,y}(\rho Y_0)\in L\log L_{\rm loc}.
\tag{14}
$$
特别地 $b_0=0$、$\operatorname{div}_y b_0\in L\log L$ 或 $Y_0$ 有正的半阶不变密度时均可。设 $T$ 在内侧局部 Lipschitz、未来递增且 $-g^{-1}[dT,dT]\ge c_*>0$ 几乎处处，顶值 $h$ 局部 Lipschitz，$Y_0h=0$ 几乎处处。则 $e=-T_r$ 不可能在每个内盘上直到顶平方可积。尤其定理排除内时间有局部有限的全 $W^{1,2}$ 代价至顶。

这里可用任一固定足够小的 $\delta>0$，以保持 $v+\delta r,y$ 的严格类时直线给出 $h$。因 $T$ 单调且 $h$ 连续，沿保持 $v,y$ 的径向也有同一极限。证明见 R7-F 定理 5 第一步。物理膨胀是 $\operatorname{div}(\mu_0Y_0)$，与 (14) 不同；例如 $b_0=0$ 时 **完全不限制** $\partial_v\mu_0$ 的测度性或符号。

### 5.2　真空恒等式和逆图

令 $d_b=\operatorname{div}_y b$，$L=Y-H\partial_r/2$，$\theta=L\log\mu-d_b$。由 R7-F 引理 3，真空给出
$$
       c=H_r-2\theta-d_b,\qquad
             \sup_{0<r<a}|c(r,v,y)|\in L^1_{\rm loc}(dvdy).
$$
这里 $a$ 为固定小常数。直接算得
$$
       \operatorname{div}_{r,v,y}(\mu L)=-\mu(c+d_b)/2 .
\tag{15}
$$
这一半速度比 R7-F (6) 更接近陡峭时间，但不能把 $d_b$ 留在绝对值中。

设 $T(u(s,v,y),v,y)=h(v,y)-s$。$e>0$ 且在每个内紧带上有几乎处处正下界，由局部 Lipschitz 和陡峭性将 $dT$ 限在与零锥分开的紧集中即得。对所有竖线的差分下界由连续性得到。因此 $u$ 在正层局部 Lipschitz，$u_s=1/e(u)$，链式法则可用局部双 Lipschitz 换元。$u\to0$ 在每个内紧盘上一致，由单调性和连续性得出。没有假定 $|D_y u|$ 一致有界，也无须 $u=O(s)$，因径向本来是零向。

取
$$
     V=\int_0^u\mu\,dr,\qquad
     P=\int_0^u\mu b\,dr,\qquad B=P/V .
$$
$V\asymp u$。下文 $D$ 只取角向 $D_y$，$\operatorname{div}_y$ 也只取角向。把 (15) 积到逆图，因 $\mu H(0)=0$ 得
$$
 \mu(u)\big(Y(u)u+H(u)/2\big)
   =\partial_v V-\operatorname{div}_y P
                    +\tfrac12\int_0^u\mu(c+d_b)\,dr .
\tag{16}
$$
这里 $Y(u)u=\partial_v u-b(u)\cdot Du$。$V,P$ 的弱导数公式可先从正 $\epsilon$ 积起再取极限，所有积分内一阶导数在 $L^2$。除以 $V$ 再展开 $d_b$ 项，得到精确式
$$
\begin{split}
 \frac{\mu(u)}{V}\big(Y(u)u+H(u)/2\big)
   ={}& Y_0\log V-\tfrac12\operatorname{div}_y B
       -(B-b_0)\cdot D\log V+\frac1{2V}\int_0^u\mu c\,dr\\
      &-\frac1{2V}
       \left\{\mu(u)(b(u)-B)\cdot Du
                       +\int_0^u(b-B)\cdot D\mu\,dr\right\}.
\end{split}
\tag{17}
$$
**关键是分母 $V$。** 取 $u$ 为分母会留下必须测量的 $\partial_v\mu_0$，而 (17) 只须对 $Y_0\log V$ 分部。

### 5.3　半阶角配对和临界能量

令 $a_s=\sup u(s)$，上确界取在稍大内盘。令
$$
       K(v,y)^2=\int_0^{a_s}(|\partial b|^2+|\partial\mu|^2)\,dr.
$$
$\|K\|_2=o(1)$。逐线有
$$
       \sup_{r\le u}|b(r)-b_0|+|B-b_0|\lesssim\sqrt u K,\qquad
       |D\log V|\lesssim |Du|/u+K/\sqrt u .
$$
故 (17) 右边除头两项及 $c$ 项外，其余绝对值都至多 $C(K^2+K|Du|/\sqrt u)$。$c$ 项直接用径向上确界。为控制 $\operatorname{div}_y B$，有对任意固定内支光滑 $\chi$ 的估计
$$
     \|\chi(B-b_0)\|_{L^2_v H^{1/2}_y}
         \le o(1)\left(1+\|\chi Du/\sqrt u\|_2\right).
\tag{18}
$$
取半阶迹的径向延拓
$$
         \chi\,\eta(r/u)\big(B-b(r)\big),
$$
$\eta(0)=1$，光滑支于 $[0,1)$。这里只估计 $(r,y)$ 导数，最后对 $v$ 积分。设 $\omega_s\to0$ 控制 $r\le a_s$ 内 $|b(r)-b_0|$ 的一致模量。则
$$
      |DB|\lesssim K/\sqrt u+\omega_s |Du|/u .
$$
此式由商求导、对打在 $V$ 上的导数减 $B$ 而得。延拓的 $r$ 导数用 $\int_0^u|B-b|^2/u^2\lesssim K^2$。角向打在 $\eta$ 上的项用 $|B-b|\lesssim\omega_s$，其平方积分至多 $C\omega_s^2\int\chi^2 |Du|^2/u$。其余直接由上式控制，标准半阶迹不等式就给 (18)。由于 $b_0\in L^2_vH^{1/2}_y$，以 $\chi\rho$ 对 $\chi\operatorname{div}_y B$ 作角向半阶配对，在 $v$ 上 Cauchy，绝对值至多
$$
         C_\chi+o(1)\|\chi Du/\sqrt u\|_2 .
$$

最后由陡峭性，以 $p=D_yT$，
$$
        H e^2+2e YT-|p|_{q^{-1}}^2\ge c_* .
$$
在逆图上 $p=Dh+e Du$，$YT=Y(u)h+e\,Y(u)u$，$|Y(u)h|\le C\sqrt u K$，故
$$
       Y(u)u+H(u)/2
                    \ge c'(|Du|^2+u_s^2)-C uK^2 .
\tag{19}
$$
把 (17) 乘 $\chi^2\rho$。在固定正 $s$ 上，$\log V$ 连续且 $W^{1,2}$，故可用 (14) 作分部，按连续且强 $W^{1,2}$ 光滑逼近即可。若 $e$ 平方可积，令 $E=\int_0^a e^2\,dr\in L^1$。逐线 $V\ge c u\ge c s^2/E$，故
$$
       \int \chi^2\rho\,Y_0\log V
         =-\int\log V\,\big(\chi^2 n+\rho Y_0(\chi^2)\big)
         \le C_\chi(1+|\log s|).
$$
因为 $\log^+ E$ 以指数可积，$n$ 用 $L\log L$ 的 Young 不等式。结合 (18)、(19)，所有含 $\chi Du/\sqrt u$ 的一次项均可吸收，得到
$$
       \int\chi^2\frac{u_s^2+|Du|^2}{u}
                            \le C_\chi(1+|\log s|).
\tag{20}
$$
向零积分 $\partial_s\sqrt u$，得 $\int\chi^2 u(s)\le C s^2(1+|\log s|)$。任一小 $s$，用 $u_s=1/e(u)$ 和换元，
$$
        \int\chi^2\int_{u(s)}^{u(2s)}e^2\,dr
           =\int\chi^2\int_s^{2s}\frac{dt}{u_t}
           \ge \frac{s^2(\int\chi^2)^2}{\int\chi^2 u(2s)}
           \gtrsim_\chi\frac1{1+|\log s|}.
$$
二进求和矛盾，定理 3 得证。

### 5.4　未要求物理面积的输运方向

(14) 假定的是某个正密度的输运条件。选 $\rho=\mu_0$ 退回物理膨胀有熵的特例，但 $b_0=0$ 或只要 $\operatorname{div}_y b_0$ 有熵，即可取 $\rho=1$。这允许 $\mu_0$ 沿 $v$ 连测度导数也没有。$n$ 的负部若是任意有限测度而正部仍有熵，结论相同，因 $\log V<0$。若 $\rho$ 只要求有界非负且非零，但加强为 $L^2_vW^{1,2}_y$，则 (18) 可不用，直接把 $\operatorname{div}_y B$ 分部给 $\chi^2\rho$。其余均用同一权吸收，(20) 和最后的换元保留 $\rho$ 即可。

## 6　原 Lipschitz 图只对方向作归一

第 5 节的分母提示，实际图可把 $X$ 本身的膨胀改为**任意给定正归一的方向膨胀**。本节用原始 $t$ 类时图，不需要仿射规，$A,B,C,X$ 如 §1。令
$$
      \lambda=\lambda(x,G(0),Df)
$$
是一致有界、下界正的归一，依赖这些自变量局部 Lipschitz。譬如取 $|X|$ 或 $Df\cdot X$，两者均一致正，后者是 $dt$ 意义的未来速度。令 $Y=X/\lambda$。

**定理 4。** 设 $\rho\ge0$ 有界、$H^{1/2}_{\rm loc}$ 且在内盘不恒为零。以下任一条成立就足以排除 §3 的陡峭时间有平方可积的竖向导数。
1. $\operatorname{div}(\rho Y)=0$。
2. $\rho$ 还有局部正下界，$n=\operatorname{div}(\rho Y)$ 局部属 $L\log L$。
3. $\rho$ 有局部正下界，$n$ 是 $H^{-1/2}_{\rm loc}$ 的签名测度，正部局部为有熵函数及有 $O(r^{2+\alpha})$ 球增长的正测度之和，$\alpha>0$。

第一条允许 $\rho$ 消失，半阶条件直接加在密度本身，无须它的平方根也具半阶。第二、三条不要求物理膨胀是测度。特别可直接测试 $\operatorname{div}(X/|X|)$，即使未先知道 $|X|$ 的半阶正则性。

### 6.1　零锥上的椭圆差商

记 $p=Df$，$\omega=\rho/\lambda$，撇号为平移 $h$，$\Delta$ 为差分，横杠为两点算术平均。两点的零锥等式给
$$
       |\bar X\cdot\Delta p|\lesssim|\Delta G(0)| .
\tag{21}
$$
确实把 $G'[\nu',\nu']-G[\nu,\nu]=0$ 展开成 $\bar G[\nu'+\nu,\nu'-\nu]+\Delta G[\nu',\nu']/2+\Delta G[\nu,\nu]/2$；换成 $2\bar X\cdot\Delta p$ 的额外项至多 $C|\Delta G||\Delta p|^2$。因此
$$
\begin{split}
 \Delta(\omega X)\cdot\Delta p
   &=\bar\omega\Delta X\cdot\Delta p
                    +\Delta\omega\,\bar X\cdot\Delta p\\
   &\ge c(\rho+\rho')|\Delta p|^2
              -C\left(|\Delta G|^2+|\Delta\rho|^2+|h|^2\right).
\end{split}
\tag{22}
$$
这里用了 $|\Delta\omega|\lesssim |\Delta\rho|+(\rho+\rho')(|\Delta p|+|\Delta G|+|h|)$。若不先用 (21)，最后含 $\Delta p$ 的项未必可吸收。

第一条以 $\eta^2\Delta f$ 测 $\operatorname{div}\Delta(\omega X)=0$。截断导数项用 $|\Delta f|\lesssim|h|$ 和
$$
       |\Delta(\omega X)|\lesssim
            |\Delta\rho|+|\Delta G|+|h|+(\rho+\rho')|\Delta p|
$$
后吸收。第二、三条先取局部 $V\in H^{1/2}$，$\operatorname{div}V=n$，再测 $\Delta(\omega X-V)$ 的无散度式。第二条中 $n\in H^{-1/2}_{\rm loc}$ 由 R5-E §9.1 的二进估计，那里有界场换成 $\omega X$ 即可。$\Delta V$ 项以 $\rho$ 的局部正下界吸收。乘 $|h|^{-4}$ 对三维小平移积分得
$$
    \int\!\!\int \eta^2(\rho+\rho')|\Delta p|^2
                                \,\frac{dx\,dh}{|h|^4}<\infty .
$$
于是 $\omega$、$\omega G(0)\nu$ 都是有界半阶函数。这里同时使用了 $0\le\rho\lesssim1$ 和 $\lambda$ 的局部 Lipschitz 依赖。

### 6.2　逆层测试

用 §3 的 $d,e$ 及 $d(u(s,x),x)=s$。与 §5 不同，此处 $\partial_t$ 类时，故 $u\le C s$ 且 $|D_x u|$ 一致有界。以后 $D$ 又是底盘全部三方向。由 R2-F 式 (21) 的真空法向积分，
$$
 \left|\int \chi^2\omega\, C(u)/u\right|
                  \le C_\chi+o(1)\|\chi\sqrt\omega\,Du/\sqrt u\|_2 .
\tag{23}
$$
只需用 $2\omega G(0)\nu$ 的有界半阶延拓。确切地用该延拓乘 $Q$，以 $\chi^2(1-w/u)_+$ 作法向迹的测试。两项中延拓换成 $2\omega G(w)\nu$ 的代价，由同迹差除 $w$ 后的径向 Hardy、$Du$ 一致有界及 $Q\in L^2$ 给 $o(1)$。第一项依 (4) 得左边，第二项以 $|Q|$ 在 $w\le Cs$ 的平方积分和 $\omega$ 有界作 Cauchy，得到右侧的小量。没有对 $\sqrt\omega$ 微分。固定 $s>0$ 时 $u$ 连续正，法向测试在紧内盘上有正下截，不用截断超小值。

由陡峭性得
$$
 c\left(|Du|^2+u_s^2\right)
     \le 2B(u)\cdot Du-C(u)+C_*|B(u)-X|^2
$$
同 R6-F (31)。乘 $\chi^2\omega/u$，把 $B(u)$ 换成 $X$ 的费用由逐线 Cauchy 吸收。分部主项
$$
       2\int \chi^2 \rho Y\cdot D\log u
        =-2\int\log u\,d(\chi^2 n+\rho Y\cdot D(\chi^2)\,dx).
$$
用 $s^2/E\le u\le Cs$，其中 $E(x)=\int e^2dw$。有熵部分如 §5；若正测度有球增长，$\{u<r\}$ 的 $r$ 邻域在 $\{u<C r\}$ 内，体积至多 $C r\|E\|_1/s^2$。取极大 $r$ 分离集覆盖，给测度上界 $C\min(1,r^\alpha/s^2)$，按 $dr/r$ 积分至多对数。负部可丢弃。故得到 (20) 的带 $\omega$ 版本，最后沿竖线换元也带同一权，取 $\int\chi^2\omega>0$ 即矛盾。定理 4 得证。

## 7　整组逆图共用的耗散测试

进一步，(14) 里面的熵条件在 $\rho=1$ 时可完全去掉。关键是测试密度可以依赖 $s$，但必须同时测到 $0<t<s$ 内足够多的逆图。只在每个正 $t$ 上控制一个随 $t$ 变的权，不能沿 $t$ 积分恢复 $u(s)$ 的估计。

**定理 5。** 在 §5 的仿射图中，只要求
$$
              \operatorname{div}_y b_0
                      \text{ 是局部有限签名测度}
\tag{24}
$$
便有定理 3 的否定结论。对 (24) 不要求 $H^{-1/2}$、球增长或正负部的熵界。

### 7.1　一个有界权

先在固定较大周期盒中用光滑向量场 $Y$，令 $d=\operatorname{div}Y$。取光滑严格正函数 $a$。记 $D$ 为若干指定坐标方向的梯度，本节中只取角向。对于 $\epsilon>0$，$N>0$，取 $k\ge d_-$ 光滑，$k\le d_-+1$。求周期解
$$
    \operatorname{div}(\rho Y)
        -D\cdot (a D\rho)-\epsilon\Delta\rho+(N+k)\rho=N .
\tag{25}
$$
$\Delta$ 取全部方向。由能量强制性或最大值原理和椭圆理论有唯一解。零阶非散度系数 $N+k+d\ge N$，故
$$
  0\le\rho\le1,\qquad
  \int(1-\rho)\le N^{-1}\int k,\qquad
  \int a|D\rho|^2+\epsilon\int|\nabla\rho|^2\le N\,|\mathrm{盒}|.
\tag{26}
$$
第二式由积分方程，第三式用 $\rho$ 测，$k+d/2\ge0$。只要 $d_-$ 总量有界，$N$ 固定取大即可使任一固定截断 $\chi\ne0$ 下 $\int\chi^2\rho$ 有正下界。

也可用于内盘的连续 $Y$ 且 $d$ 为测度。先取稍大内支截断，零延拓为周期场，光滑卷积；$d$ 的测度范数因而有统一上界。$a$ 可为连续正函数，内盘上与 $s$ 有关，固定 $s$ 先延拓再一致逼近。选全体逼近使相对误差小于一半，(26) 第三式对原 $a$ 也成立。所有分部等式固定 $s$ 先作逼近，最后让 $\epsilon\to0$ 并消掉逼近误差。权本身无须有极限。

若 $\ell=\log a<0$ 在所测内盘，$\ell\in W^{1,2}_{\rm loc}$，则对非负测试 $\chi^2$ 有
$$
 \int\chi^2\rho\, Y\ell
       \le C_\chi\left(1+\int_{\operatorname{supp}\chi}|\ell|\right)
             +C_\chi\|\chi\sqrt a\,D\ell\|_2+o(1).
\tag{27}
$$
$C_\chi$ 允许依赖 $N$ 和向量场上界，设 $a$ 在所测内盘小于一。确实，用 $\chi^2\ell$ 测 (25) 再整理，出现 $-N(1-\rho)\chi^2\ell+k\rho\chi^2\ell$；第二项非正。扩散项以 (26) 作 Cauchy，打在截断上的用 $a\ell^2\lesssim1$，全方向带 $\epsilon$ 的误差为 $O(\sqrt\epsilon\|\chi^2\ell\|_{W^{1,2}})$。向量场的替换误差用一致逼近和 $\|\nabla\ell\|_1$。这里所有 $o(1)$ 只指固定 $s$ 的逼近，不声称 $\|\nabla\ell\|_1$ 对小 $s$ 一致。

### 7.2　先平均再取对数

反设 $e$ 平方可积，固定几乎任一小 $s>0$，选 $0<\tau<s/2$ 使 $u(\tau)\le u(s)/2$ 在整个所用内紧盘上一致。可由均匀收敛和 $\min u(s)>0$ 选取。下文横杠用一半质量在 $\tau<t<s$ 作均值，另一半质量取在 $t=s$ 的点值，选 $s$ 使 (19) 等在此层几乎处处成立，$u=u(t,v,y)$，$u_t$ 是时间差变量的导数。采用
$$
       a=\overline V,\qquad B_*=\overline P/a,\qquad
       Q=\frac{\overline{u_t^2+|Du|^2}}a .
$$
则
$$
      a\asymp\overline u,\qquad Q\gtrsim u(s)/s^2,\qquad
      a\ge c s^2/E .
\tag{28}
$$
中式用 $\overline{u_t^2}\ge \tfrac12(u(s)-u(\tau))^2/(s-\tau)^2$；右式可只取 $3s/4<t<s$。由于 $\tau>0$，$a$ 连续正且局部 $W^{1,2}$，$\log a$ 同样。取 $s$ 充分小使 $a<1$。$K$ 保持 §5.3 的记号。逐线有
$$
        |B_*-b_0|\lesssim\sqrt a\,K,\qquad
        \sqrt a\,|D\log a|\lesssim \sqrt Q+K .
\tag{29}
$$
首式关键是 $a\asymp u(s)$，这是横杠中保留末端点值的原因，否则 $\overline{u^{3/2}}/a$ 有可能大于 $\sqrt a$。第二式对 $DV$ 的末端项和积分项分别作 Cauchy 即得。

把 (16) 先取横杠再除 $a$，$B$ 全部换成 $B_*$。同一代数仍给 (17) 型等式，其中花括号与 $c$ 项均先取横杠再除 $a$。由 $u\le u(s)\lesssim a$，$|b(u)-B_*|\lesssim\sqrt a K$，花括号除 $a$ 后控制在 $C(K^2+K\sqrt Q)$。故由 (19)
$$
       c Q \le Y_0\log a-\tfrac12\operatorname{div}_y B_*
                    +C_*\big(K^2+K\sqrt Q+\sup|c(r,\cdot)|\big).
\tag{30}
$$
式中 $c>0$ 为固定常数，$\sup|c(r,\cdot)|$ 指 (15) 的真空量。为免符号歧义，以下只把最后一项当作固定的可积上界。

以 (25) 的 $\chi^2\rho$ 乘 (30)，$Y=Y_0$。$\int|\log a|\le C(1+|\log s|)$，故 (27) 和 (29) 控制第一项。第二项中 $\operatorname{div}_y b_0$ 是测度，对光滑权只付固定常数；余项对 $B_*-b_0$ 分部，由 (26)、(29) 控制
$$
       \int |D(\chi^2\rho)|\,|B_*-b_0|
                             \lesssim_\chi \|K\|_2 .
$$
不过 (27) 右端是**无权** $\|\chi\sqrt a D\ell\|_2$，不能直接据此吸收。以下强化 (26) 的第三项。

$\rho$ 在光滑问题中严格正。用 $\log\rho$ 测 (25)，输运项给 $\int \rho d$，$N(\rho-1)\log\rho\ge0$，且 $k\rho\log\rho\ge-k/\mathrm e$。所以
$$
       \int a |D\rho|^2/\rho
            +\epsilon\int|\nabla\rho|^2/\rho
                 \le C\int k .
\tag{31}
$$
在 (27) 的 Cauchy 中改用 (31)，末项便换成 $C_\chi\|\chi\sqrt{a\rho}\,D\ell\|_2$。由 (29) 可以吸收。故
$$
            \int\chi^2\rho Q\le C_\chi(1+|\log s|).
\tag{32}
$$
取逼近足够细使所有固定 $s$ 的误差不超过一，无需在 $\rho$ 中取极限。按 (26) 固定 $N$ 后，对几乎任意小 $s$ 得到一个 $[0,1]$ 权 $\eta_s=\chi^2\rho$，满足
$$
          \int\eta_s\ge c_*>0,\qquad
                    \int\eta_s u(s)\le C s^2(1+|\log s|).
\tag{33}
$$
截断取 $0\le\chi\le1$。用这一权在 $s/2<t<s$ 的竖线换元中作 Cauchy，即得 $\int\int_{u(s/2)}^{u(s)}e^2\gtrsim(1+|\log s|)^{-1}$。选几乎任意起始小 $s_0$ 的全部二进后继，求和矛盾。定理 5 得证。

这个方法避开了 $\log u$ 对任意测度的直接积分。人工耗散只用于构造测试密度，扩散尺度由整组逆图决定，没有对真实真空解或生成线增加扩散。

## 8　任意原图的测度输运和真空迹的方向导数

这里把 §7 用回原 Lipschitz 图，允许真空迹含粗的方向导数。此处的控制不同于 (1) 的逐尺度代价，也不同于要求某个锥差的一侧为 $O(w)$。

设 $0<c\le\omega\le C_*$，
$$
     Y=\omega X,\qquad n=\operatorname{div}Y\in\mathcal M_{\rm loc},
     \qquad L^b=2\omega G^{bc}(0)\nu_c\in H^{1/2}_{\rm loc}.
\tag{34}
$$
均为底面量。后一半阶条件例如在 §6 的归一 $\omega=1/\lambda$ 且 $n\in H^{-1/2}$ 时由 (22) 推出。取 $L$ 的任一有界 $W^{1,2}$ 延拓 $P$，令
$$
          \mathcal K=\operatorname{Tr}_{w=0}
                    \big(P^b\nu_\alpha Q^\alpha_{tb}\big).
$$
用 (4) 的 $Q$，散度在 $L^1$，迹按 R2-F §8.2 的正 $w$ 分量取，独立于延拓。假设在一个非空开盘有
$$
       \mathcal K=\beta+\operatorname{div}(Y f_*),\qquad
       \beta\in\mathcal M_{\rm loc},\qquad
       f_*\in H^{1/2}_{\rm loc}\cap L^\infty .
\tag{35}
$$

**定理 6。** 在 (34)、(35) 下，§3 的陡峭时间仍不可能有局部平方可积的竖向导数至顶。

### 8.1　整组图测试法向迹

与 §7.2 同样取 $\tau$ 及横杠，置
$$
       a=\overline u,\qquad Q_*=\overline{u_t^2+|Du|^2}/a,\qquad
       \ell=\log a .
$$
此处 $D$ 为底盘的全梯度。$a$ Lipschitz，斜率一致有界；$a\asymp u(s)$，$Q_*\gtrsim u(s)/s^2$，$\sqrt a |D\ell|\le\sqrt{Q_*}$。取 (25) 中 $D$ 为全梯度，$Y$ 只知有界可测时改用 $L^1$ 卷积逼近。固定 $s$，$\ell$ 为 Lipschitz，故 (27) 中替换 $Y$ 不会产生问题。下面简称 $A_*=\|\chi\sqrt{\rho Q_*}\|_2$。

用
$$
          \Psi(w,x)=\chi^2\rho\,a^{-1}\overline{(u-w)_+}
$$
作法向迹测试的延拓。$0\le\Psi\le\chi^2$，底值 $\chi^2\rho$，支在 $w\le 2a$。直接对全梯度估计，
$$
     \|D_x\Psi\|_{L^2(dw dx)}
            \lesssim_\chi 1+\|\sqrt a D\rho\|_2+A_* .
$$
例如正部的导数绝对值均值至多 $\sqrt{aQ_*}$，对区间长度 $2a$ 作积分即可。$-\partial_w\Psi=\chi^2\rho\,a^{-1}\overline{1_{\{w<u\}}}$。把 $P$ 换成 $2\omega G(w)\nu$ 的误差用 $w|\partial_w\Psi|\lesssim1$、Hardy 和 $Q^\alpha_{tb}\in L^2$ 控制。同 (4) 径向积分即给
$$
 \left|\int\chi^2\rho\omega\,\overline{C(u)}/a
                    -\langle\mathcal K,\chi^2\rho\rangle\right|
                       \le o_{s\to0}(1)(1+A_*) .
\tag{36}
$$
所有小量在 (26) 的权中一致。这里 $Q_*$ 是非负能量，勿与原坐标的真空量 $Q^\alpha_{tb}$ 混淆。

### 8.2　用耗散方程配对真空迹

对 (35) 中 $f_*$ 取有界 $W^{1,2}$ 延拓 $F$，用
$$
               g_a(x)=\frac1a\int_0^a F(w,x)\,dw .
$$
由 $Da$ 一致有界和逐线 Cauchy，
$$
        \|g_a\|_\infty\le C,\qquad
        \|(f_*-g_a)/\sqrt a\|_2+\|\sqrt a Dg_a\|_2=o_{s\to0}(1).
$$
因此在 $\int f_* Y\cdot D(\chi^2\rho)$ 中可先以 $g_a$ 替换，误差由 (26) 控制。再将 $Y$ 换成 (25) 里的逼近场；固定 $s$，$\min a>0$，用 $L^2$ 逼近及 (26)。用 $\chi^2 g_a$ 测 (25)，扩散项由上式和 (26) 控制，零阶项因 $\int k$ 有界也受控，截断导数项直接有界。由此
$$
                   |\langle\mathcal K,\chi^2\rho\rangle|\le C_\chi .
\tag{37}
$$
这里没有对 $\beta$ 或 $n$ 乘 $\log a$。

现在把 §6.2 末尾的陡峭不等式取横杠，再乘 $\chi^2\rho\omega/a$。$B(u)$ 换成 $X$ 的费用由其逐线平方误差 $\lesssim u\int_0^{u(s)}|\partial_w G|^2$ 及 Cauchy 吸收。剩下
$$
         c A_*^2 \le 2\int\chi^2\rho\,Y\ell
                 -\langle\mathcal K,\chi^2\rho\rangle + o(1)(1+A_*).
$$
用 (27) 的 (31) 加强、(37) 和 $\int|\ell|\lesssim 1+|\log s|$，即得 (32) 的 $Q_*$ 版本。照 (33) 换元即证定理 6。

### 8.3　去掉原函数的有界性

事实上以下条件也可代替 (35)，此时同时要求 $Y\in H^{1/2}_{\rm loc}$。
$$
        \mathcal K=\beta+Y\cdot D f_*,
       \qquad \beta\in\mathcal M_{\rm loc},\qquad
                         f_*\in H^{1/2}_{\rm loc}.
\tag{38}
$$
这里 $Y\cdot D f_*$ 用 $\langle D f_*,Y\phi\rangle$ 定义，不需要把无界 $f_*$ 乘 $n$。两种写法在 $f_*$ 连续有界半阶时相差测度。

先取任一 $W^{1,2}$ 延拓 $F$，$g_a$ 仍按 §8.2。则 $\|g_a\|_2\lesssim1$，$\|\sqrt a Dg_a\|_2=o(1)$。有对固定内盘支集上所有有界 $W^{1,2}$ 测试 $\phi$ 的一致估计
$$
 \big|\langle Y\cdot D(f_*-g_a),\phi\rangle\big|
               \le o(1)\left(\|\phi\|_\infty+\|\sqrt a D\phi\|_2\right).
\tag{39}
$$
取延拓 $G_*=\eta(w/a)(F-g_a)$，$\eta$ 如 (18)。由 $Da$ 一致有界，$\|\nabla_{w,x}G_*\|_2+\|G_*/a\|_2=o(1)$。延拓 $Y$ 为有界 $W^{1,2}$ 场 $\widetilde Y$。将
$$
            \int (D_i G_*)(w)\widetilde Y^i(w)\phi\,dx
$$
对 $w$ 求导后积分到零。把 $D_i\partial_w G_*$ 的空间导数移给 $\widetilde Y^i\phi$，其中 $\phi$ 的导数只在 $w<a$ 参与，其 $L^2(dw dx)$ 范数即 $\|\sqrt a D\phi\|_2$。所得估计为 (39)，底面的对偶等式由迹逼近，亦可先在整个欧氏空间局部化后用 $W^{1,2}$ 的标准半阶连续切片代表。此证明不要求 $\nabla Y$ 的经典边界值。

写
$$
          z=\ell-g_a/2,\qquad
          \Phi(z)=-\log(1+\exp(-z)),\qquad
          \gamma=\Phi'(z)=1/(1+\exp z).
$$
$\Phi\le0$，$0<\gamma\le1$，$|\gamma'|\le\gamma$。在 (36) 和陡峭不等式里都把 $\chi^2\rho$ 换成 $\phi=\chi^2\rho\gamma$，将 $A_*$ 换成 $A'=\|\chi\sqrt{\rho\gamma Q_*}\|_2$。因为
$$
   \|\sqrt a D\phi\|_2\lesssim 1+A',
$$
(36) 同样成立。若 $\beta$ 为奇异测度，先以光滑紧支测试在 (38) 中使用 $|\langle\beta,\phi\rangle|\le\|\beta\|\|\phi\|_\infty$，再按有界且强 $W^{1,2}$ 逼近。$\mathcal K$ 属 $H^{-1/2}+L^1$（如 R7-F §8 的延拓分部），$Y Df_*$ 由同 (39) 的延拓公式也可如此取极限；不需指定 $\phi$ 在测度零容量集上的值。

合并 (39)，主项恰为
$$
        2\int\chi^2\rho\gamma\,Y(\ell-g_a/2)
                             =2\int\chi^2\rho\,Y\Phi(z).
$$
在 (27)、(31) 的分部里以 $\Phi(z)$ 作测试，利用非正性，$\int|\Phi(z)|\lesssim1+|\log s|$，$\int a|\Phi(z)|^2\lesssim1$，以及 $\|\chi\sqrt{a\rho}\,D\Phi(z)\|_2\lesssim1+A'$。于是 $(A')^2\lesssim1+|\log s|$。因 $\ell\to-\infty$ 一致而 $g_a$ 在 $L^2$ 有界，$\gamma\to1$ 依测度，(33) 所需权 $\chi^2\rho\gamma$ 仍有统一正质量。即得同样矛盾。

这里必须区分 (38) 与 $f_*\in H^{1/2}$ 时的 $\operatorname{div}(Y f_*)$。把不受控的测度乘积当作已经有界会遗漏一项。

### 8.4　应用于一般平顶的横向迹

设 R7-F §6 的一般平顶，
$$
     J=\sqrt{|\det g|},\quad B^i=G^{ri},\quad X=B(0),
     \quad \mathfrak C=J^{-1}\operatorname{div}(J G^{r\cdot}).
$$
$\partial_r$ 严格过去类时。用 $t=-r+v(x)$ 为图时，$v$ 可局部取使 $dt$ 类时的固定线性函数，$f=v$，从而 $w=r$。也可直接在 $r$ 坐标中计算真空迹。保持 $g$ 连续 $W^{1,2}$。若 $0<c\le\omega\le C_*$ 连续且有界半阶，$\operatorname{div}(\omega X)$ 为测度，R7-F (17) 的 $\mathfrak C_0$ 为测度，则定理 6 适用。特别地若 $X$ 的一个正归一方向散度为测度，这里只要再检验一个标量的迹，完全不用检验 $G^{rr}$ 在各层的正部或负部。

证明如下。按 R7-F (16) 的恒等式和 (4)，
$$
   \mathfrak C = \big(\partial_r G^{rr}+G^{rr}\partial_r\log J\big)
                              +\operatorname{div}_x B+B\cdot D\log J .
$$
用 $\omega$ 的正有界连续 $W^{1,2}$ 延拓 $\Omega$ 乘，取底迹，得
$$
        \mathcal K
         =\omega\mathfrak C_0-\operatorname{div}Y
                    +Y\cdot D(\log\omega-\log J_0).
\tag{40}
$$
确切说，先以固定底测试在 $0<r<R$ 上平均。左端对应的加权通量迹按 (4) 所用延拓计算，$P=2\Omega G\nu$ 可直接选。$\mathfrak C$ 的平均用 R7-F (17)，$\Omega$ 对 $\mathfrak C_0$ 测度一致收敛，选择光滑化延拓或其正截断即可。该公式中散度项 $\operatorname{div}P(r)$ 的 $P$ 是 R7-F 的径向原函数，$\sup_{r<R}|P(r)|$ 的 $L^2$ 范数为 $o(\sqrt R)$，乘 $\partial\Omega$ 后平均仍趋零。其余项先将 $\Omega$ 移入 $\operatorname{div}_x B$，再由连续有界半阶迹及强半阶切片收敛配对。因而 (40) 成立，满足 (38)。在这个推论中 $\omega$ 例如可取 $1/|X|$，或选择任一给定的正有界连续半阶积分因子。

同样，若 $\mathfrak C_0$ 为测度加 $X\cdot Df_*$，其中 $f_*$ 仅半阶，(40) 在乘积意义下仍成立，把新项归入 $Y\cdot D f_*$ 即可。证明取光滑的正深度延拓 $\Omega$，$X\Omega(r)$ 在底面强半阶收敛，故同一分部合法。

## 9　仿射图中任意有界正归一的测度散度

**定理 7。** 在 §5 的仿射几何中，若对某个 $H^{1/2}_{\rm loc}$ 且局部上下有正界的密度 $\sigma$ 有
$$
              n=\operatorname{div}(\sigma Y_0)\in\mathcal M_{\rm loc},
\tag{41}
$$
则定理 3 的结论成立。特别允许物理膨胀仅为测度，取 $\sigma=\mu_0$。本节的额外处理是零径向逆图没有先验的一致角斜率，对 $v$ 的斜率也可很大，不能直接拿 §8 的各向同性测试作替换。

### 9.1　对纵向陡坡降低耗散

保持 §7.2 中含末端原子的横杠，记
$$
    b_*=\overline u,\quad a=\overline V,\quad
    Q_1=Q+\overline{\big(Y(u)u+H(u)/2\big)_+}/a,\quad
    J_*=1+\overline{|\partial_v u|}.
$$
$b_*$ 是标量，与平移 $b$ 区分。固定 $\tau,s$ 时 $Q_1,J_*$ 有界，$a\asymp b_*\asymp u(s)$。令 $K$ 现包含 $H_r$ 以及 $\partial b,\partial\mu$ 的径向平方积分平方根。由 (19)，(30) 左侧可换成 $c Q_1$，只需减小 $c$ 并增大 $K^2$ 项的常数。另一方面，$|H(u)|\lesssim\sqrt u K$，用 $\partial_v u=Y(u)u+b(u)\cdot Du$ 得
$$
   J_*\lesssim1+a(Q_1+K^2),\qquad
   \frac{(J_*-1)^2}{a J_*}\lesssim Q_1+K^2 .
\tag{42}
$$
第二个估计对 $\overline{|\partial_v u|}\lesssim a(Q_1+K^2)+\sqrt a(\sqrt{Q_1}+K)$ 分 $a(Q_1+K^2)$ 大小即可。因而对 $D$ 仍只取角梯度，有
$$
      \sqrt a\,|D\log a|+\sqrt{a/J_*}\,|\partial_v\log a|
                             \lesssim\sqrt{Q_1}+K .
\tag{43}
$$
确实 $|\partial_v a|\lesssim J_*-1+\sqrt a K$。

在 (25) 里漂移换成 $Z=\sigma Y_0$ 的光滑卷积，扩散矩阵换成
$$
              \mathsf A=\operatorname{diag}(a/J_*,a,a)
$$
依次对应 $v,y^1,y^2$。固定 $\tau,s$ 时这是有界一致正定的可测矩阵，故无需 $\epsilon$。弱解存在唯一由同一强制性，正下界和上界一用常数比较，正下界可依赖该次卷积。因而 (26)、(31) 都成立，导数平方换成 $\mathsf A$ 二次型。下文用这个 $\rho$ 对 (30) 乘 $\chi^2\rho\sigma$。记 $A_1=\|\chi\sqrt{\rho Q_1}\|_2$。由 (43)、(27) 和 (31)，主项 $\int\chi^2\rho Z\log a$ 至多 $C(1+|\log s|+A_1)$；固定 $\tau,s$ 以 $L^2$ 近似 $Z$，$\log a\in W^{1,2}$ 已够。

### 9.2　平移差的半阶分部

须控制 $\langle\operatorname{div}_y B_*,\chi^2\rho\sigma\rangle$。先将 $B_*$ 换成 $b_0$。仍取 §5.3 的径向迹延拓，现用
$$
                 R=\eta(r/b_*)\,(B_*-b(r)).
$$
$|B_*-b_0|\lesssim\sqrt a K$，$|D B_*|\lesssim(K+\sqrt Q)/\sqrt a$，后式由商求导和 $|D b_*|\lesssim\sqrt{a Q}$ 所用的同一 Cauchy 界得出。因此
$$
      \int\chi^2\rho |\nabla_{r,y}R|^2\,dr\,dv\,dy
                   \lesssim 1+A_1^2,\qquad
      \int_{0}^{b_*}|\partial_r R|^2\,dr\lesssim K^2 .
$$
取 $\sigma$ 的有界 $W^{1,2}$ 延拓 $\Sigma$。像 (39) 那样，对 $\int\operatorname{div}_y R\,\chi^2\rho\Sigma$ 求径向导数再把角导数转移。两延拓导数相乘的项由第一式和 Cauchy 控在 $O(1+A_1)$；打在 $\rho$ 上的项用第二式及 $\int a |D\rho|^2\lesssim1$。故替换代价至多 $C(1+A_1)$。零端配对可先对 $\rho$ 作有界强 $W^{1,2}$ 逼近再取极限。固定 $\tau,s$ 下上述延拓均在所需角向迹类中。

### 9.3　归一的对数

设 $f_*=\log\sigma$，是有界半阶函数。作为半阶配对有
$$
      \sigma\,\operatorname{div}Y_0
                    =(1+f_*)n-\operatorname{div}(f_* Z).
\tag{44}
$$
以光滑逼近 $Y_0,\sigma$ 验证，$\sigma$ 的逼近保持同一正的上下界。光滑恒等式中各乘积强半阶收敛后和弱导数配对即可；有界序列的强半阶乘积可由差商公式和一致可积性得到。$n$ 既是测度又为负半阶，故 $(1+f_*)n$ 给有界测度，以有界强半阶逼近先检验对光滑测试的统一界，再用于有界 $W^{1,2}$ 测试。无须指定 $\sigma$ 的某个逐点代表。

对 $\operatorname{div}(f_* Z)$ 依 §8.2 近似 $f_*$，改用 $g=b_*^{-1}\int_0^{b_*} F\,dr$，$F$ 是 $f_*$ 的有界 $W^{1,2}$ 延拓。将 $K$ 再增大以含该延拓的逐线导数平方积分平方根。此时
$$
 \frac{J_*}a|f_*-g|^2+
                 \mathsf A[\nabla g,\nabla g]
                      \lesssim K^2+Q_1 .
\tag{45}
$$
第一项先用 $|f_*-g|\le C\min(1,\sqrt a K)$ 和 (42)，第二项用
$|D b_*|\le\sqrt{aQ}$、$|\partial_v b_*|\le J_*-1$ 及 (42)；上限导数前系数 $F(b_*)-g$ 只须有界。

故 $\int f_* Z\cdot\nabla(\chi^2\rho)$ 中替换 $f_*$ 为 $g$ 的代价由 (31)、(45) 受控于 $C(1+A_1)$。然后同 §8.2 用 $\chi^2 g$ 测密度方程，扩散项仍由 (31)、(45) 控制，零阶和截断项有界。取漂移逼近足够精细，使固定 $\tau,s$ 下余差至多一即可。由 $\operatorname{div}_y b_0=-\operatorname{div}Y_0$ 和 (44) 得所需界。

合并三步，得 $A_1^2\lesssim 1+|\log s|+A_1$。按 (28)、(33) 完成竖线矛盾，定理 7 得证。

## 10　用二维真空约束分析粗法向迹

现在不给横向标量迹加测度条件。下面按切向频率逐带求出 (38) 所需的沿生成方向原函数。关键代数消去用到四维，即屏幕二维。这里先给出一个对体内二次源多要求一个对数矩的版本，再记录无对数矩时究竟剩下哪一项。

**定理 8。** 在一般平顶 $r=0$，设内侧光滑真空，$g$ 到顶连续、非退化、$W^{1,2}$，$\partial_r$ 严格过去类时，顶面类光。取 $\omega$ 正、上下有界且 $H^{1/2}$，$Y=\omega G^{r\cdot}_0$ 的切向部分。则在
$$
        \int_{0<r<r_0}(1+|\log r|)|\partial g|^2\,dr\,dx<\infty
\tag{46}
$$
局部成立时，(38) 成立。若另有 $\operatorname{div}Y$ 是测度，则 §8.3 排除 §3 的陡峭时间。未要求任何一侧的锥差速率，没有事先引入仿射坐标。(46) 可减弱为下述 (48) 的 $E_{ij}$ 具有绝对可积的对数矩。

### 10.1　两个通量

用切向坐标 $x=(x^1,x^2,x^3)$，以 $i,j,k$ 表示切向指标。令
$$
   Q^\alpha_{ab}=\Gamma^\alpha_{ab}
                  -\delta^\alpha_b\partial_a\log J,\qquad
   V=g^{-1}dr,\quad R=\partial_r-\tfrac12g_{rr}V .
$$
$V,R$ 在底上满足 $g(V,V)=g(R,R)=0,\ g(V,R)=1$。用 $\omega$ 的有界正 $W^{1,2}$ 延拓 $\Omega$。以下通量是坐标分量，散度不另带体积因子。
$$
      T^\alpha=2\Omega J R^a V^b Q^\alpha_{ab}.
\tag{47}
$$
顶上 $T^r$ 的正 $r$ 分量迹等于 $-\mathcal K$，因为 (4) 中 $\partial_t=-\partial_r$，而加入 $V^a V^b Q^\alpha_{ab}$ 不改变这个迹。后者的径向分量是 $-V^a\partial_a g^{rr}/2-g^{rr}V^a\partial_a\log J$。在 $0<r<\delta$ 取均值，$g^{rr}$ 的 $L^2$ 范数是 $o(\delta)$，直接或在切向分部后乘全部 $W^{1,2}$ 系数仍趋零。

第二个通量以 $Q^\alpha_{ij}$ 为基准，把 $Q^r_{ij}$ 中所有切向导数移走。写
$$
       Q^r_{ij}=-\tfrac12 g^{rr}\partial_r g_{ij}
                   +L^{k,ab}_{ij}(g)\partial_k g_{ab},
$$
其中 $L\partial_k g$ 是
$\tfrac12 g^{r\alpha}(\partial_i g_{\alpha j}+\partial_j g_{\alpha i})
 -\tfrac12 g^{rk}\partial_k g_{ij}$。定义
$$
 \begin{split}
    U^r_{ij}&=-\tfrac12g^{rr}\partial_r g_{ij},\qquad
    U^k_{ij}=Q^k_{ij}+L^{k,ab}_{ij}(g)\partial_r g_{ab},\\
    E_{ij}&=\partial_\alpha U^\alpha_{ij},\qquad
                       |E_{ij}|\lesssim|\partial g|^2 .
 \end{split}
\tag{48}
$$
上界来自真空和混合导数交换。$U^r_{ij}$ 的顶迹为零，因在薄层平均同样可用 $g^{rr}$ 的 $o(\delta)$ 界。$E_T=\partial_\alpha T^\alpha$ 也可积，界为 $C(|\partial g|^2+|\partial\Omega|^2)$，**不对 $E_T$ 要求对数矩**。

另用 R7-L (25) 在各内层的三个动量约束
$$
      \partial_j F^j_i=Q_i,\qquad
     |Q_i|\lesssim|\partial g|^2,\qquad F^j_i
                \text{ 为系数光滑的一阶线性式}.
\tag{49}
$$
其冻结主部就是 $2J\operatorname{Ric}(V,\partial_i)$。这里 (49) 的 $Q_i$ 与 (47) 的 $Q^\alpha_{ab}$ 不同。

### 10.2　固定零平面的符号抵消

在底面一点冻结全部零阶系数。取常标架 $(R,V,e_1,e_2)$，后两者为与 $R,V$ 正交的正交单位屏幕基底。三条切向基矢是 $V,e_1,e_2$。写切向导数符号为 $(\lambda,k_1,k_2)$，即沿 $V$ 的导数符号为 $\lambda$，沿 $e_A$ 的为 $k_A$。以下将导数形式地写作实变量，作 Fourier 乘子时统一代入 $i\xi$。称 \(h\) 为入射的任意对称张量，$p_{ab}=R h_{ab}$ 是独立的一阶量。主要分量记为
$$
       M=h_{RV},\quad B_A=h_{VA},\quad C_{AB}=h_{AB},
       \quad P_A=p_{VA},\qquad \tau=C_{11}+C_{22}.
$$
注意 $V,R,e_A$ 都按**常**标架对坐标一阶量线性组合，不对标架求导。

首先 $T^r_{\rm lin}=\omega J p_{VV}$。在 $\lambda=0$ 时按 (49) 取两个屏幕约束，除以 $J$ 正好给
$$
        k_A p_{VV}+k_A k\cdot B-|k|^2 B_A .
$$
这是 R7-L §6.2 第二行。点乘 $k$ 消去全部 $B$ 项。置 $D_0=\lambda^2+|k|^2$。因此在任意非零频率，存在恒等式
$$
     T^r_{\rm lin}
      = Y^i\partial_i \mathcal L_{-1}(\partial g)
          +\mathcal M_{-1}(\partial_j F^j_{i,\rm lin}).
\tag{50}
$$
$\mathcal M_{-1}$ 即上述点乘再乘 $\omega/D_0$，带标架变换；残差在清除分母后为含因子 $\lambda$ 的多项式，除以 $Y^i\partial_i=\omega J\lambda$ 后给作用于全一阶量的光滑负一阶乘子 $\mathcal L_{-1}$。例如纯切向一次项除 $\lambda$ 后可写为零阶乘子乘 $h$，再以非零切频把 $h$ 表为切向导数的负一阶乘子。这些表达式只含切向乘子，不对未知法向射流再求径向导数。

第二步才是将内层式传回顶面所需的抵消。在 $\lambda=0$，
$$
 \begin{split}
  (\omega J)^{-1}\partial_i T^i_{\rm lin}
                              &= k\cdot P-|k|^2 M,\\
  \partial_i U^i_{AB,\rm lin}
    &=\tfrac12\{k_A(Ck)_B+k_B(Ck)_A-|k|^2 C_{AB}\}
         -k_Ak_B(M+\tau/2)
         +\tfrac12(k_A P_B+k_B P_A).
 \end{split}
\tag{51}
$$
后一式末项来自 (48) 的修正，因 $\partial_r=R+g_{rr}V/2$，在 $\lambda=0$ 时与 $R$ 给同一 $p$。对 $U_{AB}$ 的屏幕指标先在原切向指标上线性组合，再取散度符号。也可直接算 $Q^C_{AB}$ 并补上 $k_i L^i\partial_r g$。取
$$
         \Pi^{AB}=\frac{2k_Ak_B-\delta_{AB}|k|^2}{D_0}.
$$
$\lambda=0$ 时，用 $\Pi$ 缩并 (51) 第二式，**恰等于第一式右边**。在屏幕旋转到 $k=(k_1,0)$ 时即取两个角对角分量之差，所有 $C$ 项相消。因而在一般频率，可再按刚才的多项式除法得到
$$
       \partial_i T^i_{\rm lin}
        = \mathcal M_0(\partial_i U^i_{ab,\rm lin})
                       +Y^i\partial_i \mathcal L_0(\partial g).
\tag{52}
$$
这里 $\mathcal M_0$ 对切向张量先取屏幕分量再用 $\omega J\Pi^{AB}$ 缩并，$\mathcal L_0$ 是作用于全一阶量的光滑零阶乘子。若把分母误取为纯 $|k|^2$，则沿 $k=0$ 方向会凭空引入乘子奇性，故 (50)、(52) 都用 $D_0$。旋转屏幕不影响这些式子，可在参数空间的有限片上光滑取标架。

### 10.3　冻结系数所付的可和误差

下述细节用于确保 (50)、(52) 真正给出分布恒等式。取普通光滑二进环带 $\Delta_j$，尺度 $\delta=2^{-j}$，低频保留一块。只在较小内盘上求值，所有输入在稍大盘内乘固定截断。以下按恒等式组合切向卷积后才在输出点 $x$ 代入冻结系数。各乘子与 $\Delta_j$ 合成的卷积核及有限次数的参数导数都有界于
$$
              C_N\delta^{-d}\delta^{-3}(1+|z|/\delta)^{-N},
$$
$d=-1,0,1$ 为乘子的阶。这是由固定紧环带上的光滑性和缩放得到。截断的导数项支在距离输出盘固定正距离处，代价比任意幂 $\delta$ 还小，因核可取任意 $N$，所有输入在所用厚带平均的范数至多损失 $\delta^{-1}$。具体地，冻结 (50)、(52) 时以截断后的度量分量作线性输入，真通量和 (49) 也用同一截断，所有打到截断上的导数都如此处理。(47) 的无乘子原始迹则先乘截断本身。

记 $z=(g,\Omega)$，$z_0=(g_0,\omega)$。对某个 $l^2$ 数列 $d_j\ge0$ 可同时取
$$
 \begin{split}
 &\int_0^{2\delta}\|\partial z(r)\|_2\,dr\le\sqrt\delta\, d_j,\qquad
  \sup_{r\le2\delta}\|z(r)-z_0\|_2\le\sqrt\delta\,d_j,\\
 &\int K_\delta(v)\|z_0(\cdot-v)-z_0\|_2\,dv\le\sqrt\delta\,d_j,\qquad
  \|\nabla z_{0,\delta}\|_2\lesssim d_j/\sqrt\delta .
 \end{split}
\tag{53}
$$
$K_\delta$ 是上述快速衰减主核去掉 $\delta^{-d}$ 的部分，$z_{0,\delta}$ 为标准平滑。第一式把 $r$ 分带，逐带 Cauchy 再卷积可和的几何数列。第二行来自边界 $H^{1/2}$ 差商积分，先在每个核内用 Cauchy，求和时 $\sum_j \delta^{-1}K_\delta(v)\lesssim |v|^{-4}$。系数的光滑函数可照此估计。本节估计均是局部的，差商需要时先将 $z_0$ 作有界半阶延拓。

因此，凡下列操作
- 对 $[\delta,2\delta]$ 内 $\partial g$ 的平均用零阶核；
- 对 $[0,2\delta]$ 内 $\partial g$ 的积分用一阶核；

若把输入处依赖 $z(r,y)$ 的系数换成输出处的 $z_0(x)$，总 $L^1$ 误差至多 $C d_j^2$。在两种情形都由
$$
     C\delta^{-1}(\sqrt\delta\,d_j)
                      \int_0^{2\delta}\|\partial g(r)\|_2\,dr
$$
控制。散度一律放在系数与一阶量的乘积之外，故差的导数只须由卷积核支付。

### 10.4　从内层到真实顶迹

以 $\langle\cdot\rangle_\delta$ 表 $[\delta,2\delta]$ 平均，$h_j(r)=\langle 1_{\{r<t\}}\rangle_{\delta,t}$。由迹公式，
$$
     -\Delta_j\mathcal K
       =\Delta_j\langle T^r\rangle_\delta
         +\int h_j\Delta_j\partial_i T^i\,dr
         -\int h_j\Delta_j E_T\,dr.
\tag{54}
$$
最后一项对 $j$ 的和在 $L^1$。这一步不逐项取绝对值。固定 $r$ 时 $\sum_j h_j(r)\Delta_j$ 是低通差加至多固定个环带，有统一 $L^1$ 核界；部分和对每个正 $r$ 最终稳定，故可用控制收敛。只需 $E_T\in L^1$。

第一项依 (53) 冻结后用 (50)，再把约束部分换回真实 (49)。除可和误差外，约束项 $L^1$ 代价
$$
       \lesssim \delta\langle\|Q_i(r)\|_1\rangle_\delta ,
$$
因带重叠有界而可和。第二项用 (52)，再把 $U$ 部分换回真实 (48)。注意 $\Delta_j\mathcal M_0$ 的参数仍在输出点冻结。$\partial_i U^i=E_{ab}-\partial_r U^r$，径向积分的 $U^r$ 顶端为零，另一端给 $-\langle U^r\rangle_\delta$，其 $L^1$ 范数至多 $C d_j^2$，由 (53) 和 $g^{rr}(0)=0$。余下只有
$$
       W_j(x)=\int h_j(r)
            \big[\Delta_j\mathcal M_0(z_0(x),D)E(r)\big](x)\,dr .
\tag{55}
$$
这项逐带的 $L^1$ 代价至多 $C\int_0^{2\delta}\|E(r)\|_1\,dr$。故 (48) 的二次源有绝对对数矩即足够。$E_T$ 的处理不能直接挪到这里，因零阶乘子有方向依赖，低通累加不一定有统一 $L^1$ 核界。

(50)、(52) 余下的部分，除 $Y^i$ 外都是一阶切向导数作用在下列负一阶量或径向原函数上，
$$
        f_j=\big[\Delta_j\mathcal L_{-1}
                        \langle\partial g\rangle_\delta\big]
              +\int h_j\big[\Delta_j\mathcal L_0\,\partial g\big]\,dr .
\tag{56}
$$
这里先说的导数不微分冻结参数。现在把 (56) 的参数全部改为 $z_{0,\delta}(x)$，并让导数也打在参数上。各符号可预先从零平面系数所在的紧参数集光滑延拓到邻域，在外侧平滑截断，不要求平滑后的矩阵仍是零平面。替换参数对原有导数的 $L^1$ 代价如 (53) 至多 $C d_j^2$。新导数项也是如此，因有 $\|D z_{0,\delta}\|_2\lesssim d_j/\sqrt\delta$，而对参数求导的 (56) 在 $L^2$ 中至多 $C\sqrt\delta\,d_j$。所以到可和 $L^1$ 误差，原式现在就是 $Y\cdot D f_j$。

平滑参数还使 $\|D z_{0,\delta}\|_\infty\lesssim1/\delta$，因而
$$
             \|f_j\|_2\lesssim\sqrt\delta\,d_j,\qquad
             \|Df_j\|_2\lesssim d_j/\sqrt\delta .
$$
即使这些函数在变参数后不再精确带限，$\sum f_j$ 仍强收敛于 $H^{1/2}_{\rm loc}$：再作一次频率分解，第 $k$ 带的 $2^{k/2}$ 加权范数被 $C\sum_j 2^{-|k-j|/2}d_j$ 控制，取尾和用几何卷积即可。$Y\cdot D$ 对固定光滑测试以半阶对偶可取极限。

综上，
$$
     -\mathcal K=Y\cdot D\Big(\sum f_j\Big)
                          +\sum W_j+L^1_{\rm loc}.
\tag{57}
$$
低频原始迹已并入最后一项。若需要先验证 (57) 的分布求和，可按有限带作 (54)，其余各项收敛后 (55) 的部分和自动在分布中收敛。带对数矩时 (55) 甚至绝对 $L^1$ 可和，得到 (38)，定理 8 得证。

## 11　去掉二次源的全部对数矩

**定理 9。** 保持定理 8 的平顶、连续 $W^{1,2}$、内侧真空和 $\omega$ 条件。若 $\operatorname{div}Y$ 是局部有限签名测度，则 §3 的陡峭时间不能有局部平方可积的竖向导数至顶。无须 (46)，也不要求 (48) 的源具有对数矩。更一般地，只要在 §10 选择的冻结常标架中各输入保持一致非退化与有界，顶值为零平面，且下文 (58) 成立，证明照用。

### 11.1　方向原函数的逐带大小

维持 (56) 的平滑参数约定。除了 §10.4 的平方估计，每个 $f_j$ 还满足
$$
                        \|f_j\|_\infty=o(1).
\tag{58}
$$
事实上第一项中的径向导数在区间 $[\delta,2\delta]$ 平均恰是 $(g(2\delta)-g(\delta))/\delta$。负一阶核付回 $\delta$，连续性给小量。切向导数则在固定参数下移给核，零阶环带核均值为零，同样用一致连续性。第二项中的径向导数积分是层平均与顶值之差，切向导数打在零阶核上，以区间长度 $2\delta$ 抵消。亦可把两项的径向导数分部后全部用零均值切向核。所有这里的系数只在卷积完成后乘入，不对参数作微分。

记 $f_*=-\sum f_j$。取光滑 $\zeta$，在 $[0,1/2]$ 为一，在 $[1,\infty)$ 为零。用
$$
                F(w,x)=-\sum_j\zeta(2^j w) f_j(x)
$$
作延拓。它属于局部 $W^{1,2}$，因为径向导数的平方积分至多 $C\sum 2^j\|f_j\|_2^2$，切向导数在 $w\asymp 2^{-k}$ 带的 $L^2$ 范数至多 $C\sum_{j\le k+C}2^{(j-k)/2}d_j$。由 (58) 的 Cesàro 平均，
$$
    \sup_x |F(w,x)|=o(|\log w|),\qquad
    |g_a(x)|=\left|\frac1{a(x)}\int_0^{a(x)}F(w,x)\,dw\right|
                                  =o(|\log a(x)|)
\tag{59}
$$
一致于小深度。这里强调使用这个延拓，不以抽象的 $H^{1/2}$ 迹界代替 (59)。

### 11.2　只付测试的频率个数

对任意支在固定内盘的 $\phi\in W^{1,2}\cap L^\infty$ 以及任意大整数 $m$，(54) 给
$$
 \left|\left\langle \mathcal K-Y\cdot D f_*,\phi\right\rangle\right|
       \le C(1+m)\|\phi\|_\infty+
                             C\,2^{-m/2}\|\phi\|_{W^{1,2}} .
\tag{60}
$$
先对 $j\le m$ 求和，(55) 每带的 $L^1$ 范数均至多 $C\|E\|_1$，其余误差已控制。对高频部分不能假定变系数乘子 (55) 的输出仍严格带限，故分开处理。

一方面，原始 $\mathcal K$ 在截断后属 $H^{-1/2}+L^1$。证明是用 $T$ 的 $L^2$ 与 $\operatorname{div}T\in L^1$，将底测试以光滑缩放单位质量卷积核延拓进内层，见 R7-F §8。故 $j>m$ 的原始迹部分按频率截断，$H^{-1/2}$ 项用测试的高频 $H^{1/2}$ 范数，至多 $C 2^{-m/2}\|\phi\|_{W^{1,2}}$；$L^1$ 项用低通卷积核的有界 $L^1$ 范数及原测试的一致界。

另一方面，在 $\int\phi Y\cdot Df_j$ 内，把 $Y$ 平滑到尺度 $2^{-j}$。其 $L^2$ 误差至多 $2^{-j/2}d_j'$，平滑后导数的 $L^2$ 范数至多 $2^{j/2}d_j'$，某 $d_j'\in l^2$，由 $Y\in H^{1/2}$。替换后分部，得到
$$
       \left|\int\phi Y\cdot D f_j\right|
          \lesssim d_j d_j'\|\phi\|_\infty+
                       2^{-j/2} d_j\|D\phi\|_2 .
$$
高带求和即得 (60)。这个方法只依赖原始迹和原函数的正则性，不用讨论有方向奇性的零阶核是否保存 $L^1$。

### 11.3　沿修正后的对数截取

沿用 §8.3 的 $a,\ell,g_a,z=\ell-g_a/2$，其中 $F$ 现按 (59) 选。令 $L=|\log s|$，取固定非负光滑函数 $\vartheta$ 为一于 $[-5,5]$，为零于 $[-8,8]$ 外，至多一。置
$$
          \gamma(z)=\vartheta(z/L)^2,\qquad
          \Phi(z)=-\int_z^\infty\gamma(t)\,dt,\qquad
          \phi=\chi^2\rho\,\gamma(z).
$$
$\Phi\le0$，$|\Phi|\le16L$，$|\gamma'|\le C\sqrt\gamma/L$。记 $A'=\|\chi\sqrt{\rho\gamma Q_*}\|_2$。由 (59)，对充分小 $s$，$|g_a|\le |\ell|/2$，因 $\sup a\le Cs$。故 $\phi$ 及其弱导数只在 $a\ge s^{12}$ 上可能非零，且在 $a\ge s^3$ 的内盘范围 $\gamma=1$。后者的补集依测度趋零，由 $a\ge c s^2/E$，$E\in L^1$。

照 §8.3，$\|\sqrt a D\phi\|_2\le C(1+A')$。于是 $\|D\phi\|_2\le C s^{-6}(1+A')$。在 (60) 取 $m=\lceil16\log_2(1/s)\rceil$，得到
$$
     \left|\langle\mathcal K-Y\cdot D f_*,\phi\rangle\right|
                      \lesssim 1+L+s^2(1+A').
$$
其余照 (36)、(39)。主项仍为 $2\int\chi^2\rho Y\Phi(z)$，以 (27)、(31) 估计。$|\Phi|\le16L$ 足以给 $O(1+L)$，含梯度项仍至多 $C(1+A')$。故
$$
                        (A')^2\lesssim1+L.
$$
$\chi^2\rho\gamma$ 仍有统一正质量，(33) 及竖线换元给矛盾。定理 9 得证。

与直接下截 $u$ 的差别是，截断只施于沿方向修正过的对数的测试导数。即使 $a$ 在极小集合上超多项式地接近零，也不必在该集合上支付锥差的单侧积分。

## 12　不要求原顶图为光滑子流形

**定理 10。** 用 §1 原图，假定 R6-F §1 的双向零弧，即适用于 R5-E §1 的无局部因果凸开片分支。设在某个非空内开盘，
$$
          Df\in H^{1/2}_{\rm loc},\qquad
          0<c\le\omega\le C_*,\qquad
          \omega\in H^{1/2}_{\rm loc},\qquad
          \operatorname{div}(\omega X)\in\mathcal M_{\rm loc}.
\tag{61}
$$
则 §3 的陡峭时间不可能有平方可积的竖向导数至顶。特别地，只需对 §6 的任意正归一方向 $X/\lambda$ 假定散度是 $H^{-1/2}_{\rm loc}$ 中的测度，便足以由 (22) 推出 (61)，没有对正部的熵要求。物理膨胀 $m\in\mathcal M_{\rm loc}\cap H^{-1/2}_{\rm loc}$ 是其中一个情形。

证明。取偶核 $f_r=\varphi_r*f$，以
$$
                           t=f_r(x)-r
$$
作内侧坐标，$x$ 不变。由 R6-F (1) 和偶核，$(f_r-f)/r,\partial_r f_r$ 一致趋零，$D_x f_r$ 在半径为 $r$ 固定倍数的球中一致振幅趋零。映射在内侧光滑，到顶双 Lipschitz，最底密度 $X$ 不变。再由 $Df\in H^{1/2}$，$D^2_{r,x} f_r\in L^2$，可将写成作用于 $Df$ 的零均值核逐层用固定尺度差商估计，或直接用 Fourier。故拉回度量及其逆矩阵一致有界、局部 $W^{1,2}$，底迹在 $H^{1/2}$，仍有 $g^{rr}=0$ 于底。内侧真空未变。此时底度量可能仅为 VMO。以下说明 §§8、10、11 仍适用。

1. 在新图中 $-\partial_r$ 是一致未来类时，空间块 $G^{ij}$ 一致正定。计算 (4) 时可令形式时间坐标为 $-r$，$f_{\rm new}=0$。陡峭性仍给 $e=-T_r\ge c$ 及 $|D_xT|\lesssim e$，无须 $dr$ 自身类时。所有这些由原竖线的同一估计及双 Lipschitz 界得到。径向能量与原图等价，$X\cdot Dh=0$ 保持。
2. §§10.1–10.4 的恒等式、冻结系数和 $L^2$ 估计只需上述正则性、底系数的紧值域以及底平面几乎处处类光。标架的参数仅在每个输出点冻结。近似参数在值域之外的处理见 (56) 后文。尤其没有对未知的真实图二阶导数在底面取迹。
3. 唯一另需说明的是 (58)。在 $\delta\le r\le2\delta$，任意半径 $M\delta$ 的球中，变换的 Jacobian 在整个薄柱振幅为 $o_M(1)$，由同一仿射逼近在卷积核内作差即得。原度量连续，故拉回度量在该薄柱亦如此。其与 VMO 顶值之差在相同球上的均值为 $o_M(1)$，用 R6-F (1) 的第二个估计。对 $0<r<2\delta$ 的层积分，$r<\varepsilon\delta$ 部分可先按有界性付 $C\varepsilon$，其余固定 $\varepsilon$ 后如前。故 (56) 中所有径向分部后的零均值核，先限在 $M\delta$ 内再令 $M\to\infty$，仍有 (58)。

因此可用定理 9，结论成立。证毕。

## 13　不用顶斜率的半阶范数，只对原联络和斜率的混合量计费

以下版本避免在真实图上取任何未知的二阶迹。即使 $Df\notin H^{1/2}$ 也有一个可检验的临界求和条件。这里 $w=f-t$，度量分量始终是**原光滑坐标**中的分量，仅将自变量换成 $(w,x)$。令 $\omega=1/\lambda$ 如 §6，$\lambda$ 一致正，有界并对零阶资料局部 Lipschitz。设
$$
                   n=\operatorname{div}(\omega X)
                     \text{ 为局部有限签名测度}.
\tag{62}
$$
用稍大内盘上的范数，$r_k=2^{-k}$，置
$$
 \begin{split}
    d_k&=\left(\int_{r_k<w<2r_k}|\partial g|^2\,dw\,dx\right)^{1/2},\\
    b_k&= \sqrt{r_k}+\sum_l2^{-|l-k|/2}d_l,\qquad
    a_k= r_k^{-1/2}\sup_{|h|\le 4r_k}\|\Delta_h Df\|_2 .
 \end{split}
\tag{63}
$$
求和只在小尺度做，固定有限个低带可依图增大常数。$b\in l^2$，$a$ 有界。后者以 (22) 取 $\rho=1$，像 (2) 对 $n$ 的有限测度作二差分测试即可。

**定理 11。** 在原 Lipschitz 零图和 (62) 下，若存在 §3 所述的陡峭时间且到顶的竖向导数局部平方可积，则必有
$$
      \sum_{N\gg1}
         \frac1{N+\sum_{k\le N} k a_k d_k}<\infty .
\tag{64}
$$
特别是只要 $\int(1+|\log w|)|\partial g|^2<\infty$，就有矛盾；更弱地，在 $\sum k d_k^2/\log^2(2+k)<\infty$ 下，也有 $\sum_{k\le N}k a_k d_k\lesssim N\log(2+N)$，仍矛盾。另一个直接情形是 $\sum a_k^2<\infty$。与定理 10 相比，不另用双侧实现，因为 (58) 将只对原光滑坐标的度量分量使用。

### 13.1　全在正深度的计算

取 $\epsilon=2^{-N}$，只用 $w\ge\epsilon$。记 $p=Df$，$p_w=\varphi_w*p$，$\nu(p)=p_i dx^i-dt$。以下所用空间平滑核支在单位球。$w\asymp r_k$ 时有
$$
        \|p_w-p\|_2\lesssim\sqrt{r_k}a_k,\qquad
        \|\partial_{w,x}p_w\|_2\lesssim a_k/\sqrt{r_k}.
\tag{65}
$$
仍以 $Q^\alpha_{ab}$ 为 (47) 的原坐标真空量。固定原坐标的两个下标时，令 $H_{ab}=\nu_\alpha(p)Q^\alpha_{ab}$，$S^i_{ab}=Q^i_{ab}$，换元给 $\partial_w H_{ab}+\partial_i S^i_{ab}=O(|\partial g|^2)$，不微分 $p$。

冻结时所用坐标基向量是 $T=\partial_w=-\partial_t$，$E_i(p)=\partial_i+p_i\partial_t$，且 $dr$ 的角色由 $\nu(p)$ 承担。取
$$
        \widetilde V=g^{-1}\nu(p_w),\qquad
        \Omega=1/\lambda(x,G(w),p_w).
$$
若归一原先只定义于顶值域，可先在稍大紧值域作正有界 Lipschitz 延拓。新通量 $\widetilde T$ 是把 $(H_{ab},S^i_{ab})$ 乘以 $2\Omega J T^a\widetilde V^b$ 后缩并，注意这里直接选 $T$，不加 $R-T$。因而
$$
      \widetilde T^w
          =-\omega\big(\partial_w C+C\partial_w\log J\big)
              +O\big((|p_w-p|+|G(w)-G(0)|)|\partial g|\big)
\tag{66}
$$
由 (4)。要传回的标量是
$$
             \mathcal K_\epsilon
                      =-\langle\widetilde T^w\rangle_\epsilon ,
             \qquad \|\mathcal K_\epsilon\|_2\lesssim\epsilon^{-1/2}.
$$

同样把 $(H_{ab},S^k_{ab})$ 乘 $E_i(p_w)^a E_j(p_w)^b$。从所得径向分量减去 $L^{k,ab}_{ij}(g,p_w)\partial_k g_{ab}$，从切向分量加上 $L^{k,ab}_{ij}(g,p_w)\partial_w g_{ab}$，其中 $L(g,p_w)$ 用 (48) 的规则在**常数**变基 $(T,E_i(p_w))$ 中计算后，写回原分量。$\partial_k g$ 仅是原度量分量对固定 $w$ 求导，不作用于变基。记新通量为 $\widetilde U$。于是
$$
 \begin{split}
   |\operatorname{div}\widetilde T|
           +|\operatorname{div}\widetilde U|
       &\lesssim(1+|\partial g|+|\partial p_w|)|\partial g|,\\
   |\widetilde U^w|
       &\lesssim (|p_w-p|+|G(w)-G(0)|)|\partial g|.
 \end{split}
\tag{67}
$$
第一式用交换弱混合导数，第二式先把 $p_w$ 换回 $p$ 做纯代数，此时剩下 $-\tfrac12 g^{-1}[\nu,\nu]\partial_w g(E_i,E_j)$，径向导数不碰 $E_i$。特别地，(67) 的散度代价在第 $k$ 带至多 $C(b_k^2+a_kd_k)$，径向分量在该带的 $L^1$ 平均至多 $C(b_k^2+a_kd_k)$。**没有出现 $a_k^2$ 的代价**。

### 13.2　在 Lipschitz 图上使用动量约束

R7-L (25) 的 $F^j_b$ 实际来自反对称密度
$$
      F^{\alpha\beta}_b
       =\delta^\alpha_b D^\beta
            -\pi^{\alpha c}\Gamma^\beta_{cb}
            +\pi^{\beta c}\Gamma^\alpha_{cb}
            -\delta^\beta_b D^\alpha ,
$$
符号见该节。用原坐标有 $\partial_\alpha F^{\alpha\beta}_b=O(|\partial g|^2)$。故在每个正 $w$ 层
$$
       \partial_{x^i}\big(\nu_\beta(p) F^{i\beta}_b(f(x)-w,x)\big)
             = \nu_\beta(p)\,\partial_\alpha F^{\alpha\beta}_b
                                      (f(x)-w,x).
\tag{68}
$$
这是因为对光滑 $f$，二阶导数项和反对称张量相乘为零；$\nu_t=-1$，链式法则中的 $p_i F^{i\beta}_b\nu_\beta$ 正好为 $\nu_\beta F^{t\beta}_b$。正层内以光滑图逼近即成立。再将下标 $b$ 乘 $E_j(p_w)^b$，只添 $O(|\partial p_w||\partial g|)$。因此 (49) 仍可用，右端代价如 (67) 第一式。

冻结时基变换取该输出点的 $p(x)$，度量取 $g(0,x)$。内层一阶量由原分量 $g(w,x)$ 的导数作常数变基，所以 (50) 仍成立，$T=R+\tfrac12g_{rr}V$ 在径向通量中增加的符号含 $\lambda$ 因子。在 (51) 中使用 $T$ 代替 $R$ 多出的是常数乘 $2\partial_i Q^i_{VV,\rm lin}$，于 $\lambda=0$ 给 $-|k|^2 h_{VV}$。这正是 (49) 的 $V$ 分量除以 $J$，因为 $\partial_r Q^r_{VV,\rm lin}$ 在 $\lambda=0$ 消失。因而 (52) 右边再加一个零阶乘子作用于 (68) 的约束即得恒等式。此处 $\lambda$ 指沿 $V$ 的导数符号，同归一函数无关。

### 13.3　有限频带估计

对 $\delta=2^{-j}$，$j\le N-2$，(54) 改为求 $\mathcal K_\epsilon$，$h_j$ 换为 $h_j-h_N$，支在 $\epsilon\le w\le2\delta$。$U$ 的两端都取真实正层平均，$w\asymp\epsilon$ 的额外端面按 (67) 控制。以下详细列出代价。

- (53) 中对原一阶量的径向积分仍有 $C\sqrt\delta\,b_j$ 的界。对冻结系数的差只用 $C\sqrt\delta$，因 $a_j$ 有界，$\Delta_h G(0)$ 的半阶界和 (65) 同时可用。带 $p$ 的差在非紧卷积核上可直接用 $\|\Delta_h p\|_2\lesssim\sqrt{|h|}$。故每次输入系数换成输出冻结值付 $C b_j$ 的 $L^1$ 费用。对实际 $p$ 和 $p_w$ 都成立。
- 所有真实散度和约束源在这一带的 $L^1$ 代价至多 $C\sum_{j-O(1)\le k\le N+O(1)}(b_k^2+a_kd_k)$，直接由 (67)、(68) 和每个卷积核界。用到的层可以都限为 $k\le N$，因积分下端是 $\epsilon$。端面 $\widetilde U^w$ 同样可计入。截断项如 §10.3。
- 按 (56) 得到 $f_j$，其中 $h_j$ 用 $h_j-h_N$ 代替。一阶量只取原分量对 $(w,x)$ 的导数，标架变换全部作为参数。将输出参数改为尺度 $\delta$ 的平滑值，其导数在 $L^2$ 中是 $O(1/\sqrt\delta)$，在 $L^\infty$ 中是 $O(1/\delta)$。因此代价仍为 $C b_j$，$\|f_j\|_2+\delta\|D f_j\|_2\lesssim\sqrt\delta\, b_j$，(58) 也由原度量分量的一致连续性成立，一致于 $N$。这里 $g(w,x)$ 作为原坐标分量即使 $Df$ 不连续也是连续的。
- 最低固定频带可用同一层传递式直接估计，不用除频率，原始通量体散度项至多 $C\sum_{k\le N}(b_k^2+a_k d_k)$，切向散度对固定低通核用体 $L^1$。$j>N-2$ 的高频原始项则以 $\|\mathcal K_\epsilon\|_2$ 乘测试高频的 $L^2$ 范数。

于是取 $f_*=-\sum_{j\le N-2}f_j$（从固定大指标开始），对于有界 $W^{1,2}$ 内支测试，
$$
  \left|\langle\mathcal K_\epsilon-Y\cdot D f_*,\phi\rangle\right|
      \lesssim
            \Big(N+\sum_{k\le N} k a_kd_k\Big)\|\phi\|_\infty
                    +\sqrt\epsilon\|D\phi\|_2 .
\tag{69}
$$
这里 $f_*$ 依赖 $N$，但其 §11.1 延拓有统一 $W^{1,2}$ 界及一致的 (59)。

### 13.4　带窗试验与求和

取 $s=2^{-j}$，$N=40j$，用 §7.2、§8.1、§11.3 的时间平均、耗散测试和紧支窗，$a,\ell,Q_*,A',\phi$ 的含义均如 §11.3。若须在每个层取几乎处处的链式法则，可把 $s$ 换成 $s_0 2^{-j}$，$1/2<s_0<1$ 固定适当，$N$ 不变。仍有 $a\ge s^{12}$ 于 $\phi,D\phi$ 的有效支集，$\|\sqrt a D\phi\|_2\lesssim1+A'$，故 (69) 的尾项可忽略。另有两处需要区别于真正的半阶迹。

其一，(39) 中此处 $Y$ 未知有半阶。先将 $Y$ 平滑到尺度 $\epsilon$，替换代价用
$$
  \|Y-Y_\epsilon\|_2\lesssim\sqrt\epsilon,\quad
  \|D f_*\|_2\lesssim\epsilon^{-1/2},\qquad
  \|1_{\{\phi\ne0\}} Dg_a\|_2\lesssim s^{-6}.
$$
$Y_\epsilon$ 有一致有界且梯度 $L^2$ 范数为 $O(\sqrt N)$ 的径向延拓，直接取尺度 $w\vee\epsilon$ 的平滑。$G_*$ 的 (39) 证明仍有统一的 $W^{1,2}$ 界，故替换 $Y\cdot D f_*$ 为 $Y\cdot Dg_a$ 后在 $\phi$ 上代价至多 $C(1+\sqrt N+A')$。

其二，(36) 中不使用零端，改以 $-\widetilde T$ 作通量，从 $r\in[\epsilon,2\epsilon]$ 积起再对 $r$ 平均。测试取
$$
        \Psi=\phi\,a^{-1}\overline{(u-w)_+}.
$$
有 $|\Psi(r)-\phi|\le2\epsilon|\phi|/a$，端面误差至多 $C\sqrt\epsilon s^{-12}$。$D_x\Psi$ 的体 $L^2$ 范数仍至多 $C(1+A')$。以 (67) 控制体散度，代价 $C\sum_{k\le N}(b_k^2+a_kd_k)$。以 (66) 换成 $\partial_w C$，注意有效积分总在 $w\le 2a$ 且 $|\partial_w\Psi|\lesssim1/w$，故 (65) 和各带 Cauchy 给相同代价。补回 $0<w<r$ 的径向积分只需 $C\sqrt\epsilon s^{-12}$，由 $\partial_w C\in L^2$ 即得。故以 $\mathcal K_\epsilon$ 代替 (36) 的 $\mathcal K$ 后，误差至多
$$
                 C\left(1+A'+\sum_{k\le N}(b_k^2+a_k d_k)\right).
$$
由 (69) 和 §11.3 的同一吸收，得
$$
        (A')^2\lesssim N+\sum_{k\le N}k a_k d_k .
$$
因为 $f_j$ 的一致 (58)，正质量论证保持不变，故左侧控制 $\int\phi u(s)/s^2$。二进换元给 (64) 中取 $N=40j$ 的和有限。分母不减，分为长度 $40$ 的指标段便是全和有限。定理 11 得证。

## 14　真实散度也可只检验有限尺度

同 §13 取正归一方向 $Y=\omega X$。现不假定 (62)。在固定稍大内盘上定义
$$
       M_N=1+\inf_{\operatorname{div}Y=\sigma+\operatorname{div} q}
                   \left(\|\sigma\|_{\mathcal M}+2^N\|q\|_2^2\right)
\tag{70}
$$
并仍取原图的 (63)。则有下述不要求膨胀为测度、也不用横向迹或单侧锥差的判据。

**定理 12。** 若 §3 的陡峭时间有平方可积的竖向导数至顶，必有
$$
            \sum_{N\gg1}
              \frac1{N M_N+\sum_{k\le N} k a_k d_k}
                                 <\infty .
\tag{71}
$$
特别，$M_N=O(\log(2+N))$ 且 $\sum k d_k^2/\log(2+k)<\infty$ 即足以矛盾。对已平顶 $Df=0$ 的图，第二项完全消失，故只用 $M_N$ 的这个界。这里 $M_N$ 的对数是在频率指数 $N$ 上，按真实尺度是双对数。

证明。固定 $N=40j$，$s\asymp2^{-j}$。可以只处理 $M_N\le N^2$ 的指标，其他指标的倒数已可和。取 (70) 的近最小分解，总费用不超过 $2M_N$。§6 的 (22) 取 $\rho=1$，再按 (2) 测二差分，得对 $\epsilon=2^{-N}\le r$，
$$
     \sup_{|h|\le r}\big(\|\Delta_h p\|_2^2+\|\Delta_h Y\|_2^2\big)
                                     \lesssim r M_N .
\tag{72}
$$
故 §13.3 冻结系数的费用由 $C b_j$ 改为 $C\sqrt{M_N} b_j$（此处 $j$ 泛指一个频带），求和至多 $C\sqrt{N M_N}$。原函数 $f_j$ 的大小、导数估计和 (58) 不变，因为这些估计只用原分量的一阶导数、参数的一致界及平滑后 $O(2^j)$ 的导数一致界。输出参数导数的 $L^2$ 费用另已计入冻结误差。$Y$ 在 (39) 中的延拓梯度费用变为 $O(\sqrt{NM_N})$，$Y_\epsilon$ 替换代价为 $O(\sqrt{M_N})$。其余 (65)–(69) 保持原写的逐带 $a_kd_k$，特别没有对真实频带之间作无穷尾的控制。

在 (25) 中用 $Y-q$ 的光滑近似为漂移，先乘稍大内支截断。漂移的 $L^2$ 范数有统一界，散度负部总量至多 $C M_N$。把该式中的反应常数取为 $C_0 M_N$，$C_0$ 固定充分大，则帽权 $\rho$ 的正质量下界保持，(26)、(31) 的能量右边为 $O(M_N)$。因此
$$
      \|\sqrt a D\phi\|_2\lesssim \sqrt{M_N}+A',\qquad
      \|D\phi\|_2\lesssim s^{-6}(\sqrt{M_N}+A').
$$
对 (27) 直接用 §11.3 的 $\Phi(z)$，其一致界为 $O(j)$，所以截断项只需漂移的 $L^1$ 范数，反应项至多 $CjM_N$。扩散项以 (31) 控在 $C\sqrt{M_N}(1+j+A')$。而把真实漂移 $Y$ 换为 $Y-q$ 时的误差满足
$$
 \left|\int\chi^2\rho\,q\cdot D\Phi(z)\right|
             \lesssim s^{-6}2^{-N/2}\sqrt{M_N}(1+A')
$$
由 $\gamma$ 的窗口和 $\sqrt a Dg_a$ 的界。光滑近似仍先对固定 $N,s$，选误差不超过一。综合 §13.4 得
$$
             (A')^2\lesssim NM_N+\sum_{k\le N} k a_k d_k .
$$
竖线换元给出 (71)。特别情形用 $a_k\lesssim\sqrt{M_k}$ 和 Cauchy，得 $\sum_{k\le N} k a_k d_k\lesssim N\log(2+N)$。证毕。

## 15　任意可测顶值，只取其中一块

**定理 13。** 定理 11、12 可只假设 $T$ 内侧局部 Lipschitz、$T_t>0$ 且一致陡峭，并在所测底盘内有一个局部 Lipschitz 函数 $h_*$，满足
$$
              X\cdot Dh_*=0\quad\text{几乎处处},\qquad
        |\{x:\lim_{w\downarrow0}T(f(x)-w,x)=h_*(x)\}|>0 .
\tag{73}
$$
未要求其余顶值有正则性或在可测子集的边界上满足传递公式。特别是任一有正质量的顶值原子都足够，直接取常数。若某个正测集合上的竖线有相同的时序过去并集，且 $T$ 是沿发展未来曲线非减的有限标量并假设平方能量有限，则该集合几乎处处给出同一有限终值，亦满足 (73)。因为竖线极限等于标量在其时序过去并集上的上确界，竖向平方可积确保几乎处处有限。

证明。固定一块内紧子集 $E_0$，在其中 (73) 的等号成立且 $E(x)=\int T_t^2\,dw$ 有统一上界，仍有正测度。取 $\chi=1$ 于该子集。反设局部能量有限，令 $d=h_*(x)-T(f(x)-w,x)$。在 $w$ 上严格递增，$e=\partial_w d\ge c_0>0$ 且 $|D_xd|\le C e$。固定小 $s$，令 $u(t,x)$ 是 $d=t$ 的截断逆图，范围
$$
                      s^{40}\le u\le s^{1/4},\qquad 0<t\le s .
$$
低于下端的目标取下端，高于上端的目标取上端。$u$ 关于 $x,t$ 有统一 Lipschitz 常数。在正带上由原坐标因果锥或 $|D_xd|\le Ce$ 的线段积分推出，截断不增大常数。链式法则在真逆图处照用，在两个截断常值集 $u_t=Du=0$ 几乎处处。为避免圆周地依赖末端原子取值，先按未截断的正内图选几乎所有 $s$ 的二进后继，$t=s$ 这张图在测试支集上只用真逆图。

在 $E_0$ 上，$s/2\le t\le s$ 时有 $c s^2\le u(t)\le C s$，故此处是真逆图。取 $\tau=s^4$，则在 $E_0$ 上 $u(\tau)\le C s^4+s^{40}\le u(s)/2$。保持 §7.2 的末端原子和 §13.4 的全部定义，惟一修改是将 §11.3 的 $\vartheta$ 换成支在 $[-8,-1/2]$ 中、在 $[-5,-2/3]$ 为一的光滑截断。根据 (59)，充分小时在有效支集上
$$
                     s^{12}\le a\le s^{2/5},
       \qquad       a\le u(s)\le2a .
$$
后式因原子。特别地，$u(s)$ 严格在两个截断之间，所有更小 $t$ 都不碰上截断。$E_0$ 上 $\gamma=1$，因为 $a\asymp u(s)$ 介于 $c s^2$ 和 $C s$。

(36) 及 §13.4 的有限带替代引理只用截断逆图的斜率和正性，仍直接成立。陡峭不等式在下截断处还需增加 $|C(s^{40})|$ 到右边；平均后除 $a$、乘支在上述区域的测试，其额外 $L^1$ 费用至多 $C s^{-12}s^{20}$，由径向平方可积和 $C(0)=0$。此处不对下截断的时间水平求 $s$ 导数，只用相对 $t$ 的导数。输运测试按 (27) 的带窗版本，$|\Phi|\le C|\log s|$，不再依赖全盘有 $a\ge cs^2/E(x)$。

帽权 (26) 的反应常数可统一取为足够大的 $C_0 M_N$，使 $\int_{E_0}\rho\ge |E_0|/2$。因此 (71) 证明中 $A'$ 的上界不变；下界只在 $E_0$ 上使用，给
$$
          \int_{E_0}\rho\,u(s)
                   \lesssim s^2\left(NM_N+\sum_{k\le N} k a_kd_k\right).
$$
最后在同一子集 $s/2<t<s$ 的真逆图上换元。不同二进 $s$ 的被积竖线区间仍不重叠，因为这里深度取自同一未经截断的严格递增函数。故有 (71)，(62) 下即有 (64)。证毕。

此证明也给定理 9、10 的 (73) 版本，直接采用同一双侧窗口。若按定理 10 先把图拉平，正测底集不变，且竖线终值相同。

## 16　暂存、边界和核验重点

09:17 UTC 接单，按 09:19:11–10:19:11 UTC 调度。09:17 读数之后自动压缩，续读 09:23:48；10:05:20–10:10:32 有一次明显回显间隔，均依调度计自然时间，未见另计故障。此处 10:13 UTC 先存，下面若有接续另记。

1. 主结果依次为 §10.2 的二维抵消、§11 的带窗对数、§13 的原图正深度计算、§14–15 的联合判据。核验时留意 (50) 的约束乘子是负一阶，(52) 的压力补项是零阶，二者的作用不同。另一个关键是 (25)、(31) 和时间平均中保留末端原子，否则没有共同的正测试质量或没有 $a\asymp u(s)$。
2. 在原图只知 (62) 时，(64) 尚有混项，不能从 $d\in l^2$、$a\in l^\infty$ 推出所需发散。抽象数列例如 $a_k=(\log(2+k))^{-1}$，$d_k=k^{-3/4}$ 即说明差距，这不是几何反例。
3. 混项来自 (67) 中的 $\partial p_w\,\partial g$，既有乘真空通量散度的项，又有反对称二阶 Jacobian。其全空间散度旋度结构提示用 Hardy 空间补偿。直接对薄层反射不能当成已有结论：保持通量法向分量匹配时，散度自然作奇反射，而交给零阶方向乘子的测试在下端未消失，奇延拓没有已知的一致 BMO 界。只知道合并后的 (67) 端面小，未证明每个分拆通量有此性质。
4. 原题还缺一般回返必给出足够的方向散度控制，以及任意初值坏开球产生真实可用的陡峭量或扰动检验。无论局部结论覆盖多少分支，都还不是原 X 上强宇宙监督的判决。以上仅作候选推导，无独立优先权或终审声明。

## 17　逐线加强和交接

定理 13 的等号条件 $X\cdot Dh_*=0$ 可放宽为 $X\cdot Dh_*\le0$。因为 §6.2 的陡峭不等式在真图上尚有 $-2u_t X\cdot Dh_*$ 这一非负余项。更重要的是，若 (71) 左端发散，则在 $\{h=h_*\}$ 的几乎每根竖线上
$$
                         \int T_t^2\,dt=\infty .
$$
只需反证时在 $E_0$ 取正测子集使能量一致有界；§15 从未用其余竖线的能量。故不需要先验存在能量有限的开盘。

还有一条与能量无关的量化。取固定内紧子集 $E_0\subset\{h=h_*\}$，以 $u_{\rm true}(s)$ 表这里的真逆深度，$N=40j$，$s\asymp 2^{-j}$ 取几乎每一层。令 $L_N=NM_N+\sum_{k\le N}k a_k d_k$。对任意固定 $\eta>0$，在 $M_N\le N^2$ 的充分大指标上有
$$
        |\{x\in E_0:u_{\rm true}(s,x)>C_\eta s^2 L_N\}|\le\eta .
$$
事实上在 (26) 中反应系数取充分大的固定倍数 $C(\eta)M_N$，使 $\int(1-\rho)<\eta/4$。只在 $u_{\rm true}(s)\ge s^3$ 的顶值相等集合上用 $A'$ 的下界。在此集合上 $\tau=s^4$ 给 $u(\tau)\le C s^4$，$a\asymp u_{\rm true}(s)$，$\gamma=1$，不涉及能量上界。故 $\int \rho u_{\rm true}(s)$ 在此集合上至多 $C(\eta)s^2 L_N$。舍去 $\rho<1/2$ 的至多 $\eta/2$ 份额后用 Markov 不等式即得。其余 $u_{\rm true}(s)<s^3$ 者自动满足目标。

10:14:16–10:19:28 UTC 又有读数间隔，按调度计自然时。09:19:11–10:19:11 UTC 本轮主攻已满，读数恢复后只收尾此节并交接。定理 12、13 与本节是首选交接，混项和原题缺口见 §16。
