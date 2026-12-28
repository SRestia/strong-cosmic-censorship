# OP56-025 R8 · I 席。收缩角帽上的固定阶非线性供给

09:17:16 UTC 接续，09:19:11–10:19:11 为负责人主攻段。按 R8 全局审视的实际真空播入任务。只处理原题 X 的同一份真空扰动，沿用 R7-I §§1、4–6 的参数、标签与量词。

## 1. 尝试去掉角阶数对初值邻域阶数的依赖

R7-I 的难点是 $Y=(y-y_*)/R(w)$，$R=r e^{-w/2}$。面积变元损失 $e^{w/2}$，要用内插，所需原入射面的角阶数远大于初值邻域阶数 $d$。但 R7-I (7) 对含至少一次角微分的量本来恰好能抵消这个损失。最高纯短导数的能量则不行。若只去掉最高纯短导数，漂移的角导会在一个角导的交换方程中重新带入它，等价于真实波阵面相对仿射标号有倾斜。

本轮先引入**仅在最高阶冻结的光学切导**。用未知真实解自身的低阶 eikonal 倾斜 $p$，但不求它的高阶导。主未知量只取最高导数张量在至少一个短面切方向上的收缩。主特征锥的法线会自动消掉最高纯短导数；其余利用短向约束或 Volterra 积分减一阶。以下先用 R7-I (2) 的混合输入，若成功再研削弱。



## 2. 最高阶的光学切向能量

### 2.1 体系和低阶

采用 R7-I (3)–(6) 的仿射体系，收缩时
\[
 \mathcal L=\partial_w+Y^i\partial_i/2,\quad
 k=\mathcal L+b^i\partial_i-T\partial_t,\qquad
 \delta=sh/R^2,\quad \delta^{\pm1}\le P s^{\pm1}.
\]
本稿在局部计算中 $T$ 指漂移 $T_{\rm dr}$。角标 $i=1,2$，$\partial_i$ 在固定短仿射 $t$ 求。$a$ 是归一化扭量，$A=a-a_0$，$u$ 是以长边平行标架旋转、面积根归一的无迹短形算子。先取混合输入 R7-I (2)，少量固定阶。令 $\varphi(w)=1+\|\chi_0\|_{C^N_Y}$，$\int\varphi^2\le P$，$G_0^{\pm}$ 同阶 $\le P$。首要目标是对某**绝对固定**的 $m$ 做能量，不依赖 $d$ 或频率的幂次。$N=10m+200$ 足够。写系统首项
\[
       ku=\delta P^i\partial_i A+f,\qquad
       A_t=D^i\partial_i u+g.                                     \tag{1}
\]
$P^i,D^i$ 分别是 R7-I 的 $\mathcal P^i,\mathcal D^i$，以 $u$ 空间平内积和 $a$ 空间 $J_0G^{-1}$ 互为伴随。对一形式 $p$ 写 $P(p)=P^i p_i$ 等，有二维恒等式
\[
       P(p)D(p)=\tfrac12 G^{-1}(p,p)\,{\rm Id}.                  \tag{2}
\]
正交标架中 $D(p)$ 是将无迹矩阵作用在 $p$，$P(p)$ 是对称乘积去迹，两端标架及面积倍率相消。$f,g$ 含其余全部项，尤其 $g$ 含 $-\nabla\mu/2$ 和角联络，不能将它们当成任意零阶非线性。

固定大整数 $m$，如 $m=100$。设光滑前缀上 $u$ 到 $m-10$ 阶 $t,Y$ 导至多 $s^{.75}$，将用无面积损失的估计改进。R7-I (4) 的短 ODE 与 (5) 给出各系数的所有所需低阶界。解
\[
 z_t>0,\qquad p_i=-z_i/z_t,\qquad
             kz=z_t c,\quad c=\delta G^{-1}(p,p)/2,\quad
             z(0,t,Y)=t .                                        \tag{3}
\]
这是光学标号，不是沿 $k$ 保持常数的标号。$z(w,0,Y)=0,z_t(w,0,Y)=1$。低阶 $|p|_{C^4_{t,Y}}+|z-t|_{C^4_{t,Y}}\le Ps^{.75}$。用 (3) 对 $z-t$ 逐次微分，主输运是 $k+\delta p^\sharp\partial_Y+c\partial_t$（由 $kz=\delta|\nabla z|^2/(2z_t)$），每一角导由 $\mathcal L$ 多出左边 $+1/2$，剩余在低阶自洽范围内由 $Ps^{.75}\varphi$ 界住，逐特征积分即得。底边切向，上边用
\[
 F=c_0-z-|Y|^2/4-\eta w,\qquad
           \eta=.01/(1+W),\quad 1.5\le c_0\le1.95.
\]
主输运保 $z$，侧边向外；$kF\le-\eta/2-|Y|^2/4,\ F_t=-z_t$。$w$ 前缀取 $F>0,\ t\ge0$。其 $(z,Y)$ 截面随 $w$ 单调收缩且内锥一致。$p$ 的 $k$ 导及其至二阶 $t,Y$ 导为 $Ps^{.75}\varphi$。这些是唯一光学输入，不需新解的先验光学图。

### 2.2 冻结的导数与一个修正

对 $j$ 个角指标和 $l-j$ 个短指标，$1\le j\le l\le m$，令
\[
 X_i=\partial_i+p_i\partial_t,\qquad
 L_\alpha H=(\partial_{t,Y}^{\,l}H)
        (X_{i_1},\ldots,X_{i_j},\partial_t,\ldots,\partial_t).
\]
即只收缩普通导数张量，**不对因子 $p$ 求高阶导**。$U_\alpha=L_\alpha u$，$B_\alpha=L_\alpha A$，$u_l=\partial_t^l u,\ A_l=\partial_t^l A$。纯短量 $u_m,A_m$ 不进入能量。记 $U_i=X_i u_{l-1}, B_i=X_i A_{l-1}$ 时，阶 $l$ 依上下文。由 (1) 的短约束
\[
            B_0^*=A_l+D(p)u_l
             =D^i U_i+\sum_{h=1}^{l-1}\binom{l-1}h
                  (\partial_t^hD^i)\partial_i u_{l-1-h}
                              +\partial_t^{l-1}g .                \tag{4}
\]
这只含至少一次切向导的最高未知，$\partial_i\partial_t^{l-1}\mu$ 等在 $l\ge2$ 时由一次短积分降阶，$l=1$ 另用低阶估计。任何普通 $l$ 阶导数都分解为有切向收缩的量及 $u_l$ 乘 $(dt-p_i dY^i)^{\otimes l}$ 的相应分量，对 $A$ 同样成立。

**引理 1。** 交换 (1)，仅 $j=1$ 时改
\[
          \mathcal B_i=B_i+\rho_i u_{l-1},\qquad
                           \rho_i=X_i(D(p)).                     \tag{5}
\]
$j\ge2$ 取 $\mathcal B_\alpha=B_\alpha$。则
\[
 \begin{split}
   (k+j/2)U_\alpha&=\delta P^i\partial_i\mathcal B_\alpha
                                   + L_\alpha f+F_\alpha,\\
   \partial_t\mathcal B_\alpha&=D^i\partial_i U_\alpha+
                                   L_\alpha g+G_\alpha.           \tag{6}
 \end{split}
\]
$F_\alpha,G_\alpha$ 的一阶主交换项不含未控 $u_m,A_m$。这里只陈述线性主部的消去，系数高导与 $L_\alpha f,L_\alpha g$ 的核对在后。

证明。$j=1$，$[k,X_i]=-X_i/2-(X_i b^a)X_a+R_i\partial_t$。作用到 $z$ 上，用 $X_i z=0$、$X_i z_t=-(p_i)_t z_t$，得
$R_i=-X_i c+c(p_i)_t$。$[X_i,X_a]=0$ 给
$\partial_a p_i=X_i p_a-p_a(p_i)_t$。先只交换 $\partial_t^{l-1}$，再以 $X_i$ 作用。前面 $l-1$ 个导中有一个打在主系数时，剩余最高导仍有 $X_i$ 收缩，不产生纯短坏项。最后一次 $X_i$ 交换产生的可能坏项，分别为
\[
 \begin{split}
   &R_i u_l-\delta[X_i(P(p))-(p_i)_tP(p)] A_l,\\
   &(p_i)_t A_l-[X_i(D(p))-(p_i)_tD(p)]u_l .
 \end{split}
\]
代 $A_l=B_0^*-D(p)u_l$，由 (2)、(3) 只余
$-\delta P(p)\rho_i u_l$ 和 $-\rho_i u_l$。作 (5) 后第二项直接消失，第一式额外的 $-\delta P^a\partial_a(\rho_i u_{l-1})$ 以
$\partial_a u_{l-1}=U_a-p_a u_l$ 正好消掉第一项。对 $j\ge2$，任何一次交换至多移掉一个角收缩，其他角收缩尚在。漂移线性部分的 $j/2$ 已提到左边。这证明引理。


### 2.3 不带面积幅度损失的范数

以下 $\|\cdot\|$ 为整个前缀的 $L^2_{w,t,Y}$，$\|\cdot\|_{2,w}$ 为截面 $t,Y$ 的 $L^2$，不再有 $e^{-w}$。取
\[
 \begin{split}
 E^2&=\sup_w\sum_{\alpha}\|\sqrt F U_\alpha\|_{2,w}^2+
               \sum_{\alpha}(\|U_\alpha\|^2+
                                      \delta\|\mathcal B_\alpha\|^2),\\
 E_0&=\sup_w\sum_{l=0}^{m-1}\|u_l\|_{2,w},\qquad
                 R_1=s+E+E_0,\quad R_2=s^{3/2}+E+E_0 .
 \end{split}                                                     \tag{7}
\]
$\alpha$ 一律 $j\ge1$。所有普通导数用 $[l]$ 表总阶至 $l$。不同于 R7-I，需要同时证明末阶普通导数根本不入预算，以及低一阶纯短量只能单向地由高阶控制。这两项分别保证没有面积损失和没有隐蔽的 $e^{P W}$。

先作纯代数和沿短向的估计。$G_1=G-G_0$。有
\[
 \begin{split}
 \|u_{[m-1]}\|+\|(G_1,\mu)_{[m]}\|&\le P R_1,\qquad
                 \|(\mu-\mu_0)_{[m]}\|\le P s^{.75} R_1,\\
 \sum_{l<m}\|A_l\|+\sqrt\delta\|A_{[m-1]}\|
        +\sum_{l\le m,\ l\ge1}\|B_0^*(l)\|&\le P R_1 ,\\
 \sqrt\delta\,\|(b/\delta)_{[m]}\|&\le P(\sqrt s+E+E_0).
 \end{split}                                                     \tag{8}
\]
$A_0$ 在此表示 $A$，$a_0$ 才是 $t=0$ 的已知扭量。证明第一行，所有低于 $m$ 阶的 $u$ 由 (7) 展开。用
$\mu_t=-|u|^2/J_0-\mu^2/2$ 和 $G_t=2G\lambda$。含一个短导的 $m$ 阶最多用 $m-1$ 阶 $u$。最高纯角阶积分中若出现 $\partial_Y^m u$，展开普通导数，唯一未控的为 $(-p)^{\otimes m}u_m$，它以低系数乘积出现，沿 $t$ 分部一次即可，底边各 jet 已知，$t$ 导落在低乘子后仍有相同小量。$G_1$ 的同阶自项系数小，$\mu-\mu_0$ 所有项均保一小量。用 $m-10$ 阶预设时每个乘积至多一个因子超过已知低阶，且所有 $G_0$ 高阶按已知函数单拆。$G$ 是一般正定矩阵，无需假定共形类的任何预置角标。

第二行先用 (4)：$g$ 只用 $\partial_Y(G,\mu)$、低乘子、$u$ 和 $\mu a$，故按 $l$ 从小到大给 $A_l\ (l<m)$ 与 $B_0^*(l)$。零阶 $A$ 可沿短向积分，$\partial_Yu$ 已在第一行，各初边 $a_0$ 在 $A$ 的源中总乘小量。再用 (5) 展开 $A_{[m-1]}$。末式用 $b_t=-2\delta a^\sharp$，纯角 $m$ 阶积分中未控的 $A_m$ 仍在 $t$ 分部，底边 jets 已知。上述积分对单个 $w$ 同样成立，体范数可换为截面范数并把右侧 $E,E_0$ 换为相应截面量。特别在粗系数 $\chi_0$ 前只用第一行的截面版本，因该行完全不涉及 $\mathcal B$。

### 2.4 最高角导的补偿

置
\[
 X=\sum_\alpha\|\sqrt\delta F\partial_Y L_\alpha G_1\|,\qquad
 M=\sum_\alpha\|\sqrt\delta F\partial_Y L_\alpha\mu\|,
 \qquad L^a_\alpha=L_\alpha g+G_\alpha .
\]
则
\[
 \begin{split}
 X&\le P R_2,\qquad M\le P(s^{3/2}+s^{.75}R_1),\\
 \sum_\alpha\|\sqrt\delta F L^a_\alpha\|&\le P\sqrt s\, R_1 .
 \end{split}                                                     \tag{9}
\]
先区分**含至少一个短因子**的 $l=m$ 交换。$L_\alpha G_1$ 由 $G_t$ 展开，其首项为 $2G e (L_{\alpha-t}u)e^{-1}/\sqrt{J_0}$，其中 $\alpha-t$ 去掉一个纯短指标，仍含角收缩。对它求一次普通角导，最高 $u$ 项是 $U_{\alpha-t+i}-p_i U_\alpha$，不含 $u_m$。落在冻结系数 $p$ 上只乘 $m-1$ 阶；$\mu_t$ 的最高项同理且有小量。低于 $m$ 阶由 (8) 已足。因此以上两类 $X,M$ 项分别只需 $P\sqrt s R_1$ 和 $P(s^{3/2}+s^{1.25}R_1)$。

检查短约束的余项。在引理 1 中 $L_\alpha g$ 的 $\partial_Y\mu$ 由 $M$ 界，$\Gamma\tau$ 与 $e$ 的角导由 $s^{.75}X$ 及 $P\sqrt s R_1$ 界；若角导与 $L_\alpha$ 交换，击中 $p$ 只用 $G,\mu$ 的 $m$ 阶普通导。$\mu a$ 有 $s^{.75}$ 乘最高 $\sqrt\delta\mathcal B_\alpha$。$D^i$ 的主交换有且仅有一个角收缩被移掉时，由 (4)–(5) 处理纯短，$\sqrt\delta$ 乘新项只用 $P\sqrt s R_1$。当 $j\ge2$，$p_t$ 乘的同阶 $B$ 项有额外 $Ps^{.75}$。至多 $m-1$ 的项依 (8)。故暂得
\[
       \sum\|\sqrt\delta F L^a_\alpha\|
                  \le P(\sqrt s R_1+M+s^{.75}X).
\]

最后仅剩 $j=l=m$ 的 $X,M$。记 $H=G^{-1}L_\alpha G_1$，则
\[
 H_t=2e U_\alpha e^{-1}/\sqrt{J_0}+L_\alpha\mu\, I+R_H,\qquad
 \|\sqrt\delta F\partial_Y R_H\|
              \le P(\sqrt s R_1+s^{.75}(X+M)).
\]
这里至少一个冻结因子被 $t$ 导击中时出现 $p_t L_{\alpha-i+t}G_1$，它正是上面已处理的混合项。$m-1$ 个角收缩留在 $u$ 上的中间项求一次角导仍有至少一个切向收缩。全导都在 $G$ 及标架时乘小 $u$，用 $X$。此为与普通各阶 Hodge 相比新增的核对。其后按 R7-I §2.3 取迹和主散度，将 $D^i\partial_i U_\alpha$ 化为 $\partial_t\mathcal B_\alpha-L^a_\alpha$ 积分，在 $F H$ 无迹部上用二维散度椭圆估计。$F_t<0$，故沿短积分保下降权；侧边延零，$H$ 的零阶项由 (8) 支付。底边 $p=0$，这里没有 (5) 的底边混合项。得 $X\le P(R_2+M+s^{.75}X)$。在 $\mu_t$ 中，最高 $u:\partial_Y U_\alpha$ 由上式的 $\partial_Y H_t$ 换出，短向分部。余下 $p_t L_{\alpha-i+t}\mu$ 已处理，故 $M\le P(s^{3/2}+s^{.75}(R_1+X+M))$。联立即 (9)。


### 2.5 长方程的余项

下面的分解均在原仿射坐标，控制序列为
\[
 \begin{split}
 L_\alpha f+F_\alpha
      &=\delta\partial_i V^i_\alpha+\delta L'_\alpha+S_\alpha,\\
 \|\sqrt\delta F L'_\alpha\|&\le P(\sqrt s+E+E_0),\\
 \|\sqrt\delta(V_\alpha,\partial_t V_\alpha)\|
          &\le Ps^{.75} R_2,\qquad V_\alpha(0)=0,\\
 \int\|S_\alpha\|_{2,w}dw&\le P(s+s^{.75}R_1).
 \end{split}                                                     \tag{10}
\]
逐一核对如下。

**主交换。** (5) 的 $\rho_i$ 至一次角导和短导均为 $Ps^{.75}$，因 $p$ 及其导数有此界。引理 1 消去未控纯短量以后，$k$ 交换的同阶 $U$ 系数为 $Ps^{.75}\varphi$，同阶 $B$ 在来自 $P^i\partial_i$ 的项中带 $\delta$，无需另有小因子。主符号 $P^i$ 的高导只需 (8) 中的 $G$，$b$ 的高导也已估。至少两导击中 $b,T$ 后，$u$ 项最多 $m-1$ 阶；当较高阶击中 $T$ 时，保留它乘的低阶 $\partial_t u$，留给下面单算。各低阶乘积总阶至多 $m+1$，因而至多一因子不受低阶预设控制。

**粗乘子。** R7-I (4) 对 $\chi,T$ 解短 ODE，将 $\chi_0$ 乘子单独写出。它们只需 $u,G,\mu$、初边低系数、短积分，$T$ 中的系数含 $\lambda$，导 $T_t$ 同样。$\Xi,\theta-\theta_0$ 的同一粗乘子在 $G=G_0,\lambda=0$ 时消失。$L_\alpha$ 作用于这些乘子时，未积分的最高导 $L_\alpha u$ 已控，积分内的普通纯角 $m$ 阶把最高纯短项沿 $t$ 分部如 (8)。当 $m$ 阶落在 $T$ 时也仅需同样的短积分。$\mu\sigma$ 的 $\mu=\mu_0+(\mu-\mu_0)$ 由 (8)；唯一无未知小因子的粗源至多 $Ps\varphi$，其他最高未知的系数均带 $s^{.75}\varphi$。$\chi_0$ 的角导目前允许至 $m$ 阶，故 $\int\varphi^2\le P$ 与截面 $L^2$ 的体积分给出 $S$ 的一行。此处没有未积分的高阶 $\mathcal B$ 乘 $\varphi$，这是短仿射体系的一个用途。

**规则部分。** $f$ 内单独的 $\delta\mathcal P(-\Gamma a+a^2+\partial a_0)$ 用 (8)、(9)。$\partial_Y G$ 的 $L_\alpha$ 交换虽会求一次 $p$ 角导，也只用 $G$ 的普通 $m$ 阶。对 $\chi,T,\Xi$ 余下的系数，用 R7-I (5) 展开 $K$，把 $a\cdot a_t$ 换为 $|a|^2/2$ 的导和 $\lambda(a^\sharp,a^\sharp)$。于是在已控项外，只有
\[
       \delta\int_0^t C(t,r)\,\partial_i A(r)\,dr                 \tag{11}
\]
的最高角导可能丢阶，$C$ 是场、短 ODE 基解和所需低阶积分组成的核。$w,Y$ 略写。凡含 (11) 的最高项都另乘 $u,\partial_t u$ 或 $\mu$，含一次角、短导的低阶界仍为 $Ps^{.75}$。具体包括 $\theta,\sigma$ 在 (6) 的乘子，$\partial b$ 在 $\Xi$ 中的贡献，$T$ 在漂移交换子中的贡献。

对 (11) 的核对分三类。
* 若 $l\le m-1$，或不止一导落在 $C$ 和外乘子，只有普通导数至 $m$。积分内含未收缩普通 $\partial^{m} A$ 时，把唯一的 $A_m$ 项沿 $t$ 分部，由 (8) 付清。若上端已去掉积分且至少一额外导打在系数，则余项阶数最多 $m-1$。
* 若 $j<l=m$，先让一个纯短导打在整个积分，余下再作冻结收缩。上端出现 $\partial_i L_{\alpha-t} A$，最高为 $B_{\alpha-t+i}-p_i B_\alpha$，两者均有角收缩；求导冻结系数只乘 $A_{[m-1]}$。同样的计算处理 $\partial_i G,\partial_i\mu$ 积分。
* 若 $j=l=m$，先保留外导 $\partial_i$，移过 $L_\alpha$ 时的系数导只乘积分内普通 $m$ 阶，按第一类处理。$L_\alpha\int C A$ 的最高部分为 $\int C L_\alpha^{(r)}A$。为核对时刻不同的冻结，先在积分内把全部纯 $\partial_Y^m A$ 换成 $L_\alpha^{(r)}A$ 减去有至少一次短导的项，后者在 $r$ 分部。所得上端的 $m-1$ 阶项恰和 $L_\alpha^{(t)}$ 中含纯短导者的上端项抵消，因为端上 $p(t)=p(r)$。底端 $p(0)=0$。余下积分至多普通 $m-1$ 阶，外导 $\partial_i$ 后有普通 $m$ 阶，仍可在积分内再将纯短项分部。一次导落在外系数时也只须普通 $m$ 阶积分。因而真正需保留的只有 $\partial_i\int C\mathcal B_\alpha$，正好给出 (10) 的 $V$，$V_t$ 至多 $\mathcal B_\alpha$，底端为零。

若核 $C$ 本身带 $u$ 或 $a$ 的未积分值，$m$ 阶全落在单点 $t$ 的因子时按 $L_\alpha$ 收缩而非普通 $m$ 阶；落在积分内时沿短分部。$m-1$ 阶分配后若另有外角导，只需要在直接对 (11) 交换时保留全部打在 $\partial_i A$ 上的情形，不能在其余项随意外提 $\partial_i$。其余所有分配按 Leibniz 直接计算，总阶最多 $m+1$，至多一高因子，正合 (10)。这完成长方程核对。


### 2.6 纯短低一阶只需单向控制

按 R7-I §2.4 把 $\delta\partial V$ 项以角分部、二维散度的零阶符号和 $t$ 分部处理，代
\[
 D^i\partial_i(F U_\alpha)=\partial_t(F\mathcal B_\alpha)
    -F_t\mathcal B_\alpha-F L^a_\alpha+D^i(\partial_i F)U_\alpha .
\]
其绝对配对代价至多 $Ps^{.75}R_1^2$。$F$ 为 (3) 的光学图，$F_t$ 和 $\partial_iF$ 有界，$F$ 乘场后侧面延零，低阶系数可从图形域作 Lipschitz 延拓。也可先用 $(z,Y)$ 的凸截面最近点投影，再复合坐标；变换本身只使用低阶。上端 $V$ 取常值延拓，因 $V(0)=0$ 不需要角侧高度下界。

对 (6) 用 $F U_\alpha$ 和 $\delta FJ_0G^{-1}\mathcal B_\alpha$ 配对。第一个方程左侧体项中有
\[
 \tfrac12\left[-kF+(j-1)F+
                        O(Ps^{.75}\varphi) F\right]|U_\alpha|^2,
\]
因为 $\operatorname{div}_{w,t,Y} k=1+O(Ps^{.75}\varphi)$。此处 **$j\ge1$**，不付任何 $e^{W/2}$。$-kF\ge\eta/2$，$-F_t$ 有正下界。角主项消去；低乘子一角导和 $F$ 的导给 $P\sqrt s E^2$，$\varphi F$ 用末边上确界和 $L^1_w$。初边代价 $Ps^2$，$\mathcal B_\alpha$ 的底边来自短 jets 至多 $Ps$。由 (9)、(10) 对各前缀得
\[
                 E^2\le P\{s^2+s E+\sqrt s(E+E_0)^2\}.            \tag{12}
\]

剩下不能令 $E_0$ 也用有面积增长的通量。固定**光学数值** $z,Y$，有
\[
 (\partial_w)_{z,Y}=k-(Y/2+b)^i X_i-c\partial_t .
\]
因此对 $0\le l\le m-1$ 有精确等式
\[
 \begin{split}
 (\partial_w)_{z,Y} u_l={}&
  -(Y/2+b)^i X_i u_l+\delta P^i X_i A_l
                  -\delta P(p)\, B_0^*(l+1)\\
 & +\partial_t^l f+[k,\partial_t^l]u+
          \delta\sum_{r=1}^l\binom lr
                    (\partial_t^rP^i)\partial_i A_{l-r}.
 \end{split}                                                     \tag{13}
\]
这里 $c\,u_{l+1}$ 恰由 (2) 消掉。于是第一项有 $P E$ 的体积 $L^2$ 界，第二项有 $P\sqrt s(E+s^{.75}E_0)$，第三项有 $Ps R_1$。第二行全部为低一级普通导，$f$ 的 $\partial A$ 积分若有短导已去掉一重，最多 $m-1$ 阶。$[k,\partial_t^l]$ 只会用到 $\partial_t^l T$，漂移系数内同样无超阶，$\partial_t b=O(P\delta)$。$\partial_t^l f$ 中粗系数的独立源至多 $Ps\varphi$，最高乘子带小量。故第二行的 $L^1_wL^2_{z,Y}$ 至多 $P(s+\sqrt s R_1)$，坐标换元只付有界因子。对固定 $(z,Y)$ 自 $w=0$ 积到所需末层，截面向早处不减，Minkowski 给
\[
                  E_0\le P(s+E+\sqrt s R_1).
\]
没有 $P E_0$ 自项。与 (12) 联立得
\[
                        E+E_0\le P s .                          \tag{14}
\]

为恢复逐点，在每层先控制 $u_{[m-1]}$ 的 $\sqrt F$ 加权范数，普通导由 (7)、(14) 和冻结展开直接给出。$-ZF$ 在近边为正，$Z=t\partial_t+Y\partial_Y$，同 R7-I (13) 分部，去权损一阶，得 $\sup_w\|u\|_{H^{m-2}}\le P s$。一致内锥的 Sobolev 嵌入给 $C^{m-5}$ 同界，改进预设。光滑存在与延拓和原 MGHD 的识别仍按 R7-I §3.2，$F$ 以解的光学函数表示时同时在固定参数下继续其特征，因低阶倾斜和 $z_t$ 正界已得。只需 $s$ 足够小。任意初值邻域之后可固定 $d\ge10(m+10)$，有限串中所有早项于当前主项尺度都直接有 $m+4$ 阶初值界，不需 R7-I §4 的高阶单项恢复。



## 3. 有限阶的真空差和实验

在 R7-I §1 的收缩帽上，若给 R7-I (2) 仅到上述 $N$，$P=\omega^{o(1)}$，则其命题 A 与有限幂次版仍成立，**$N$ 是与初值邻域无关的固定数**。只将轮廓的 $d$ 及实际短初面小量调到所需尺度。给出剩余的差估计。

取 $n=40<m-20$。先以 $c_0=1.95$ 构造两份解，再在新解的 $c_0=1.7$ 帽上相减，因 $z-t=o(1)$ 仍在共同区域。$w=0$ 上短极化差至 $n+3$ 阶为 $O(P\epsilon)$，$t=0$ 上全部 jets 相同。有限串的 $\epsilon$ 可取主项 $A_j$。以新解的 $k,P^i,D^i,p$ 为 (1)–(6) 的主系数，未知换为 $\Delta u,\Delta A$，能量 (7) 改 $m$ 为 $n$。则
\[
                E_\Delta+(E_0)_\Delta\le P\epsilon,\qquad
          \|\Delta u\|_{C^{n-5}_{t,Y}}\le P\epsilon .            \tag{15}
\]
说明：(8) 的 $R_1,R_2$ 换为 $E_\Delta+(E_0)_\Delta$，已知初边项都消失。$G,\mu,A,b$ 的短 ODE 作差后，系数可视为给定，因两解均已得 $n+10$ 以上的低阶界。含普通最高纯短量的未收缩项仍只能在短积分内，故作同一次分部。主交换和 (9) 中 $H=G_{\rm new}^{-1}L_\alpha\Delta G$ 的最高项照旧，额外的主符号差只乘有多余 $n+1$ 阶的参考场。$k$ 差给 $\Delta b\,\partial_Yu_{\rm old}-(\Delta T)\partial_tu_{\rm old}$，前一项含 $\delta$，后一项的粗系数部分带 $Ps$，其余为 (11) 对 $\Delta A$ 的积分乘旧短导。$L_\alpha \Delta\mu$ 保留小因子，$\Delta\chi,\Delta\Xi$ 总再乘小量。故 (10) 无独立源，(12) 右侧 $s^2+s E$ 换为 $\epsilon^2$，(13) 初边为 $P\epsilon$，得 (15)。整个操作不需光学函数差。

于是 $|\mathcal L\Delta u|\le P s\epsilon\varphi$，由 (1) 的差及 (15) 直接给出。核心沿原角标积分得
\[
          \Delta u(w,t,Y)=\Delta u(0,t,e^{-w/2}Y)+O(Ps\epsilon). \tag{16}
\]
$G\lambda$ 的主差按 R7-I (15) 的非退化线性映射取得。初值和多频率份额为 R4-I §§3、5、14 的真实约束构造，观测取 R7-I §§5–6，预算使用不变。本结论加强的是 R7-I **混合输入**版本，不声称 R7-I (25) 的纯角版本已固定阶化。

## 4. 范畴新引理。把晚层所需总预算降到任意固定正数

这一步独立于以上传递计算，改变了等号频率的量词。固定原初相紧盒 $K$ 及 $N$，用 R3-I §1 的
\[
  B_D(z)=\int_0^{L_D(z)}
           \left|\int_0^\tau\mathcal T_D(z,r)dr\right|^2d\tau ,
                  \qquad  G_N(D)=\{B_D,L_D\le N\}.
\]
也可去掉 $L_D$ 的条件。固定时间方向，以紧初片穷尽 $K_R^\Sigma$，包含全部初相底点。设 $B_{D,R}$ 为同一预算只取曲线仍在 $D^+(\operatorname{int}K_R^\Sigma)$ 内的初段。实际可取在该开依赖域中的所有紧前缀的上确界（从初片起的相对未来开域）。则
\[
     B_{D,R}\uparrow B_D,\quad
    \mathscr B(D)=\int_K\min(N+1,B_D)\,dz
                   \text{ 在 }X\text{ 上下半连续，即 lower semicontinuous}.
\]
第一条因任何紧前缀的过去与 Cauchy 面交于紧块；第二条由有限实验平滑稳定和 Fatou。$B_{D,R}$ 对固定 $D$ 可测，内域由初片限制的数据唯一决定。若希望不使用开依赖域的参数族，等价地先选有限多个初相小块和各自紧前缀，从下逼近同一截断积分，再取 $R$ 包含其全部过去。

**引理 2。** 设 $\mathcal C\subset X$ 有如下性质。给任意有限阶上限 $j$ 和任意 $\epsilon>0$，存在 $q(j,\epsilon)>0$。每个 $D\in\mathcal C$、任意充分大 $R$ 上，都能作一份新资料 $D'$，与 $D$ 在 $K_R^\Sigma$ 内相同，差的至 $j$ 阶原权半范至多 $\epsilon$。在 $G_N(D)$ 上，设 $\mathcal I_D(z),\mathcal I_{D'}(z)$ 为两份真实发展中各自上述内段之后的任意有限观测段，写
\[
 b_D(z)=\inf_{H'=\mathcal T_D}\int_{\mathcal I_D(z)}|H|^2d\tau ,
 \quad b_{D'}(z)\text{ 同理}.
\]
允许不用的标签代价为零。若能使
\[
        \int_{G_N(D)}
             \big[\min(1,b_D)+\min(1,b_{D'})\big]\,dz
                           \ge q(j,\epsilon),                   \tag{17}
\]
则 $\mathcal C$ 无处稠密。也可只在外测度 $\ge q_1$ 的子集给逐点和下界 $q_2>0$，该形式无需观测段的可测选择。$\mathcal C$ 本身不要求闭或可测。

证明。若它在某相对开集中稠密，取该开集内一个中心 $D_*$ 的有限阶加权上确界半范开球 $U$，半范可按任意有限个导数分别取上确界再取最大值，仍给原拓扑。取 $\epsilon$ 小于各容许半径四分之一，$q=q(j,\epsilon)$。令 $S=\sup_U\mathscr B$，因下半连续可选 $D\in U\cap\mathcal C$ 使 $\mathscr B(D)>S-q/8$。再取 $R$ 大，使
\[
       I_R=\int_K \min(N+1,B_{D,R})\,dz > S-q/4 .
\]
还要求 $D-D_*$ 在 $K_R^\Sigma$ 外的所取加权半范都小于容许半径四分之一，因二者均满足原 $X$ 的小 $o$，总能做到。这样任意所述 $D'$ **仍在 $U$**：内区和 $D$ 完全相同，外区代价最多半径一半。尤其 $\epsilon$ 的选择早于近极大的 $D$，无需按 $D$ 到球边的全局距离再缩小。

两解的 $I_R$ 相同。任一后段成本都是其对应的总预算扣除内段后的下界项，因原函数的起始常数允许任意。对 $z\in G_N(D)$，$B_{D,R}\le N$，所以即使用 $N+1$ 截断，两份预算各自的增加量仍分别支配 $\min(1,b_D)$ 和 $\min(1,b_{D'})$。其余标签增加量非负。故
\[
     q\le\mathscr B(D)+\mathscr B(D')-2I_R<q/2,
\]
矛盾。外测度版本取可测的两增加量之和作上界即得。证毕。

本引理的用途在于，若几何和所需相量有任意一组可数分档的固定常数，可对每档用一次 (17)。不需要在同一个 $D$ 上把每条线成本做大到预先的 $N$，也不需要一列 $D_i\to D$ 在所有半范中收敛。每次新资料本身须属于原 $X$，其尾部仍有全阶小 $o$。对 R4-I §3 的 AF 信号，$T$ 取远晚于所选 $R$，实际入口在外球发出的首达面上，当然已出 $K_R^\Sigma$ 的依赖域。初值近极大段和两份实验的前后关系由此自动满足。



## 5. 等号频率的实际扰动

给出引理 2 的一项具体应用。此处把 R7-I §6 的固定幂次余量去掉，同时允许末端角宽随剩余仿射长的任意小于 $1/2$ 的固定次幂收缩。代价是需要**统一**的角几何和靠近末端的衰减界。后面再尝试削弱。

### 5.1 输入与结论

按 R7-I §6 的重标 $T_{\rm AF}^{-2}g$，以下记 AF 尺度为 $T_{\rm AF}$。短向 $t$ 的长度 $s$ 是重标单位中的一个**固定正小数**，统一地先按几何常数选，实际脉冲宽 $T_{\rm AF}s$。设
\[
 \begin{split}
 x&=H(1-e^{-w}),\quad h=He^{-w},\quad
     Y=(y-y_*)/R,\qquad R=r e^{-\beta w},\\
 0&\le\beta<1/2,\qquad \gamma=1-2\beta>0,\qquad
           \delta=s h/R^2\asymp s e^{-\gamma w}.                 \tag{18}
 \end{split}
\]
$H,r$ 上下有正界。固定 $b_*>0,C<\infty$。要求 $t=0$ 原入射面为 R7-I §1 的真实单侧割前帽，$|Y|<4$，$0\le w\le W$，且
\[
 \begin{split}
 \sup_w\|(G_0,G_0^{-1})(w)\|_{C^N_Y}
        +\int_0^W e^{b_*w}\psi(w)^2dw &\le C,\quad
       \psi(w)=\|\chi_0(w)\|_{C^N_Y},\\
 h(W)&\ge(C T_{\rm AF}\omega)^{-1},\quad
       x(W)-x_*\ge (C T_{\rm AF}\omega)^{-1},\\
       \omega&\ge C^{-1}T_{\rm AF}^{\,1+2\sigma}.                 \tag{19}
 \end{split}
\]
入口角协动量按重标单位有界，首达标签、同批球的含义如 R7-I §§1、6。$N$ 同 §2 固定。也可将第二行的 $x$ 余长改为 $C^{-1}/\omega^2$，取 $s$ 更小即可。$\psi$ 不含常数 1。$C$ 可同时统一初角球的重标光滑几何。$\beta$ 只要求上界严格小于 $1/2$，可逐标签选。

**定理 3。** 对原 $X$ 的剩余集，每一固定相盒 $K$ 及 $N_{\rm bud}$，沿任何 $T_{\rm AF}\to\infty$ 的单批入射球，$G_{N_{\rm bud}}(D)$ 内具有 (18)、(19) 同一组常数的标签外测度趋零。此为 X 的真空初值陈述。它不要求该批标签在新解中仍对应弱出口图，也不要求固定指数超过 $1+2\sigma$。证明分三步。

### 5.2 收缩帽的常数保持有界

预设系数尽量不使用 $W$ 的任何幂。取 $0<\lambda_*<\min(\gamma,b_*,1)/20$，
\[
        \eta(w)=\eta_* e^{-\lambda_* w},\qquad
      \eta_*/\lambda_*=.01,\qquad
        F=c_0-z-|Y|^2/4-\int_0^w\eta .
\]
$\mathcal L=\partial_w+\beta Y\cdot\partial_Y$，$k$ 中 $b$ 与 $T$ 仍为上文漂移。R7-I (4)–(6) 原样成立，只是 $\delta$ 随 $w$ 变；它只作为各短 ODE 和角配对的系数，不被求长导。底面
$\mathcal L(J_0a_0)=-\beta J_0a_0-J_0 C_0$
中 $\|C_0\|\lesssim\psi$，$\mathcal L(J_0\mu_0)$ 是 $\delta$ 乘有界量。因此长面标架、初值和各级短 jets 只用 $\int\psi+\int \delta/s\le C'$，由 R7-I §2.1 同一归纳有常数界，凡需 $s$ 的仍为 $C's$。以下常数允许依赖 (18)、(19) 的几何常数及固定阶，均不依赖 $W,T_{\rm AF},\omega$ 和足够小的 $s$。

在 §2 的低阶预设内，$b$ 及低阶导 $\le C'\delta$，$T$、$T_t$ 和 $\chi-\chi_0$ 的低阶导 $\le C'(\delta+s^{.75}\psi)$。由 (3) 同法求 $z,p$，$\int(\delta+s^{.75}\psi)\le C's^{.75}$，故这些低阶界仍统一，且 $kF\le-\eta/2-\beta |Y|^2/2$。$k$ 交换中的线性膨胀改为 $j\beta$，抵消半散度 $\beta$；$[k,X_i]$ 的余项仍为 $-(X_i b^a)X_a+R_i\partial_t$，$R_i=-X_i c+c(p_i)_t=O(C'\delta)$。故 (5)、(6) 在替换 $j/2$ 后保持。

在 (7) 的体积项中把 $|U_\alpha|^2$ 换为 $\eta|U_\alpha|^2$，$\delta|\mathcal B_\alpha|^2$ 保留；纯短项换为
\[
             E_0=\sup_w e^{-\lambda_*w}
                             \sum_{l<m}\|u_l\|_{2,w}.
\]
说明加权后的各处常数，免得把 $W\lesssim\log(T_{\rm AF}\omega)$ 误作统一界。固定 $w$ 记
\[
 D_u(w)=\sum\|U_\alpha\|_{2,w},\quad
 D_a(w)=\sum\|\mathcal B_\alpha\|_{2,w},\quad
 R_w=s+D_u(w)+e^{\lambda_* w}E_0 .
\]
有
\[
 \begin{split}
 &\|\sqrt\delta R_w\|_{L^2_w}
    +\|\delta R_w/\sqrt\eta\|_{L^2_w}
                          \le C'\sqrt s\,R_1,\quad
 \int\psi R_w\,dw\le C'R_1,\qquad
 \|\sqrt\delta D_a\|_{L^2_w}\le C'E.                             \tag{20}
 \end{split}
\]
由 Cauchy 和指数所选余量直接得到。按截面逐层作 (8)，第一行及 $A_l,\ B_0^*(l)$ 直接以 $C'R_w$ 为界，$\mu-\mu_0$ 仍有 $s^{.75}$。$A_{[m-1]}$ 至多 $C'(R_w+D_a)$，$b/\delta$ 的相应量至多 $C'(1+R_w+D_a)$。在 (9) 中，所有非最高角量都乘 $\sqrt\delta$，用 (20)；纯角 Hodge 取迹后 $\sqrt\delta\mathcal B$ 仍直接在预算中。于是 (9) 无变动。对 (10)，$\sqrt\delta L'$ 的已知源是 $\sqrt\delta$ 乘常数，$V$ 的 $\sqrt\delta$ 界同前，$S$ 的 $L^1_w$ 只用 $\int\psi R_w$ 和 $\int\psi$。不含 $\psi$ 的 $k$ 交换小项均带 $\delta$，可入 $L'$，包括 (5) 在长方程上所生的全部新项。角主项配对及 $\delta L'$ 只多用 $\sqrt{\delta/\eta}\le C'\sqrt s$。$s^{.75}\psi F|U_\alpha|^2$ 由末边上确界和 $\int\psi$ 控制。因此 (12) 无变动，常数全部统一。

(13) 第一项现在在 $[0,w]$ 只需 $C'e^{\lambda_*w/2} E$，其余用 (20)、$\int\delta,\int\psi$ 或 $\int \delta D_a\le C'\sqrt s E$，故除 $e^{\lambda_*w}$ 后 $E_0$ 估计也保持，得到 (14)。逐层去权嵌入首先只能给
\[
            \|u(w)\|_{C^{m-5}}\le C's e^{\lambda_* w}.             \tag{21}
\]
在 $m-10$ 阶以内对 $\mathcal L u$ 求导。粗项的已知系数是 $\psi$ 乘 $O(s)$，其余多数一高因子用 (21)，乘子低阶用原预设；规则项中 $\partial A$ 用至多额外二角导，全部带 $\delta$。故右侧逐层至多
$C'(\delta+s\psi)(1+e^{\lambda_*w})$，可积为 $C's$。沿固定原角标积分，交换的 $j\beta$ 取正号，因此 **低阶有 $C's$ 一致界**。为保证这一步固定 $t$ 的原角线一直在已有域内，可先在核内作，或在整个 $F$ 域按下段的光学作法。


准确地，在整个 $F$ 域对 $k u$ 交换普通导数，沿 $k$ 特征向过去积分。$kF<0$，底边切向，线不离开；主交换仍给 $j\beta$，其余系数为 $C'(\delta+s^{.75}\psi)$ 乘至多一份 (21)，故同一可积估计。这样闭合预设和实际存在。短导中若有 $T$ 的高导，(11) 只需再多两阶 $u$，已预留五阶。差估计 (15) 同改法，先得 $E_\Delta+(E_0)_\Delta\le C'\epsilon$，逐层取 $n-5$ 阶界 $C'\epsilon e^{\lambda_* w}$，再沿 $k$ 恢复 $n-10$ 阶为 $C'\epsilon$，因差的源均带 $\delta$ 或 $s\psi$。在共同内核沿原角标用
\[
          |\mathcal L \Delta u|\le C'\epsilon(\delta+s\psi)
\]
便得 (16) 的 $O(C's\epsilon)$ 余量。所用角帽中 $t\in[0,1.2],\ |Y|<1/2$ 保有固定余量。

### 5.3 几何误差在等号处仍为小 $o$

以下 $T_0=T_{\rm AF}$，$L_0=T_0\omega$，入口 $h_*=h(w_*),R_*=R(w_*)$，$W$ 不必趋无穷。取 $s$ 固定。只要 $x-x_*\le C's/\omega^2$，由 (19)
\[
 h\asymp h_*,\quad R\asymp R_*,\quad
        \Delta w\le C's/(\omega^2 h_*)=O(T_0/\omega)=o(1).
\]
令 $\psi_1=\psi+e^{-\gamma w}$。有
\[
 \|\psi_1\|_{L^2([w_*,w_*+\Delta w]\cap[0,W])}
      \le C'e^{-\nu w_*},\qquad
          \nu=\min(\gamma,b_*/2)>0 .
\]
由 (18)、(19)，某固定 $\kappa>0$ 满足
\[
 \frac{R_*^{-1}}{\sqrt{L_0}}+
         \frac{e^{-\nu w_*}}{\sqrt{L_0h_*}}
                \le C'L_0^{-\kappa}.                            \tag{22}
\]
例如取 $\kappa=\min((1-2\beta)/2,\nu,1/2)$，以 $\beta$ 的统一上界计算。

沿用 R7-I §5 的短仿射观察，$K_x=k/h$，$\beta_x=R b/h$，$D_b=T/h$，$\beta_x$ 这里指角移速，不是收缩率。各低阶角界为
\[
 |\partial_y^i G|\lesssim R^{-i},\quad
 |\partial_y^i\beta_x|\lesssim sR^{-1-i},\quad
 |\partial_y^i(D_b,\partial_tD_b)|\lesssim
                       s\psi_1/(hR^i),\qquad |\chi|\lesssim\psi_1 .
\]
由 §5.2 的 ODE 和 $\delta\lesssim s e^{-\gamma w}$。对任一自洽前缀有
\[
 \big\|R^{-1}+\psi_1/(h\omega)
                  +s^2\psi_1/(hR\omega^2)\big\|_{L^2_{\bar\tau}}
      \lesssim \sqrt{T_0} L_0^{-\kappa},                         \tag{23}
\]
$\bar\tau$ 为重标固有时。事实上第一项乘 $\sqrt{s/\omega}$，第二项用 $d\bar\tau\lesssim\omega h\,dw$，分别正是 (22)；末项的额外 $1/(\omega R)$ 趋零。R7-I (20) 的变化及 $|t-t_0|$ 于是至多 $C'\sqrt{T_0s/\omega}\,L_0^{-\kappa}$，角标偏移满足 $|Y|\lesssim s/(\omega R_*)$。量均趋零，测量完成。$G,\lambda$ 的长向变化满足
$|\mathcal LG|+|\mathcal L\lambda|/s\lesssim \psi_1$，
故其余 (21)–(22) 的几何误差也有改进。特别，$M-(\omega/s)C_*$ 的 $L^2_{\bar\tau}$ 为 $O(\sqrt{T_0} L_0^{-\kappa})$，$N$ 的 $L^1$ 为 $O(T_0L_0^{-2\kappa})$。

记 $b_{\rm obs}$ 为该段原**物理**固有时下的最小潮汐原函数平方积分，即 (17) 的 $b_D$ 或 $b_{D'}$。重标原函数范数为 $\sqrt{T_0 b_{\rm obs}}$。在 R7-I (23) 只让这一部分保持原量级，其余均用 (23) 的改进。得到
\[
 \left\|C_*-c_*-\int_0^{t_0} C_*G_*^{-1}C_*\,dt\right\|_2
      \le C'\sqrt{T_0s/\omega}
                         (L_0^{-\kappa}+\sqrt{b_{\rm obs}}).      \tag{24}
\]
例如二次项的交叉误差是 (23) 乘 $(s/\omega)\sqrt{\omega s}$，两个几何误差相乘只花 $O(T_0s/\omega)$ 再乘 $L_0^{-2\kappa}$。这里所有常数可依赖固定 $s$，牵涉吸收 (16) 及 R7-I (24) 中的 $C's$ 时已预先用 §5.2 的统一常数选小。

### 5.4 一份固定小振幅击穿近极大预算

给定某组统一几何常数、相盒预算及固定正份额。按 §5.2 选择 $s>0$，再给任意 $X$ 邻域的阶 $j$、容差 $\epsilon_X$。只在一张固定极化角图取 R4-I (11) 的单脉冲
\[
                \mathfrak a\, f(v/s)\,P_{T_0},
       \quad \mathfrak a=\epsilon_1 T_0^{-\sigma},
       \quad \operatorname{supp} f\Subset(1/2,1),                 \tag{25}
\]
$v$ 重标，$f'$ 在某固定子段模有正下界。$\epsilon_1>0$ 按 $s,j,\epsilon_X$ 及固定角图统一选小。有限角图取一保留统一正份额，不需按频率分组。初值实现如 R4-I §3，说明一个量词差别：固定 $T_0$ 时仍是小 $o$ 的光滑 AF 端，因短领内改动支于有限半径，约束修正的锥核把小 $o$ 送至小 $o$。在充分大 $T_0$ 上至 $j$ 阶的半范代价至多 $C_{j,s}\epsilon_1$，重标局部光滑常数由原 $D$ 在充分晚的端区趋平直给出。没有声称这些固定 $\epsilon_1$ 的资料随 $T_0$ 在 $X$ 中收敛到 $D$，引理 2 无此要求。

对两解作 (24) 之差，$G_*(0)$ 相同，$\partial_{t_0}G_*=2C_*$。$C_*$ 差在早段为 $O(C's\mathfrak a)$，在峰段至少 $c'\mathfrak a$，由 (16) 及 $w=0$ 自由极化。早段锚定常矩阵，吸收 $C's$ 项，得
\[
     c'\epsilon_1 T_0^{-\sigma}
        \le C'\sqrt{T_0s/\omega}
                     (L_0^{-\kappa}+\sqrt{b_D}+\sqrt{b_{D'}}).
\]
由 (19)，$\sqrt{T_0/\omega}\le\sqrt C\,T_0^{-\sigma}$，故充分晚时两份物理成本的截断和至少 $c''\epsilon_1^2$。此下界与标签所取频率及帽的高度无关，正是 (17)。对以上常数和标签份额作可数分档，应用引理 2 得定理 3。证明没有把原拓扑改成固定阶球的拓扑，球仅用于逐个无处稠密论证。


## 6. 累加多个真实有限实验。可失去一个不可和的频率因子

定理 3 只须无穷多批，未要求所有大尺度均可播入。若有**逐环**的供给，可再让频率或相量稍低。这里提出另外一个范畴引理，证明中需处理真实初值的高阶代价是否在重复脉冲下失控。

### 6.1 内预算与谱列

固定端、初盒及预算 $N_{\rm bud}$。对半径 $R$ 记
\[
          I_R(D)=\int_K\min(N_{\rm bud}+1,B_{D,R})\,dz.
\]
穷尽沿选定端取坐标半径，其他端可一并扩大。它在 $D$ 上下半连续（取下极限的方向）。确实任一紧前缀的全部过去与初片交于开球内的紧块。对其过去锥至初片的紧时空段取留有余量的邻域，有限时间稳定性给邻域中的共同发展和锥场收敛。小幅扩大锥仍不能从该前缀向过去越过邻域侧壁或在圈定初块外抵初片，否则用紧块上的光滑时间函数参数化，极限曲线违反原来的余量。故同一内检验在邻近资料仍有效。取前缀上确界再用 Fatou。这样稠密选择下一份资料时，只保持已累计的 $I_R$ 即可，过去各批的标签均可改变。

取足够大的固定 $Q_*>1$，$T_j=Q_*^j$。先按 (18)、(19) 的一组统一几何常数，改为
\[
       \omega\ge T_j^{1+2\sigma}l_j,\qquad
       0<l_j\le1,\qquad l_j\ge T_j^{-\kappa_*},                  \tag{26}
\]
其中 $\kappa_*>0$ 足够小，以下只需
$\kappa_*<\min(\sigma,\kappa)$，$\kappa$ 如 (22)。在第 $j$ 批须有外测度 $\ge m_j>0$ 的 $G_{N_{\rm bud}}(D)$ 标签，且
\[
                       \sum_{j=1}^\infty m_j l_j=\infty .        \tag{27}
\]
两列预先固定。要求某个 $j_0$ 后每一批都满足，可把 $j_0$ 列入可数分档。也可在预定的一列批次上作，跳过的批令 $m_j=0$。每批在 $[T_j,2T_j]$ 内选公共球尺度即可。选取 $Q_*$ 只需大到任一批所用全部初值球和保护环都在半径 $T_{j+1}/4$ 内，通常用坐标球可取统一常数。若另一端需要，先将 $B_R$ 解释为只切此端的初块，不要求其余端紧，$\bigcup_R B_R=\Sigma$ 即可。

**定理 4。** 在这些逐环条件下相应资料类无处稠密。特别 $m_j$ 可固定常数，$l_j=1/(1+j)$，即每个固定几何尺度倍增环只需 $\omega\gtrsim T^{1+2\sigma}/\log T$。可进一步用倒数对数乘任意给定的迭代对数，只要 (27)。也可让相量趋零，例如 $m_j=l_j=(1+j)^{-1/2}$。这里不对不可数多列同时断言剩余性。

先核对有限实验。(26) 仍使 $T_j/\omega\to0$，且 $L_0^{-\kappa}=o(\sqrt{l_j})$。按 §5.4 选振幅系数 $\epsilon_1$，充分晚时
\[
       \min(1,b_D)+\min(1,b_{D'})\ge c\epsilon_1^2 l_j
\]
对保留标签成立，$c$ 统一。实验发生在 $D^+(B_{T_j/2})$ 以外、$D^+(B_{T_{j+1}/2})$ 以内。前一项因入口有从更外球来的因果线，后一项因 R7-I §3.2 的特征域识别只用内向面保留的初值和重标 AF 领。具体过去侧只会达到 $t=0,w=0$，前者在旧内域的边上，后者来自初始球外固定比例小环；初片外沿可取严格余量。也可只从大初块的开依赖域作同一构造，不用先补全部远端。于是
\[
 I_{T_{j+1}/2}(D)+I_{T_{j+1}/2}(D')\ge
       2 I_{T_j/2}(D)+c'\epsilon_1^2 m_j l_j .                   \tag{28}
\]
只须向前选其中较大者。各 $D'$ 在半径 $T_j/2$ 内与 $D$ 同一，故不需要保持前面所有真实轨道的编号。


### 6.2 远场恢复高阶，不沿多批丢导

证明 (28) 能以同一 $\epsilon_1$ 任意有限次迭代。单次 R4-I §3 的短初值实现，其至 $j_X$ 阶加权代价需要原 AF 区域有某更高的固定 $M$ 阶控制。若每一步都把 $M$ 提高一次，则会使可选起始环与所需迭代数互相依赖。下面的外部估计避免这一点。

在半径 $T$ 的重标坐标，$E$ 记外端填充修正（度量和二基形二元组），$\epsilon_*=\epsilon_1 T^{-\sigma}$。取 $\sigma<\nu<1$ 固定。重标环半径 $R\ge1$ 时，令 $C^k_\nu$ 表各环缩放到单位大小后的 $C^{k,\alpha}\times C^{k-1,\alpha}$ 范数乘 $R^\nu$ 取上确界，二基形再乘 $R$，$0<\alpha<1$ 固定。源对应 $C^{k-2,\alpha}$ 且乘 $R^{2+\nu}$。若背景在 $R\ge1$ 及所需固定内邻域至 $M$ 阶充分接近平直，单次低阶填充有
\[
 \|E\|_{C^{k_0}_\nu}\le C\epsilon_*,
 \qquad \|E\|_{C^M_\nu(R\ge R_*)}\le C_M\epsilon_*              \tag{29}
\]
对固定 $R_*$，例如在过渡环半径 $<2$ 时可取 $R_*=4$。$k_0$ 覆盖 $j_X$ 及固定低阶，仅为本引理可增大。$M$ 一次选足，既保证低阶构造也满足下面最高阶乘积；第二个界不要求高于 $M$ 阶的背景控制。所有常数允许依赖 $s$。

证明。按 R4-I §3.4 的外向锥核，记右逆为 $\mathcal R$。其加权估计对任意 $\nu<1$ 一样成立，远环的比率是 $(R_{\rm source}/R)^{1-\nu}$。虽背景只有 $\sigma$ 权，小的非线性最高系数只要一致小，含修正的所有项由修正给出 $\nu$ 权，因此低阶压缩就在 $\nu$ 权里做。给定具体光滑初值的解有 $M$ 阶有限范数，这只需其本身高阶有限，微分提升可用同一压缩和伸缩、旋转交换。接下来追踪常数时才要求只用到背景 $M$ 阶。

写 $E=\mathcal R f$。在外于过渡环处，$f$ 是真空约束减去平直线性主部后的相对差，因未修正背景在那里已是真空。取平滑截止 $\zeta$，在 $R\le r_1$ 零，$R\ge r_2$ 一，$2<r_1<r_2\le4$。用
\[
             \zeta E=\mathcal R(\zeta f)+[\zeta,\mathcal R] f .
\]
在固定近环，交换子比原核多一阶平滑：核多出 $\zeta(x)-\zeta(y)$，对角附近有一阶零点。可由 Taylor 展到任意有限阶，主项为齐次核乘 $(x-y)^\alpha,\ |\alpha|\ge1$，多一阶的最高奇异导数用同一 Hölder 估计；剩余取足够高阶直接绝对积分。角冠单分解是源侧光滑乘子，与截止可交换。远环交换只见有界支持源，任意阶核微分都给所需权。源在截止过渡带外若无高阶估计，先把比 $r_1$ 略小的内径以内分离，因与非零截止有固定距离只需低阶界。故此项的 $C^k_\nu$ 只用整体 $k_0$ 和稍大外域的 $C^{k-1}_\nu$ 级修正，背景最多 $k-1$ 阶。

在 $\zeta f$ 中把 $\zeta$ 送入每个最高阶 $E$，交换的余项只用 $k-1$ 阶修正。$\zeta E$ 的最高系数由背景接近平直及 $E$ 的低阶小量给出，取得足够小以吸收；最高背景系数只乘低阶 $E$，不损阶。具体在度量二阶项是逆度量系数差乘 $\partial^2 E_g$，以及 $O(E_g)\partial^2 g_{\rm old}$，在动量一阶项为同样的联络和 $\partial E_K$。乘积中的其余中间分配总导阶 $\le k$，若最高未知未到 $k$ 则由前一级界控制。于是从 $k_0$ 到 $M$ 采取有限多个逐步外移、留有正间隙的截止，就得 (29)。在加权 $M$ 阶先验有限性方面亦可用这些截止配差商逐级证明。这个估计不要求把外环上的自由 Cauchy 数据高阶误差完整恢复，只在严格更远区域恢复。

### 6.3 逐环提高预算

若定理 4 某分档在开球 $U$ 稠密，先取球中有固定内部余量的资料。选 $k_0,M,\nu$，再取 $\epsilon_1>0$ 足够小。起始批 $j_1$ 取大，使原背景重标后至 $M$ 阶在全部所需环上小。原 $X$ 的小 $o$ 条件到 $M+1$ 阶也给所需 Hölder 小量。按 (29) 放回原单位，单次改动在 $R_{\rm phys}\ge R_*T_j$ 的 $M$ 阶加权代价至多
\[
        C_M\epsilon_1(T_j/R_{\rm phys})^{\nu-\sigma}.
\]
在更近的本环 $k_0$ 阶加权代价 $\le C_{k_0}\epsilon_1$，内域不动。因 $T_j$ 几何递增，任一位置最多受一次或有界次近环影响，远场贡献是统一收敛的几何和。故所有有限迭代均留在 $U$；尚未用的外环上 $M$ 阶重标背景持续足够小。$Q_*$ 需同时容下这个固定外移和下一批的内邻域，取例如足够大的固定倍数即可，与 $M$ 无关。

每步在当前开集内以稠密性选有该档性质的资料；相对上一选择的 $M+1$ 阶加权误差可预取为可和的任意小数，且由 $I_R$ 下半连续可令预算损失小于 (28) 新增量的四分之一。首步可先取该类资料再定 $j_1$。第二步以后固定的 $j_0$ 保证所需批次都有条件。取 (28) 较大的一份转向下一步，即每步净增至少 $c'\epsilon_1^2 m_jl_j/4$。按 (27)，有限多步后即超过 $(N_{\rm bud}+1)|K|$，矛盾。每步都在 $X$，没有取无限多固定振幅壳的极限。证毕。

若只从无穷多批知道不统一的可见性，不能将本节的固定序列换成每次选择资料后再临时决定的发散序列。每次摄动可以把下一个可用的批推到极远，导致实际选中的下界可和。等号频率且统一正份额时 §4–5 不需要这条逐环假设。


## 7. 固定阶版本如何去掉混合角导

09:40 UTC。以下改进 §3 的 $\beta=1/2$ 版本。保留 $P=\omega^{o(1)}=s^{-o(1)}$，$W\le P$。把 R7-I (2) 换为
\[
 \|G_0^{\pm}\|_{C^N_Y}\le P,\qquad
     \varphi=1+\|\chi_0(w)\|_{L^\infty_Y},\qquad
                   \int_0^W\varphi^2 dw\le P .                  \tag{30}
\]
$N$ 是很大的绝对固定数，允许在本节按 $m,n$ 再增大，与 $d$ 无关。此处还保留先取角上确界的零阶径向积分。下面给出克服最高纯短导数缺失的两步，不能直接把 R7-I §7 的各向异性平滑搬过来。

### 7.1 只用低阶光学倾斜

由 R7-I §7.1，$\mathcal L Y_\chi=\chi_0,\ Y_\chi(0)=0$ 的原函数、$e_0,a_0,\mu_0$ 与底边 jets 在任意预定固定阶有纯角界，需小量的仍带 $s$。作 (3)，先在光滑存在前缀上按 §2.1 预设 $u$ 的低阶纯导。漂移有
\[
 T=N_1\chi_0+\delta V_1,\qquad
 \|N_1\|_{C^{30}_{t,Y}}\le Ps^{.75},\quad
 \|V_1\|_{C^{30}_{t,Y}}\le P,\quad
 |\mathcal L\partial_t^l N_1|\le Ps^{.75}\varphi,\ 0\le l\le6 .
\]
最后一式用 (1) 及其短导，$N_1$ 只需 $G,\mu,u,G_0$、标架的代数和短积分，不对 $a_0$ 求长导。先求 $p$，它沿 (3) 的主特征
\[
 Y'=\beta Y+b+\delta p^\sharp,\qquad t'=-T+c
\]
满足
\[
 p_i'+\beta p_i=-X_i T-(X_i b^a)p_a
                         -\tfrac{\delta}{2}X_i(G^{-1})^{ab}p_a p_b .
                                                                    \tag{31}
\]
其中 $\beta=1/2$。在 $|p|\le1$ 下路径对 $\rho(w)=\int_0^w\varphi$ 为 $P$-Lipschitz。沿任何该路径
\[
   \left|\int_{w_1}^{w_2}
      \partial_Y^j\partial_t^l T(w,t(w),Y(w))\,dw\right|
       \le Ps^{.75}|\rho_2-\rho_1|^{\,1-j/20},
                              \quad j+l\le5 .                   \tag{32}
\]
核对：$\chi_0=\tfrac12G_0^{-1}\mathcal L G_0$。沿路平移 $Y(w)+a$，$\int\mathcal L G_0$ 为端值差加 $\int[\beta(Y+a)-Y']\partial_Y G_0$。端差零阶 $\le P|\Delta\rho|$，20 阶 $\le P$，插值得 $j$ 次 $a$ 导的指数 $1-j/20$；余项同样。含系数部分用 Young 积分，$i$ 个角导落在 $\partial_t^l(N_1G_0^{-1})$ 时，其沿路 Hölder 指数至少 $1-i/20$，常数 $Ps^{.75}$。这里若 $N_1$ 只在移动上图内给出，沿曲线的导数插值可在曲线的同侧用小平移：取曲线 $t(w)-C|a|+O(|a|)$，$Y(w)+a$，始终向下，底端以已知短 jets 延拓。端差零阶由长导界，20 阶由纯 $t,Y$ 导界。对固定方向 $(\xi_t,\xi_Y)$ 满足 $\xi_t<-C|\xi_Y|$ 做正侧差商插值，有限个方向极化给所有所需导数。$z_t$ 及图 Lipschitz 界可先放在 $[1/2,2]$ 和固定大常数内，故这些方向统一可取。Young 配对的指数和均大于 1。该证明是 R6-I (47) 在移动帽上的版本。

对 (31) 作至三阶普通 $t,Y$ 导，沿同一路径解。若求 $j$ 次角导，线性阻尼为 $\beta(j+1)$，其他线性膨胀没有残留。右端是 $O(P\delta)$ 的低阶多项式，及 (32) 中的导数乘 $p$ 至三阶的多项式，亦包括输运交换子。用沿路 $C^{1/2}_\rho$ 界先设为 1，(32) 配 Young 使其积分为 $Ps^{.75}$ 的 $C^{1/2}_\rho$ 量。阻尼卷积对原函数用分部，保留上确界再由方程恢复 Hölder 界，只损失 $P$ 固定次幂。故低阶预设改进。$z_t$ 的输运由 (3) 求短导，只含 $T_t,b_t$ 与 $p$ 低阶，同理保持接近 1，$z-t$ 由特征直接给出。因而 §2.1 所需的 $p$ 至二阶普通导和 $z$ 一级导成立；不再声称 $kp$ 点态有界。实际在引理 1 只以 $R_i$ 组合出现，$R_i$ 仍有 $P\delta$ 点态界。对 $p$ 本身的 $w$ 导只需较弱事实，由 (31) 它是 $P\varphi$ 有界场与这一类场的一次角散度之和。

### 7.2 新的粗交换子

$k$ 交换中凡只有一导落在 $T$ 上的项已按 $R_i$ 和 $T_t$ 处理。其余 (6) 长方程仅增加
\[
                     (\partial_Y^i\chi_0)\,f_\alpha,
                       \qquad 1\le i\le m .                       \tag{33}
\]
用多重指标的分量求和记法。$F_\chi$ 表 $f$ 的 $\chi_0$ 系数。由 Leibniz，有两类：一类为 $l-i$ 阶冻结收缩作用于 $F_\chi$；另一类来自 $T\partial_tu$，为 $l-i$ 阶冻结收缩作用于 $N_1\partial_tu$，其中 $i=1$ 时要**扣除**所有剩余导数均作用在 $\partial_tu$ 的一项，这项已进入引理 1。$\chi_0$ 与 $t$ 无关，故拿掉的 $i$ 个因子只能是角收缩。$F_\chi$ 的独立源有 $Ps$，最高线性项系数及其固定低阶导为 $Ps^{.75}$，$N_1$ 本身同样小。这里的 $N_1$ 由短积分生成，$N_1$ 的全部普通 $m$ 阶按 (8) 处理，**不需**控制 $u_m$。

置 $\mathcal U=u_{m-1}$。将 (33) 的 $f_\alpha$ 分解为
\[
                        f_\alpha=C_\alpha\mathcal U+f_\alpha^o .
                                                                    \tag{34}
\]
$C_\alpha$ 为低阶量，$C^1_{t,Y}$ 界为 $Ps^{.75}$。$\mathcal U$ 只在下列情形可出现。
* $i=1,l=m$ 时，$F_\chi$ 中一个未积分 $u$ 收到了其余全部导数，且不剩角收缩。
* 在漂移中，$i=2,l=m$ 且均为短导落在 $\partial_tu$；或 $i=1,l=m$，仅一导在 $N_1$ 上，余下均为短导在 $\partial_tu$ 上。

若尚留角收缩，则一阶普通导的最高部分仍有角收缩，无需拆出纯短量。其余的 $G,\mu$ 及短积分的 $m$ 阶已在 (8)。由此
\[
 \|f_\alpha\|+\|f_\alpha^o\|_{H^1_{t,Y}L^2_w}
                            \le P(s+s^{.75}R_1).                 \tag{35}
\]
$p$ 的一阶导只乘普通 $u_{[m-1]}$。按 (13)，$\mathcal U$ 虽无普通一阶导预算，却有
\[
        \|X\mathcal U\|+
      \|(\partial_w)_{z,Y}\mathcal U\|_{L^1_wL^2_{t,Y}}
                                           \le P R_1.            \tag{36}
\]
(13) 完全没有角导作用到 $\chi_0$ 上，故这一步独立。


### 7.3 角块与普通低频替代

固定角盘内作二进分解，先在稍大的盘作截止。对块号 $k_1$ 有
\[
 \|\partial_Y^i\chi_{0,k_1}\|_{L^2_wL^\infty_Y}
                    \le P2^{ik_1},\quad
 \|\partial_Y^iY_{\chi,k_1}\|_\infty
                    \le P_L2^{-L k_1}.
\]
$\mathcal L$ 与角块、截止交换打在 $Y_\chi$ 上可用同一后式，取足够多纯角阶。定 $2^{k_*}\asymp s^{-1/(200(m+1))}$。低频由 (35) 和 $w$ 上两 $L^2$，代价 $Ps^{-.01}(s+s^{.75}R_1)$。高频令 $h_1=2^{-(m+4)k_1}$。所需近似是
\[
 \begin{split}
 f_{\alpha,k_1}&=C_{\alpha,k_1}\mathcal U+F^o_{\alpha,k_1},\\
 \|f_\alpha-f_{\alpha,k_1}\|&\le P h_1(s+s^{.75}R_1),\\
 \sup_w\|F^o_{\alpha,k_1}\|_{2,w}
   +\|\partial_{t,Y} F^o_{\alpha,k_1}\|
   +\|\partial_w F^o_{\alpha,k_1}\|_{L^1_wL^2_{t,Y}}
                                   &\le P2^{C_m k_1}R_1.         \tag{37}
 \end{split}
\]
$C_{\alpha,k_1}$ 及其一阶 $t,Y$ 导可用 $Ps^{.75}$，$w$ 导的 $L^1_wL^\infty$ 至多 $P2^{C_m k_1}$。$\partial_w$ 在 (37) 指固定仿射变量。强调 $C_m$ 只依赖固定能量阶数，不含 $d$。

具体构造如下。在截面 $(t,Y)$ 用时间内移 $[h_1,2h_1]$、角移不超过 $c h_1$ 的光滑核 $S$，$c$ 小于上图斜率倒数的固定比例。到 $t<0$ 时，$u,G,\mu,N_1,F_\chi$ 等用底边的 Taylor 多项式延拓到所需有限阶，$p$ 延零，$p|_{t=0}=0$；这些只在固定小区间需要。底面 jets 可先适当增阶，$w$ 导只用于底面 $u,G,\mu$ 等未求角导的 jets，因 $a_0$ 不在 $N_1,F_\chi$ 中，此界由 (1) 及其短导直接有 $P\varphi$。对 $p$ 和 $C_\alpha$ 等只需 Lipschitz 延拓；$C_\alpha$ 中的 $X_iN_1$ 由相应底面延拓计算。沿 $w$ 求一次导时，$X_iN_1$ 可把 $\partial_i$ 留给核，$p_w$ 的一次角散度同理，系数的一次角导有界。因此取 $C_{\alpha,k_1}=S C_\alpha$ 具备上界，差为 $O(Ps^{.75}h_1)$。

对 $f^o_\alpha$ 先作 $S$ 平滑，(35) 给所需 $L^2$ 误差。为使平滑内的高导能全部移给核，还须作以下**内替换**。
1. 冻结的系数 $p$ 先替为 $S p$，它在所有冻结表达式中是未求导的系数。把扣去的 $C_\alpha\mathcal U$ 中的 $C_\alpha$ 也换成 $S C_\alpha$。误差由 Lipschitz 界和 (35) 的逐项版本、(7) 给出。这里在普通导数表达式中先把 $i=1$ 的漂移首项抵消，再替换 $p$，所以不会出现普通 $m$ 阶 $u$ 乘小误差。
2. $i=1$ 的漂移差项中，令 $D^\ell$ 为任一剩余普通导数多重指标，$\ell=l-1$。要处理的是
\[
              D^\ell(N_1 u_t)-N_1 D^\ell u_t .
\]
将其中的 $N_1$ 两处**同时**替成 $S N_1$。展开差的 Leibniz，至少一次导落在 $N_1-S N_1$。它至 $m-1$ 阶的 $L^2$ 误差由普通 $N_1$ 的 $m$ 阶给出 $P h_1 R_1$，低阶上确界误差 $P h_1s^{.75}$。若前者高阶，余下 $u$ 是低阶小量；否则直接乘 $u_{[m-1]}$。故代价仍在 (37) 内。
3. 现在把外层 $S$ 中的普通高导分部给核和已平滑系数。第一类整体系数 $F_\chi$ 与 $i\ge2$ 的整项 $N_1 u_t$ 不必拆，分部后只需各自的零阶和一次 $w$ 导。第二项中的 $D^\ell u_t$ 也可全部打到核和 $S N_1$ 上，扣去的纯短项同样。所有核代价为固定次幂 $2^{C_m k_1}$。因此无需把任何 $m-1$ 阶 $u$ 的 $w$ 导当成已控。未求角导的 $u_w,u_{tw},G_w,\mu_w$ 在固定 $t,Y$ 下有 $P\varphi$ 的低阶界，取小量时以 $L^1_wL^2$ 计直接由 (8)、(13) 的低阶方程给 $P R_1$。例如把 $\partial_w u$ 单列，右侧多一 $\beta Y\partial_Y u$，该项由普通一阶的体积界支付；$T u_t$ 用两 $L^2_w$。于是 (37) 成立。用两次核的点始终向域内移动，固定角盘预留余量够用。此处的 $w$ 导也只在光滑已有部分开域内部求，不对指示函数分部。

### 7.4 同时改正两条主方程

把 (33) 的高频部分设置
\[
          R_\alpha=\sum_{k_1>k_*}
                 \partial_Y^i Y_{\chi,k_1}\, f_{\alpha,k_1},
\]
各类相加。由 (36)、(37)，取 $L$ 足够大，任意预定的**固定** $b_0$（如 4）都有
\[
 \begin{split}
 \sup_w\|R_\alpha\|_{2,w}+\|X R_\alpha\|
      &\le Ps^{b_0}R_1,\\
 \left\|(\partial_w)_{z,Y}R_\alpha-
             \sum_{k_1>k_*}\partial_Y^i\chi_{0,k_1} f_\alpha
       \right\|_{L^1_w L^2_{t,Y}}
        &\le Ps^{b_0}R_1+P s^{-.01}(s+s^{.75}R_1).              \tag{38}
 \end{split}
\]
在第二式，原函数沿固定 $Y$ 求导会多 $\beta Y\partial_Y$ 和块交换，均用它的高纯角界。$(\partial_w)_{z,Y}-(\partial_w)_{t,Y}$ 是 $\partial_t$ 的 $O(P\varphi)$ 倍，击中 $F^o$ 用 (37)；击中 $\mathcal U$ 保持整个光学导数用 (36)。逼近误差用 $2^{ik_1} h_1$ 可和。这里**不要求 $\partial_t R_\alpha$ 的界**。

同时作
\[
        \widehat U_\alpha=U_\alpha-R_\alpha,\qquad
        \widehat B_\alpha=\mathcal B_\alpha+D(p)R_\alpha .
\]
在短方程，额外量为
\[
      \partial_t(D(p)R_\alpha)+D^i\partial_iR_\alpha
         =D(p)_t R_\alpha+D^i X_iR_\alpha .
\]
在长方程，额外量为 $-(k+j/2)R_\alpha-\delta P^i\partial_i(D(p)R_\alpha)$。由 (2)、(3) 恒等于
\[
 -(\partial_w)_{z,Y}R_\alpha
    -(Y/2+b)^i X_i R_\alpha-\delta P^i D(p)X_iR_\alpha
     -\tfrac j2 R_\alpha-\delta P^i(\partial_i D(p))R_\alpha .
\]
故所有未控 $\partial_t R_\alpha$ 消失，正好可用 (38) 消去 (33)。$X,M$ 的估计先在未修正变量作，短约束本来无 (33)。角分部和通量用修正变量，短向 $V$ 的积分估计不变。初边修正来自原函数起点为零，底边 $\widehat B$ 的修正因 $p=0$ 消掉。范数之差由 (38) 支付，(12) 右边只将 $sE$ 改为 $s^{.99}E$，可得 $E+E_0\le Ps^{.99}$，仍改进预设。


### 7.5 差和观察

差方程重取 $n=40$。各底边差 jets 为零。参考场及另一份已构造解都有 $n+10$ 阶纯导界，可把 (33) 看作线性作用在差变量上的算子，系数由两解决定。对 $N_1,\ F_\chi$ 的差先作短积分变分，因此零阶、任一所需低阶的 $\partial_t$ 差及它们的未加角导 $w$ 导有体积或 $L^1_wL^2$ 界 $P R_\Delta$，其中 $R_\Delta=E_\Delta+(E_0)_\Delta$。例如 $\partial_w\Delta u$ 用 (1) 的未交换差，$\mathcal L-\partial_w$ 只花一角阶，$\delta\partial\Delta A$ 在 (8) 内；$\partial_w\Delta u_t$ 再多一短导。全部纯短差在固定层的 $L^2$ 由 $(E_0)_\Delta$ 控制，故未加角导的 $N_1,F_\chi$ 差也在这一上确界内。

在 (34) 只抽新系数乘 $\Delta\mathcal U$，其余如 $\Delta C_\alpha$ 乘旧 $\mathcal U$ 由参考场高一阶支付。漂移差中的 $N_{1,\rm new}\partial_t\Delta u$ 照 (37) 的同一交换子处理，$N_1$ 差乘已知旧短导的整项无首项扣除，直接按整体系数处理。$S$ 平滑后为估真差线性界，凡含未加角导差量的因子均保留其 $L^2$ 界，核移导时也如此，至多损失 $2^{C_n k_1}$。因此 (35) 及 (37) 的误差行只花 $Ps^{.75}R_\Delta$，(38) 中的独立项 $s$ 消失，右侧所有 $R_1$ 均换为 $R_\Delta$。高频修正无需取小于初始信号的绝对数，这正是保持 $N$ 与 $d$ 无关的关键。于是 (15) 仍成立。绝对界为 $Ps^{.99}$ 时，(16) 可先用 $O(Ps^{.9}\epsilon)$，已足。观察按 R7-I §7.4–5 的光学图，或直接用 (3) 逆图，$p$ 的纯导已由 (31) 解决。由此固定有限阶可只要求 (30)。

## 8. 再从零阶角上确界降为逐初线平方界

以下保留 §7 的 $\beta=1/2$，$W,P$ 允许次幂小增长。把 (30) 的第二项换为
\[
 \sup_{w,|Y|\le3.8}
       \int_0^w|\chi_0(\rho,e^{(\rho-w)/2}Y)|^2d\rho\le P.       \tag{39}
\]
这是 R7-I (25) 的量词。三处必须修改：光学低阶不能直接用 (32) 的共同时间；纯短 $E_0$ 需要沿固定光学数值控制；修正项的高频和权需重新配对。

### 8.1 不在移动真实角路径上求 Young 积分

先设 $t=\Phi(w,r_1,Y)$，$r_1$ 为临时参数，解
\[
       \mathcal L\Phi=-T(w,\Phi,Y),\qquad
       \Phi(0,r_1,Y)=r_1,\qquad
       F=c_0-r_1-|Y|^2/4-\eta w .
\]
以此 $F$ 跟踪发展，先设 $\Phi$ 对 $r_1$ 斜率近 1 且角梯度有界。于是 $F_t<0$，$kF=-\eta-|Y|^2/4+O(P\delta)$，在侧边严格出流。任一前缀末端 $w_1$，用固定原角标 $y=y_*+R(w_1)Y$，在整个固定域
\[
              r_1\ge0,\qquad r_1+|Y|^2/4<c_0-\eta w_1
\]
上从初点解至 $w_1$。早层面积更大，域不缺边。$N_1(w,\Phi,Y)$ 的 $H^j_{r_1,Y}$ 界是 $Ps^{.75}$ 乘 $1+\|\Phi-r_1\|_{H^j}$，$j$ 可取 12，$V_1$ 对应无小因子。全导 $\mathcal L$ 的零阶逐线 $L^2_w$ 界为 $Ps^{.75}$（仅用于 $N_1$），由 (1) 直接得。用 R5-I (1) 于 $N_1\partial_w Y_\chi$，其余直接积分，设上述差的 $H^j$ 界为 1 即可改进到 $Ps^{.75}$。截抛物体在顶底交棱有固定横截角，可用固定有限个光滑图拉到正交象限，在各坐标上依次作有限阶线性反射延拓。该延拓在每个空间点只取有限个固定点值，保持逐线时间导平方界，常数对 $w_1$ 统一。所有积分估计均在同一末端域作，未将不同角宽上的 $H^j$ 范数直接比较。得到 $\|\Phi-r_1\|_{C^7}\le Ps^{.75}$。

然后在 $(w,r_1,Y)$ 中求 (3) 的 $z$。写 $z=\widetilde z(w,r_1,Y)$，则
\[
 \mathcal L\widetilde z+b^i(\widetilde z_i-
               \Phi_i\widetilde z_{r_1}/\Phi_{r_1})
   =\frac{\delta\Phi_{r_1}}{2\widetilde z_{r_1}}
       \big|\nabla_Y\widetilde z-
                     \widetilde z_{r_1}\nabla_Y\Phi/\Phi_{r_1}\big|^2 .
\]
除 $Y/2$ 外的系数及各所需纯导均带 $P\delta$，无尖峰。主特征 $r_1$ 向和超出 $Y/2$ 的角速度都是 $P\delta$，底面切向，侧面严格出流。按 §2.1 逐阶求得 $\widetilde z-r_1$ 的 $C^4$ 界 $Ps$，$p$ 的低阶界恢复。固定 $z,Y$ 时 $\partial_w r_1=O(Ps^{.75})$，因为 $\mathcal L\widetilde z$ 小且 $\partial_Y\widetilde z$ 小。所以 $(z,Y)$ 截面向过去仍不减，(13) 可在整个前缀使用。此作法也可替代 §7.1 的 (32)。


### 8.2 纯短项沿固定 $(z,Y)$ 作上确界

以 $E_{\rm ray}$ 表沿 $\mathcal L$ 的 $|\chi_0|^2$ 原函数。由 R7-I (26)，
\[
 \sup |E_{\rm ray}|+\|\partial_Y E_{\rm ray}\|_{L^2_wL^\infty_Y}
      \le P,\qquad
 \sup_{|Y|\le3}\int_0^W |\chi_0(w,Y)|^2dw\le P .                \tag{40}
\]
第二式是这一次**随角收缩的固定 $Y$**，由
$\partial_w E_{\rm ray}=|\chi_0|^2-Y\partial_Y E_{\rm ray}/2$ 得到。令 $e=1+|\chi_0|$。以
\[
 E_0=\sum_{l<m}\left\|\sup_{w:(z,Y)\text{ 在域内}}
                |u_l(w,t(w,z,Y),Y)|\right\|_{L^2_{z,Y}}
\]
替代 (7) 的纯短量。故 $\|e u_l\|\le P E_0$。重作 (13)，其第二行中所有粗项都是 $e$ 乘低量或纯短量；原因是未交换角导，$\mathcal L$ 的 $Y/2$ 只在首项，$T\partial_t$ 交换仅产生短导，$f$ 的粗系数不含角导的未知。短积分经 $z$ 换元后，逐 $Y$ 的 $\sup_w$ 可放入 $[0,z]$ 积分；$e$ 与短参数无关。因此粗项的 $L^2_{w,z,Y}$ 界为 $P(s+s^{.75}E_0)$，规则项由 (8) 支付。用固定 $(z,Y)$ 的时间积分和 Cauchy 再取 $L^2_{z,Y}$，仍有
\[
          E_0\le P(s+E+\sqrt s R_1),\quad
      \|(\partial_w)_{z,Y}\mathcal U\|\le P R_1 .                \tag{41}
\]
对差方程，粗项中额外的 $\Delta T\,\partial_t u_{\rm old}$ 也只用纯短差和参考场的纯短导。$e$ 不取角上确界。

### 8.3 加入通量权，重新核对修正

在 $E^2$ 中加入
$s^{.1}\int F|\chi_0|^2\sum |U_\alpha|^2$，用 $\Lambda=1-s^{.1}E_{\rm ray}$ 乘 (6) 两个配对。则 $-\mathcal L\Lambda=s^{.1}|\chi_0|^2$，其余角导的代价由 (40) 和末边上确界支付。特别，任一普通 $l\le m-1$ 阶 $u$ 的 $\sqrt F e$ 加权体积界至多 $P(s^{-.05}E+E_0)$，最高切向收缩同样成立。$G_1,\mu$ 的 (8) 第一行乘 $\sqrt F e$ 后也成立，右侧的 $E$ 换为 $s^{-.05}E$，因最高纯短积分在 $t$ 分部时的端值是 (41) 的纯短量，且 $F$ 递减。所有低阶以点态预设和底边已知纯导处理；没有用加权 Moser 插值。因此 $S$ 未求角导的粗系数项，与 $\sqrt F U_\alpha$ 配对需要的 $\sqrt F$ 体积界至多 $P(s+s^{.70}(E+E_0))$。散度和漂移的 $O(Ps^{.75}e)$ 体项也直接由该正项支付。

对 (33)–(38)，块估计现在是
$\|\partial_Y^i\chi_{0,k_1}\|_{L^2_wL^\infty_Y}\le P2^{(i+1)k_1}$，
因 (40) 的全体积界，选择 $k_*$ 不变。$f^o$ 的无权一阶界与 (35) 不变。说明 (37)、(38) 的时间导数及尖峰权。所有平滑后的系数在一次 $w$ 导时，最多出现一个 $e$ 及少量角散度，低阶导移给核，代价 $P2^{C_m k_1}$，由 $\|e\|_{L^2_{w,Y}}\le P$。若是差变量的 $\partial_w$ 项，则 $e$ 所乘纯短差用 (41)；$e$ 乘没有另作角导的 $u_w$ 展开时只在原来的公式中出现一次，不需要 $e^2$ 的平方积分。对 $F^o_{\alpha,k_1}$ 的一阶 $t,Y$ 导还可用 $\sup_{w,t,Y}$ 界 $P2^{C_m k_1}R_1$：把高导全部放在核上，留下 $u,u_t$ 等纯短量的截面 $L^2$ 和已知低系数即可。若出现 $u_{tw}$，用未交换差式的短导，含 $e$ 仍只乘纯短量。因此固定光学数值求 $w$ 导带来的 $T\partial_t F^o$ 代价在 $L^1_w L^2_{t,Y}$ 仍够用。$C_{\alpha,k_1}\mathcal U$ 项以 (41) 控制其 $e$ 加权体积和光学导数。于是 (38) 另有 $\|\sqrt F eR_\alpha\|\le P s^{b_0}R_1$。底边 $\widehat B$ 不变，$\Lambda$ 的角交换也只用 (40)，故 §7.4 的校正和 §§2–3 的通量全成立。差的同一论证中仍无独立源。

观察者最后使用 R7-I (26)、§7.5 沿真实路径的平方原函数，不以 (40) 的固定 $Y$ 替代它。综上，**R7-I (25) 的收缩角帽版本，只须某个绝对有限阶 $N$，不再随 $X$ 邻域阶数增长**。$N$ 的具体大数可由 (37) 追踪，只须使 $2^{C_m k_1}2^{-L k_1}$ 在 $k_1>k_*$ 的总和小于 $s^4$；$m=100,n=40$，所有阶数均在取 $d$ 之前选定。R7-I §8.1 的固定 $\nu$ 扩展仍可用，因本节未以光学倾斜高阶为公开输入。这一结论的 $N$ 很大；它不等于从基本弱出口的半阶迹直接获得整张角帽。


## 9. 等号频率定理也可取临界角宽

09:50 UTC。§5 中 $\beta<1/2$ 是为使 $\delta=sh/R^2$ 随 $w$ 可积。若原帽恰为 $\beta=1/2$，可先拓宽**特征资料**再按真实的出流边切回。这里绝不假定拓宽后的积分面在原物理几何中没有割迹。

**推论 5。** 定理 3、4 在 (18) 恰取 $\beta=1/2$ 时仍成立，(19) 的衰减和混合角界照旧。以下构造只用固定数量导数。保护圈的常数可随 (19) 的常数定。

### 9.1 扩大初面

记 $R=r e^{-w/2}$，选小 $\epsilon_2>0$ 使 $\epsilon_2<1/8,\ 4(N+3)\epsilon_2<b_*$。取
\[
        \widetilde R=\tilde r e^{-(1/2-\epsilon_2)w},\qquad
       \widetilde Y=(y-y_*)/\widetilde R .
\]
令 $\tilde r/r$ 足够小，使 $|\widetilde Y|\le4$ 在 $w\le w_0$ 全部位于 $|Y|<2$；$w_0$ 为稍后统一选取的大常数。此处两种角标均指同一原 $y$ 的矩阵分量和归一化偏移，不改变初面仿射标定。以 $F_0=\log(J_0^{-1}G_0)$ 为无迹对称矩阵（局部固定角坐标面积）。沿固定原角标在拓宽的域内规定
\[
   (\partial_w)_y F_{\rm ext}
       =\zeta(Y)\,(\partial_w)_y F_0,\qquad
          F_{\rm ext}(0,y)=F_0(0,y)
\]
其中 $\zeta=1$ 于 $|Y|\le3$，支于 $|Y|<3.8$，外部取零。对 $|\widetilde Y|\le4$ 直接有
\[
  \|(\partial_w)_y F_{\rm ext}\|_{C^N_{\widetilde Y}}
               \le C'e^{N\epsilon_2 w}\psi(w).
\]
沿更早处 $\widetilde Y$ 只缩小，因此 $F_{\rm ext}$ 纯角界统一。令 $S_{\rm ext}=\exp F_{\rm ext}$，$\sigma_{\rm ext}=\frac12 S_{\rm ext}^{-1}(\partial_w)_y S_{\rm ext}$。它有同一衰减界。解
\[
  (\partial_w)_y\theta_{\rm ext}
       =-\theta_{\rm ext}-\theta_{\rm ext}^2/2-|\sigma_{\rm ext}|^2,
   \qquad (\partial_w)_y\log J_{\rm ext}=\theta_{\rm ext}
\]
初值为原数据。则 $G_{\rm ext}=J_{\rm ext}S_{\rm ext}$ 给真空特征初始自由数据及其仿射约束。$|Y|\le3$ 的所有点自始留在未切区，故与原数据完全相同。$w\le w_0$ 也是如此。

核实延拓无退化。原面上 $\theta_0(w)=e^{-w}\theta_0(0)-\int_0^w e^{\rho-w}|\chi_0(\rho)|^2d\rho$，由 (19) 有指数小的界。取 $w_0$ 大使当时 $\theta_{\rm ext}$ 统一小，且从该时刻以后 $|\sigma_{\rm ext}|^2$ 的固定正指数权积分也充分小。积分因子或连续性给 $|\theta_{\rm ext}|<1/2$，此后按 $1+\theta_{\rm ext}/2\ge3/4$ 得指数衰减。纯角导归纳，线性系数 $1+\theta_{\rm ext}$ 外再有 $j(1/2-\epsilon_2)$ 正项，源为较低导数之积和 $\partial_{\widetilde Y}^j|\sigma_{\rm ext}|^2$，故各阶也有某统一正指数的衰减，$J_{\rm ext}^{\pm}$ 同阶有界。这样拓宽后的资料满足 (19) 的某组新常数和正指数。$W<w_0$ 时无需延拓，直接取较小帽即可。

### 9.2 只在原帽内作物理识别

在拓宽的抽象特征资料上作 §5.2，仅此处暂不与 MGHD 识别。取 $R_c=r_c e^{-w/2}$，$0<r_c\ll\tilde r$ 固定，$Y_c=(y-y_*)/R_c$。在两份光学图上分别取
\[
 F_c=1.45-z-|Y_c|^2/4-\int_0^w\eta .
\]
该域在原帽与拓宽后两解构造域中，底面全是真实资料。为核实它的侧面严格出流，记 $V=|Y_c|^2/4+\int_0^w\eta$。$d z$ 为零法，$V_t=0$，故
\[
 q\,g^{-1}(d F_c,d F_c)
   ={q\over R_c^2}|\partial_{Y_c}V|^2-
           2 z_t (k+\tilde\delta\,\tilde p^\sharp
                                  \partial_{\widetilde Y}) V .
\]
$q/R_c^2=C's$，$\tilde\delta=O(s e^{-2\epsilon_2 w})$。末项的输运作用到 $V$ 等于
$\eta+|Y_c|^2/4+O(C' s e^{-\epsilon_2 w}|Y_c|)$，
因为额外角速度从 $\widetilde Y$ 到 $Y_c$ 只损一次 $e^{\epsilon_2 w}$。取 $\eta$ 的指数小于 $2\epsilon_2$，再取 $s$ 足够小，整体严格为负，$F_{c,t}<0$。故无任何从人工加宽部分进入的过去特征。按 R7-I §3.2 只对该域的核心作真实配接。入口后测量线在原帽中 $|Y_c|\lesssim s/(\omega R_{c,*})=O(\sqrt{T_0/\omega})=o(1)$，$t_0\le1.1$ 有固定余量。所有误差用拓宽后内片取得的 $\tilde\beta<1/2$ 界，而非回到 $R_c$ 重新估。这样 (22) 的正幂保持，等号频率和逐环定理均有效。

此步骤真正需要的是沿原面有能够吸收角重标小指数的高阶弱衰减。若只给逐线有限平方量和有限阶纯角有界，截断并不能凭空得到衰减。


## 10. 等号频率的纯角版本。径向只看短段上的面积损失

10:01 UTC。这里把 §§5–6 同 §§7–8 的固定阶修正结合。保持 $0\le\beta<1/2$，先取固定 $\beta$，或 $\beta$ 在 $(0,1/2)$ 的闭子区间内，亦可单独取 0。保持 (19) 的高度、余量、频率、入口条件，但把第一行换成
\[
 \begin{split}
 &\sup_w\|G_0^{\pm}(w)\|_{C^N_Y}\le C,\\
 &\sup_{w,|Y|\le3.8}
   \int_{(w-2)_+}^{w}
   |\chi_0(\rho,e^{\beta(\rho-w)}Y)|^2\,d\rho
                                        \le C e^{-b_* w}.
 \end{split}                                                     \tag{42}
\]
$N$ 仍是绝对固定阶，不依赖 $b_*$。结论为定理 3 与 4 均成立。以下把几处需要一致常数的改动单列，特别避开 $W$ 任意大的代价。

### 10.1 用纯角和逐线面积极限检验 (42)

沿原角标，$\theta_0=(\log J_0)'$，$\theta_0'=-\theta_0-|\chi_0|^2$。对于 AF 入向凸球 $\theta_0\le0$。若对所需帽每一点，在原射线上还保留 $w$ 向固定小正长度 $a$ 的真实规则段，且
\[
    0\le\log J_0(w)-\log J_0(w+a)\le C e^{-b_*w}                 \tag{43}
\]
（均沿该射线），则
$-\theta_0(w)\le Ce^{-b_*w}/(1-e^{-a})$。积分 Raychaudhuri 即给 (42)，角内核可略缩以留出角侧余量。本检验不需 $J_0$ 的任何混合导。若允许改变 $H$，原段末端余长至少 $c/(T_{\rm AF}\omega)$ 时也可将新的 $H$ 放在入口与原终端之间、距入口仍有该数量级，保证所用核心的固定 $w$ 余长。此时必须在**新**重标角域检验纯角条件和 (43)。只知面积有正下界不能自动得到 (43)。

### 10.2 一致的原函数控制

取整数层 $I_j=[j,j+1]\cap[0,W]$，略扩大两侧的目标盘。在每一层的相邻有限宽段内有
\[
 \int_{I_j\times\{|Y|\le3.6\}}|\chi_0|^2\le C'e^{-b_*j},\qquad
            \sup_{I_j}|\theta_0|\le C'e^{-b_1j}
\]
对某 $b_1>0$，分别由固定原角标换元和 $\theta_0$ 的积分公式。若角边在向前平移后越界，将单位段切成有统一固定小长度的有限段，只向过去取 (42)；整个盘的积分也可先按原角标分层，在每条线的截止处用 (42)。非常靠近 $w=0$ 的层常数不妨放大。

取光滑单位层分解 $\sum_j\zeta_j(w)=1$，固定支宽，求
\[
       \mathcal L Y_j=\zeta_j\chi_0,\qquad
             \mathcal L E_j=\zeta_j|\chi_0|^2
\]
从该层的前沿零初值起，在邻近层内计算。则在缩小固定盘上
\[
 \|Y_j\|_{C^L_Y}\le C_L e^{-b_2 j},\quad
 \|E_j\|_\infty+
   \|\partial_Y E_j\|_{L^2_w L^\infty_Y(I_j\text{ 及近邻})}
             \le C_L e^{-b_2j},\qquad
    \sup_{|Y|\le3}\int_{I_j}|\chi_0(w,Y)|^2dw\le C_L e^{-b_2j}.  \tag{44}
\]
这里及后文正指数可缩小固定次。第一式用 R5-I (1) 和 $\zeta_j$ 分部先得 $2L+4$ 阶有界，零阶由 (42) 衰减，再插值。第二式的梯度需避免在某个固定层端上求 $\nabla\theta_0$。将
$\zeta_j|\chi_0|^2=-\mathcal L(\zeta_j\theta_0)+(\zeta_j'-\zeta_j)\theta_0$
直接积分，$\theta_0$ 的角梯度 $L^2_w L^\infty_Y$ 有指数衰减。证明如 R7-I (26)，对角截止后的 $\int|\partial_Y^i\theta_0|^2$ 一边分部到另一边，利用 $\theta_0=\mathcal L\log J_0$ 作长分部，所有时刻端项只含未求角导的小 $\theta_0$ 和已知纯角阶，体项只用 $\theta_0,|\chi_0|^2$ 的指数小 $L^1$。$i\le4$ 即够。第三式由 $\mathcal L E_j$ 的固定 $Y$ 版本，对相邻支集求和。全局 $E_{\rm ray}$ 有一致上界，$\partial_Y E_{\rm ray}$ 在任一单位层的 $L^2_w L^\infty_Y$ 一致有界，因各已过去的层只在纯输运且角微分有 $e^{-\beta\Delta w}$ 因子。上述证明在终层 $W$ 落在单位层中间时仍成立。

初边的 $e_0,a_0,\mu_0$ 和各 $t$ jets 用同一单位层积分。凡含 $\chi_0$ 的一次项，用 (44) 与 R5-I (1)、(2) 给每层的指数小量，规则项自带 $\delta$。对于 $e_0$ 用二维旋转角，$a_0$ 解带密度的线性积分，角标缩小从不放大。$u$ 的 $t$ jets 在 $t=0$ 逐级解，最高同级自项在 (6) 中为零，因为 $b=T=T_t=0$、$\Xi=0,\theta=\theta_0$，$\mu$ 的正次短导只需更低阶。故只需逐级对低阶乘子用一次原函数控制，不累乘每层的常数。这样底面 jets 仍有统一的 $C'$ 或 $C's$ 界。


### 10.3 通量和校正权的统一

以下取 $\lambda_*>0$ 充分小，特别 $\lambda_*<\min(\gamma,b_2,1)/200$，$\beta>0$ 时还取 $\lambda_*<\beta/20$。$\eta$ 仍如 §5.2。§8.1 的 $r_1,\Phi$ 改为
$F=c_0-r_1-|Y|^2/4-\int_0^w\eta$。在固定末端截面，求 $\Phi$ 时分单位段积分。$N_1\chi_0$ 部分用 (44) 的原函数配 R5-I (1)，给 $C's^{.75} e^{-b_2 j}$（必要时先缩小 $b_2$）；$V_1$ 部分给 $C'\delta(j)$。故与 §8.1 相同的低阶预设可统一闭合。$\widetilde z-r_1$ 的特征系数均带 $\delta$，沿特征有
\[
   |\partial_Y\widetilde z(w)|\le
            C'\int_0^w e^{-\beta(w-u)} \delta(u)\,du .
\]
这是先对 $\partial_Y\widetilde z$ 求输运，所有非线性系数在低阶预设下为 $C'\delta$。所以 $\beta|\partial_Y\widetilde z|\le C's e^{-2\lambda_*w}$，对 $\beta=0$ 左边恰为零。固定 $z,Y$ 时 $r_1$ 的 $w$ 导仍比 $\eta$ 小，截面单调性保持。

加权 $E$ 如 §5.2，另加 §8.3 的尖峰项。将 (41) 的纯短量取 $\sup_w e^{-\lambda_*w}|u_l|$ 再取 $L^2_{z,Y}$。因 (44)，各层内 $\||\chi_0|u_l\|$ 至多 $C'e^{-b_2j/2+\lambda_*j}E_0$。因此 (13) 的粗项在每层的体积界至多 $C'e^{-b_2j/2}(s+s^{.75}e^{\lambda_*j}E_0)$，可和且不需 $W$ 幂；首项仍按 §5.2 计。全局 $\Lambda$ 的角交换只需单位层的一致界，因 $\sqrt{\delta/\eta}$ 或 $\delta$ 皆可和。$\sqrt F|\chi_0|$ 乘全部最高切向收缩的积分由权的正项支付，乘纯短量则由 (44) 支付，所以 §8.3 对粗项的无角导处理照旧，体积中不用把 $1$ 加到 $|\chi_0|$ 上。

给出高频校正的时间求和细节。在层 $j$ 的固定邻域内作 §§7.2–7.4，用 $Y_j$ 的角块。原函数可在 $\zeta_j$ 支后宽 1 的区间内用第二个光滑截断归零，多出截断导乘 $Y_j$，按 (44) 同样指数小。块号 $k_1$ 仍按 §7.3 固定，低块 $L^2_wL^\infty_Y$ 现在有 $C'2^{(i+1)k_1}e^{-b_2j/2}$，高块原函数有 $C'_L2^{-L k_1} e^{-b_2j}$。在 (35)–(38) 的该层局部版本中，可把所有 $R_1$ 放大为 $C'e^{2\lambda_*j} R_1$。理由是未加权的切向 $U$ 只损 $e^{\lambda_* j/2}$，纯短上确界损 $e^{\lambda_*j}$；($33$)–($37$) 的被平滑系数不含 $A$，一次 $w$ 导需要 $A$ 时均带 $\delta$。因此不会付 $e^{\gamma j/2}$。具体在 (13) 的 $\delta P^i X_i A_l$ 只花 $\sqrt\delta E$，$T,\chi$ 的规则部分同理。核移导后未平滑的未知只保留一份纯短量或低阶差。对各层与块求和仍得 (38)，修正的小误差即使按 $L^1_wL^2$ 直接求和也可支付。$k$ 在固定 $z,Y$ 以外的 $Y/2$ 改为 $\beta Y$，$j/2$ 正项改为角导个数乘 $\beta$。其余符号相消照旧。

由此 (14) 变为 $E+E_0\le C's^{.99}$；(15) 右侧的初边幅度仍可取 $C'\epsilon$，因差校正没有独立源。所有小量的正指数均与 $d$ 无关，$s$ 一次选足够小即可。逐层的 (21) 右侧相应为 $C's^{.99}e^{\lambda_* w}$ 或 $C'\epsilon e^{\lambda_* w}$。以上只用 $u$ 的低阶统一预设，以下补其恢复。

### 10.4 低阶恢复不对 $\chi_0$ 求角导

现在不能对 $ku$ 直接求角导。重新用 §8.1 的固定目标域，在 $(w,r_1,Y)$ 上解 $\mathcal L\Phi=-T$，并记 $\widetilde u=u(w,\Phi,Y)$。目标域由 $w_1$ 最后一层固定，早层的角导只更小。取 $l_0=m-7$。由 (21) 及短 ODE，可在该层以 $C's^{.99}e^{\lambda_*w}$ 控制 $u,G_1,\mu$ 至 $l_0+2$ 阶，$A$ 至 $l_0+1$ 阶。$N_1(w,\Phi,Y)$ 在目标域 $H^{l_0}$ 的代价
\[
   C' s^{.99}e^{\lambda_*w}
                 (1+\|\Phi-r_1\|_{H^{l_0}}),
\]
低阶用已有预设，$V_1$ 同阶可去掉 $s^{.99}$。这是直接链式法则，$\Phi$ 在需要时先按 $H^{l_0}$ 差至多 1 预设，足够控制一半以上低阶。每一层对 $N_1\chi_0$ 用 (44) 与 R5-I (1)，在目标域上积分的 $H^{l_0}$ 代价至多 $C's^{.99}e^{\lambda_*j-b_2j}$，全导的逐线界只用 (1) 的零角阶、$N_1$ 的低阶和 $T$。即使将 $\Phi$ 的原预设只用于低阶，$\mathcal L N_1(w,\Phi,Y)$ 通过 (21) 或粗项两小量之积仍有这个 $s^{.99}$。$\delta V_1$ 项直接可和。故统一得 $\Phi-r_1$ 的 $H^{l_0}$ 界 $C's^{.99}$。

在同一域上 $\mathcal L\widetilde u=ku-b\partial_Yu$（右侧取 $t=\Phi$）。粗系数乘子的 $H^{l_0}$ 代价和逐线长导代价同前，规则项带 $\delta$，至多多用两阶 $u$。所以同样得到 $\widetilde u$ 的 $H^{l_0}$ 界 $C's^{.99}$，换回 $t$ 并嵌入即恢复 $u$ 到 $m-10$ 阶的一致界，闭合预设。绝对低阶中的 $\lambda,\mu,u$ 还可改善到 $C's$，方法是在更低十阶取同一积分，所有粗乘子除 $\mu_0$ 外是两小量之积。差方程使用**新解的同一 $\Phi$**，沿它比较仿射变量差；多出的 $\Delta T$ 乘参考场短导有小系数，其规则部分带 $\delta$，因此同法恢复 $C'\epsilon$。仅在主峰内核的固定原角标上积分 $\mathcal L\Delta u$，逐线 $\int|\chi_0|\le C'$ 按层求和即得 (16)，误差可先取 $C's^{.9}\epsilon$。


### 10.5 观测的指数余量

用 §8.1 的光学图，$p$ 各低阶有统一小量界。R7-I §7.4 的物理角移和光学 lapse $\beta_x,Q$ 满足
\[
     |\partial_y^i\beta_x|\le C'sR^{-1-i},\qquad
        |\partial_y^i(Q,\widetilde G)|\le C'R^{-i},\quad i\le2 ,
   \qquad |\partial_v\beta_x|\le C'/R .
\]
长向 $\widetilde\chi_3,k_x\log Q$ 至多 $C'(|\chi_0|+e^{-\gamma w})/h$。由 (44) 及 R7-I §7.5 的路径公式，在任一真实测量前缀
\[
   \int_{[w_*,w_*+\Delta w]}|\chi_0(w,Y(w))|^2dw
        \le C'e^{-b_2 w_*}
          \big(1+\|Y'-\beta Y\|_{L^2}\big)\le C''e^{-b_2w_*}.
\]
确实该段至多交有界多个整数层，只用附近的 $E_j$，而
$\int|Y'-\beta Y|^2dw\le C's\sup(h/R^2)$。因而 (22)–(24) 的正指数还在，只须将 $\nu$ 改小。其余按 R7-I §7.5 用入口光学参数对齐。证明了 (42) 版本的定理 3、4；(26) 中 $\kappa_*$ 依新的正指数相应选择。

## 11. 临界收缩半径与纯角版可以并用

直接在 §9.1 的剪切上作角截止会遇到一个问题。若只给 (42)，Raychaudhuri 约束中剪切平方的高角导可能无界，不能先将形状任意延拓再声称新面积元也有高阶纯角界。以下用一个依层的角变元和面积半径的商处理。这给出 **$\beta=1/2$、只给 (42)** 的定理 3、4 版。

### 11.1 角变元采样

记 $\beta=1/2$，取 $\tilde R=\tilde r e^{-\tilde\beta w}$，$\tilde\beta=\beta-\epsilon_2$，$a=\tilde R/R$。选择光滑严格单调径向映射
$\Psi:\mathbb R^2\to\{|Y|<3.5\}$，在 $|Y|\le 3$ 为恒等，半径函数在远处为 $3.5-c/(1+|Y|)$，过渡带保持严格正导数。$\Psi$ 及径向缩放若干次导数有界，逆微分及任意固定阶导只按 $1+|Y|$ 的固定幂增长。对任意原场 $f$ 写
\[
 \widehat f(w,\widetilde Y)= f(w,\Psi(a\widetilde Y)),\quad
 \widetilde{\mathcal L}=\partial_w+\tilde\beta
                   \widetilde Y\partial_{\widetilde Y},\qquad
 V=\beta(d\Psi(X)X-\Psi(X)),\quad X=a\widetilde Y .
\]
于是
\[
      \widetilde{\mathcal L}\widehat f
          =\widehat{\mathcal L f}+V^i\widehat{\partial_i f}.
                                                                    \tag{45}
\]
这里采样的是原角矩阵的分量，**不取张量拉回**。$V$ 和 $\widetilde{\mathcal L}V$ 有界，过渡在 $|X|\ge3$。$\epsilon_2$ 取足够小，使以下所有固定阶角导及逆微分的复合损失 $C_L e^{C_L\epsilon_2 w}$ 被原有衰减吸收。最后才取 $\tilde r/r$ 小，使非平凡过渡只从统一大时刻 $w_0$ 以后开始。$w_0$ 可以依 (42) 的常数，损失估计在 $\tilde r/r\le1$ 时本来统一。

原角场的正次纯角导实际上有指数衰减。在 $|Y|\le3.6$ 比较 $G_0(w,Y)$ 与 $G_0(w,0)$，先沿两原角线退至 $w/2$，由 (42) 逐段 Cauchy 代价 $C'e^{-b_*w/4}$，早层的角距代价 $C'e^{-w/4}$。由此零阶振荡指数小，与给定高角阶插值，至约一半角阶的正次导一致指数小。$S=J_0^{-1}G_0$、$D=\sqrt{J_0}$ 同样成立。因而 $\widehat G_0,\widehat S,\widehat D$ 一切所需固定纯角阶有界，正角阶保有指数衰减。此处可先把原 $N$ 取成 §10 所需数目的较大固定倍数。

按 (44) 的 $E_j$ 沿 (45) 的采样路径积分，$V$ 有界，得
\[
  \sup_{\text{固定原 }y}\int_{I_j}
        |\widehat\chi_0|^2dw\le C'e^{-b_2j}.
\]
每条只积留在扩大盘中的区间。于是 $\widetilde{\mathcal L}\widehat G_0$ 也有这种逐线平方界，$\widehat{\theta_0},\widehat{\partial_i\theta_0}$ 及其所需纯角导在单位层的 $L^2_wL^\infty_{\widetilde Y}$ 还保有某正指数，因 §10.2 的分部证明允许先取固定较高阶，再吸收角变元损失。


### 11.2 真剪切的面积修正

以 $\widehat S$ 作自由形状。以下撇号表示 $\widetilde{\mathcal L}$，原 $D_w=\mathcal L D$。新剪切为
\[
       \sigma_e=\tfrac12\widehat S^{-1}\widehat S'
                     =\widehat\sigma+B,\qquad
             B=\tfrac12\widehat S^{-1}V^i\widehat{\partial_iS}.
\]
$B$ 有指数小的纯角界。原 $D$ 满足
$\mathcal L^2D+\mathcal LD+\tfrac12|\sigma|^2D=0$。由 (45) 及
$\mathcal L\partial_i D=\partial_iD_w-\beta\partial_iD$，误差为
\[
 \begin{split}
 Q_*&=(\widehat D''+\widehat D'
                     +\tfrac12|\sigma_e|^2\widehat D)/\widehat D\\
 &=\widehat D^{-1}
  \{2V^i\widehat{\partial_iD_w}
     +(V'+(1-\beta)V)^i\widehat{\partial_iD}
     +V^iV^j\widehat{\partial_{ij}D}\}
          +\operatorname{tr}(\widehat\sigma B)+|B|^2/2.          \tag{46}
 \end{split}
\]
$D_w=D\theta_0/2$，故除 $\operatorname{tr}(\widehat\sigma B)$ 外，所有项纯角高阶在单位层的 $L^1_wL^\infty$ 指数小。最后一个粗项**线性**含 $\widehat S'$，其系数有一次 $\partial_i S$。利用逆微分写
$V^i\widehat{\partial_i S}=h^i\partial_{\widetilde Y^i}\widehat S$，
$h=(a\,d\Psi(X))^{-1}V$，$h$ 及一次 $\widetilde{\mathcal L}$ 导的固定纯角阶至多 $C_L e^{C_L\epsilon_2 w}$，因在 $a$ 极小时 $V=0$。

所需结论是：在 $I_j$ 的任一子段沿固定原角标积分，$Q_*$ 的原函数在终层 $\widetilde Y$ 纯角至任意所需固定阶 $l$ 有界 $C'e^{-b_3 j}$，$b_3>0$。对粗项作如下核对。每个目标段固定末层角坐标向早复合，处理的乘积为
\[
           H(w,\widetilde Y)\,
                  A(\widehat S)\,\partial \widehat S\,
                                       \partial_w\widehat S .
\]
$H$ 是确定的角变元系数，连一次时间导只有前述小指数增长，$\partial$ 为固定末层一角导；偏移尺度比在单位段有界。对 $\widehat S$ 减去该层起点中心值，差的纯角高阶指数小，因段内零阶变化由 (42) 和 (45) 的逐线平方界控制，正阶已知。$A$ 是光滑矩阵函数。可先在固定末层盘作反射延拓，保持逐线导界。三因子 $A(\widehat S),\partial\widehat S,\partial_w\widehat S$ 分角频，按最高块 $2^k$ 归类。若最高在不含 $w$ 导的因子，其 $L^\infty$ 代价为 $C'2^{-(l+4)k}$（预留足够多阶），低频 $w$ 导逐线 $L^2_w$ 一致指数小，时间积分给同级上确界。若最高在 $\partial_w\widehat S$，沿时间分部，端值用减去中心值后的高频，低频被 $w$ 导击中时，$\partial$ 多花至多 $2^k$，$A(\widehat S)$ 的时间导逐线也有指数小平方界。低频截断与时间导交换，角导给低频核。$H$ 可在两个端点及时间导击中时按角 $C^{l+1}$ 界支付，或先以 $H$ 放在外层时间分部。产品角谱在半径 $C2^k$ 内（不含 $H$），再求 $l$ 导可和。$\epsilon_2$ 预取足够小，吃去 $H$ 的增长后仍有正指数。由此所需原函数界成立。全程不使用 $\partial_Y\chi_0$。

令 $D_e=\widehat D f$，则满足真实新仿射约束的条件为
\[
      f''+(1+2\widehat D'/\widehat D) f'=-Q_* f,\qquad
                   f(0)=1,\quad f'(0)=0 .                        \tag{47}
\]
$2\widehat D'/\widehat D$ 的纯角高阶在单位层 $L^1_wL^\infty$ 指数小，因它只用 $\widehat{\theta_0}$ 和 $V^i\widehat{\partial_iD}$。$Q_*$ 的逐层原函数同样指数小，且在 $w_0$ 以前为零。故 (47) 给
\[
   \sup_w\|f-1\|_{C^l_{\widetilde Y}}\le C'e^{-b_4w_0},\qquad
             \|f'\|_{C^l_{\widetilde Y}}\le C'e^{-b_4w}           \tag{48}
\]
对某 $b_4>0$。详细地，固定终层角坐标，从前向后以 $e^{-(w-\rho)}$ 积分 $f'$。每单位段对 $Q_*f$ 用其原函数分部，导数落在 $f$ 或指数核上。每段贡献至多 $C'e^{-b_3 j}$ 乘该段 $f,f'$ 纯角范数及 $e^{-(w-j-1)_+}$。主系数修正项同样直接估计。先设两个范数 $\le2$，总和给 $f'$ 的指数小界（向早处的角导只缩小）；再积分给 $f-1$ 的界，取 $w_0$ 大闭合。$G_e=D_e^2\widehat S$ 因此正定，纯角高阶有界，$\theta_e=2D_e'/D_e$ 与 $\sigma_e$ 逐线满足 (42) 的新正指数。$|Y|\le3$ 处 $V=0$，沿此前全部段亦为零，故 $G_e=G_0$。

在这个拓宽的**抽象**特征面上应用 §10，再按 §9.2 切回真实域。用 §8.1 的光学图，$F_c$ 仍以 $z$ 表示，在构造域内因 $|z-r_1|\le C's$ 留有余量，侧面出流检验完全相同。最终所有观测在原物理帽中完成。原输入的 $N$ 在 §10 的所需阶外再增加有限阶以供 (44)、(46) 的角插值，仍先于初值邻域选定。该结论允许临界角宽 $(T_{\rm AF}\omega)^{-1/2}$ 量级，衰减条件甚至可按 (43) 的面积差验证。


## 12. 结合 R8-A §7。直接在原 $X_\sigma$ 内选一条全阶小 $o$ 的预算路径

10:11 UTC。A 席提出用完全相同前缀的树按内预算贪心选路。这能把 (27) 中的可用标签和批次都改为由**最终资料**决定。这里付出任意预先指定的缓降振幅，以 §6.2 的远场恢复保证路径直接属于原 $X$。不需 $Z$ 空间，不需精确 Schwarzschild 尾，也不把树中的稠密性等同于剩余性。

固定任一正数列 $\epsilon_i\downarrow0$，例如 $1/\log\log(i+10)$，下降可任意慢。固定 $T_i=Q_*^i$、一族统一外球（例如坐标球）、一个 $K$ 与 $N_{\rm bud}$。给任意 $X$ 开球，能在其中找到 $D\in X$，使每一组 (18)、(42) 固定常数下，对几乎处处 $z\in G_{N_{\rm bud}}(D)$ 有
\[
      \sum_{i\ {\rm 合格于}\ z}
            \min\!\left(1,\epsilon_i^2
                  \frac{\omega_i(z)}{T_i^{1+2\sigma}}\right)
                         <\infty .                              \tag{49}
\]
这里“合格”取真实首达入口及 (42) 版或 §11 的临界版，不含频率门槛，可以保留 $\omega_i\ge T_i^{1+\sigma}$ 这一更低条件；达不到它的项本来可和。$\beta$ 在统一闭子区间内或取 $0,1/2$，常数按可数分档。选出的 $D$ 无需仍有 $G_N$ 正测度；若假设整个原开球都有固定坏预算相量，则该 $D$ 也有。此结论是对任意开球中的**某一份原 X 资料**，它正适合作为反证所需的检测背景。

### 12.1 树的完整实现

按 §6.3 从球内有余量的一份资料开始，充分晚时在每个固定球 $T_i$ 有不改动及以下备选：§5.4 的单个极化图、$s_k=s_*2^{-k}$、振幅系数 $\epsilon_*\epsilon_i2^{-k^2}$，$k=1,2,\ldots$，$\epsilon_*$ 固定小。有限角图选一即可。所有固定阶 $j$ 的短自由数据的缩放差都至多 $C_j\epsilon_*\epsilon_i T_i^{-\sigma}$，因 $\sup_k 2^{jk-k^2}<\infty$。相应低阶响应和 (29) 因而统一。低阶 $k_0,M$ 按开球固定，全部路径保持在该球中有余量；每一步确实使用了 R4-I §3 的完整光滑 AF 输出。在第 $i+1$ 步前，半径 $T_{i+1}/2$ 以内数据均已固定。故沿任意路径的局部最终共同值是光滑、真空、完整的。为证明**每个高阶**也有原权小 $o$，不能只重用固定 $M$ 阶结论。

具体设 $D_i$ 为第 $i$ 步以前的完整资料，$L_{j,i}$ 为 $D_i$ 在未来环 $r\ge c T_i$ 上相对平直的 $j$ 阶带权缩放 Hölder 上确界，$c>0$ 取足够小使下次所需背景均在该尾区。$Q_*$ 取足够大使 $c Q_*>4$。对固定 $j>M$ 逐阶归纳，若至 $j-1$ 阶的这些量有统一界，则充分晚时**本步外部**的 $j$ 阶代价在 $r\ge4T_i$ 至多
\[
       C_j\epsilon_*\epsilon_i
         (1+T_i^{-\sigma} L_{j,i})(T_i/r)^{\nu-\sigma}.          \tag{50}
\]
原因是 (29) 的外移归纳在任意固定 $j$ 重做一遍，首次允许背景的最高阶未给统一小量。吸收最高修正导数的主系数只用**低阶**背景的接近平直，在充分晚的尾部，即使常数依赖 $j$ 也可吸收。唯一击中背景 $j$ 阶导数的项带低阶修正 $C_j\epsilon_*\epsilon_i T_i^{-\sigma}$；背景的该导数在重标环上为 $O(T_i^{-\sigma}L_{j,i})$。其余中间分配用归纳和外移截止给出。固定近环无高阶代价进入 (50)，因为交换子的内部分离只要求低阶。用不同 $j$ 时可在半径 $2$ 与 $4$ 之间增加任意有限多个过渡截止，无需扩大每层倍率。

由 (50)，对任意固定起始批 $i_0$ 之后
\[
 L_{j,i}\le L_{j,i_0}+C_j\epsilon_*
       \sum_{p=i_0}^{i-1}
         \epsilon_p(1+T_p^{-\sigma}L_{j,p})
                       Q_*^{-(\nu-\sigma)(i-p)} .
\]
固定路径上，$i_0$ 可取足够大使含 $L_{j,p}$ 的总系数小于 $1/2$，故该阶未来背景一致有界。起点只需有限步对应的光滑资料，常数不要求跨所有路径统一。这样所有有限阶归纳成立。复看本环本身的 $j$ 阶代价，现在可用所需更高固定阶的未来背景界，R4-I §3 的有限时间稳定性及同一解的提升给 $C_j\epsilon_*\epsilon_i$。最后在第 $i$ 个物理环求和，旧数据尾部小 $o$，其余为 $\epsilon_p$ 与可和几何列的卷积，加有界个当前近环的 $\epsilon_p$，都趋于零。因而沿树的实际极限属于原 $X_\sigma$。这里每步以同一算法给出的低阶小解再光滑提升，不是为每个高阶换一棵树。

### 12.2 预先的二解备选不需包含最终尾

固定一个节点，$I_{T_i/2}$ 由既有前缀确定。在所有备选中取一份使 $I_{T_{i+1}/2}$ 距上确界小于 $2^{-i}$，并继续。沿所得路径
\[
 g_i=\sup_{\rm 本步备选}\big[I_{T_{i+1}/2}-I_{T_i/2}\big]
                    \quad\text{满足}\quad \sum g_i<\infty .
\]
这是 R8-A §7 的一步贪心。对最终 $D$ 的 $G_{N_{\rm bud}}$ 初相标签，任一备选的截断预算增加量均支配其内层之后、外层内的测量窗口的 $\min(1,b_{\rm obs})$。故对每个固定 $k$ 和极化图，取该备选与未扰动备选的两增加量，几乎每条所述初线沿全部批次的和有限。取可数交即得同一组满测度标签。这里无须假设“合格”本身可测，控制用真实预算。

关键在于这些标签根据最终 $D$ 在球面 $T_i$ 取得的**入向首达面**是各备选共同的。所有备选完全保留到 $T_i$ 内侧（不只 $T_i/2$），首达点及其过去由此决定；向外自由资料和后续几何可不同。若用开内域说法，取割前的严格内片和同一底面全阶 jets 后接合，正如 §3.2 所用。故可以对当前未扰动备选和某个 $k$ 的备选作 §5.4 的差，它们都不必等于最后选中的那一个。每档常数固定后，总有一个固定 $k$ 使所需 $s_k$ 够小。未扰动旧初边在任意固定阶已趋平直，由 §12.1 的未来背景界一致有效。测量又全在下一固定初块内。由 (24)
\[
   c_k\epsilon_i\sqrt{\omega_i/T_i^{1+2\sigma}}
      \ \le\ C_k\big[(T_i\omega_i)^{-\kappa}
                        +\sqrt{b_{\rm old}}+\sqrt{b_{\rm new}}\big] .
\]
故 (49) 的每一项受控于这两个可和的截断增量乘常数，加上本来可和的 $C_k(T_i\omega_i)^{-2\kappa}$。不同批次可选择不同角图，有限图的总和仍够用。这样 (49) 成立。允许逐标签任意选择合格子列。其好处是不用预设一列共同可见的相量或每个球面统一的频率档。


### 12.3 同一份背景兼顾所有相盒和方向

把 $I_R$ 换为所有目标相盒、时间方向和整数预算的可数和，各项以 $2^{-j}/[(N_j+1)(1+|K_j|)]$ 加权。若初盒未在 $B_R$ 内，该项暂记零，随着 $R$ 扩大单调不减。各端同一步的选项取并集而非叠加即可。每项增加量非负，故 (49) 对每个固定盒仍成立。给定任意非降 $\Phi(i)\uparrow\infty$，选 $\epsilon_i=\Phi(i)^{-1/2}$，由 (49) 和 Kronecker 引理，对几乎每条所述初线
\[
     \sum_{\substack{i\le n\\ i\ {\rm 合格}}}
        \min\big(1,\omega_i/T_i^{1+2\sigma}\big)=o(\Phi(n)).
\]
$\Phi$ 可预先任意慢，但不能在所得 $D$ 上再依它取慢一层。

## 13. 一个无限光滑脉冲串。对超幂频率排除逐线无穷多次合格

把下面的单一类型也加入 §12 的备选。它允许每根标签自己选择短脉冲尺度而**不损失任何概率因子**。取 $s_k=s_*8^{-k}$，$k\ge k_0$，$d_k\ge m+10$ 非降且趋于无穷，置
\[
  a_k=8^{-k d_k},\qquad
       \epsilon_*\epsilon_i T_i^{-\sigma}
                    \sum_{k\ge k_0}a_k f(v/s_k)P_{T_i}(v,y).     \tag{51}
\]
仍用重标 $v$，$f$ 支于 $(1/2,1)$，同一固定极化。各阶 $\sum a_k s_k^{-j}$ 有限，故在 $v=0$ 光滑平坦，§12.1 的全阶界保持。实际构造用 R4-I §3 的一般自由资料，非线性真空约束只施加一次。需要时用不同固定极化图作有限备选。

在每个选定 $s=s_k$ 的 $t\le 2$ 上，$k'<k$ 的宽项均消失，所有更窄项相对主幅
$A=\epsilon_*\epsilon_i T_i^{-\sigma}a_k$ 的 $m+4$ 阶界统一，因
\[
             (a_{k'}/a_k)(s_k/s_{k'})^{m+4}
                      \le 8^{-6(k'-k)},\qquad k'>k .
\]
$k\to\infty$ 时 $A\ll s$。同一旧新解对施用 §§2、3、7、8 的固定阶估计，得到 (16) 的余量 $P s^{.9}A$。**锚定用 $1/4<t<.4$**，不把全部早段当小量。此区间内完全没有支集，故初边 $\Delta u=0$。由 $G=J S$，$\tau=S^{-1}S_t/2$，且 $e=e_0(e_0^\top G e_0)^{-1/2}$ 中 $J$ 的标量因子在 $e^{-1}\tau e$ 中相消，较早脉冲改动的面积元对此没有贡献。主峰仍可选定在 $(1/2,1)$ 内，模 $\ge A/P$。因而对入口标签，只要存在所取的 $k=k(i,z)\to\infty$ 使
\[
      \log P=o(k),\qquad
      \frac{\log\!\left(A\sqrt{\omega_i/(T_i s_k)}\right)}
                        {1+\log P}\longrightarrow+\infty,        \tag{52}
\]
则旧、新两份物理预算的截断和至少 1，沿任何这样的子列最终成立。这里 $P\ge 2$ 统一吸收 §§2、7、8 中固定次数的各输入上界及 $1+W$，并保留 R7-I §6 的入口余量、重标单位条件。确切地，积分误差只用 $P=s_k^{-o(1)}$，(23) 的对应式中几何余项是 $P\sqrt{T_i s_k/\omega_i}$；若两预算都 $<1$，同一余项仍可支付，和 (52) 矛盾。不要求 $P$ 在整批标签中相同。入口的 $x$ 余长只须够用该 $s_k$。

例如取 $d_k=m+10+\log(2+k)$，$\epsilon_i=(i+1)^{-1}$，要求某个固定 $\delta_0>0$ 下 $\omega_i\ge T_i^{1+2\sigma+\delta_0}$，且
\[
                    \log P=o(\log\omega_i/\log\log\omega_i).
\]
即有足够的 $k$；可取小固定常数乘 $\log\omega_i/\log\log\omega_i$ 再取整。若使用 R8-G §4.2 的超多项式分支，另需整帽高纯角阶与割前控制，单线的 $P=\omega_i^{o(1)}$ 不是这里这一更强的显式率。对任意**预定**次幂小模量 $\log P\le b(\log\omega)$、$b(x)=o(x)$ 亦可先选 $d_k$ 充分缓增。举例将 $b(x)$ 改大至 $\ge1$，取
$k(x)=\lfloor\sqrt{x b(x)}\rfloor$，$d_k$ 在 $k\le x$ 时至多 $m+10+\inf_{u\ge x}(u/b(u))^{1/4}$，可由以 $k$ 替 $x$ 定义该式做到。则 $k\gg b(x)$ 且 $k d_k=o(x)$。同一构造可服务任意给定的可数多个模量，先对其作慢增的对角上包络。

把 (51) 与未改动备选的两个内预算增量比较，均有 §12.2 的逐线可和性。故对最终 $D$ 的几乎每条 $G_N$ 初线，**不存在满足 (52) 的无穷子列**。各线可有完全不同的批次、频率、主项和收缩角帽。不需要正初相量在某一批同步；不需要对每包随机抽取一小段相位。支撑此结论的两份真空备选均依托同一当前前缀，预算近极大化用所有当前有限实验，未直接假设最后选出的资料含该脉冲。


## 14. 交接与未闭处

10:13:38 UTC 先记本轮成果。自然时间主攻从 09:19:11 计，09:17:16 接续。接收 A 席的树消息有一次未派发的读时调用，未损失稿件，不另补时。

* §§1–3、7–8 的切导与二方程共同修正把 R7-I (25) 的纯角阶数固定下来。关键是 (4)–(6) 只用最高导张量的光学切向收缩，(13) 沿固定光学数值收回短导，(38) 配套改扭量。此前所需阶数随任意 $X$ 邻域升高。
* §§4–6、9–11 把频率门槛推到 $\omega\gtrsim T^{1+2\sigma}$，逐环还有不可和的对数余量，末角宽可取 $(T\omega)^{-1/2}$。等号版需一致的重标纯角几何及 (42) 的逐线衰减，后者可由 (43) 的面积短差支付。§4 的截断内预算引理可独立使用。
* §§12–13 结合 R8-A 的一步贪心，在任意开球内直接构造一份原 $X_\sigma$ 光滑小 $o$ 资料。其固定预算初线几乎处处有 (49)，且不得沿任意无穷子列满足 (52)。与按相盒连续点逐批论证不同，这里每条线都可自选无穷子列，不需要某批统一正相量。代价是声明开球中存在某份资料，不声明这种选择本身剩余；若坏开球必提供相应接收者就足够反证。
* 同 R7-I，实质首缺口是从任意坏开球的实际弱出口提取**达到上述角宽和正则性的入口**。R8-G §4.2 的单条 Jacobi 界未估到这里的整帽纯角高阶；任意严格割前线本身也不保证平方根剩余长尺度的割前帽。§5 的重标 $G_0^{-1}$ 一致界在物理尺度收缩到有限半径的末态是很强的条件。未建立从一般原题数据取得它们或恰好避开它们的途径。本稿是条件性供给候选，外部文献依赖承接 R4-I §3 和 R5-I §§8、10，不作新文献优先权断言。


### 14.1 为何 (52) 仍要一个先定的速率

一个抽象预算树反例有助于划清 §13 的量词。设初相为 $[0,1)$，每步可选任意整数 $d\ge1$ 或不选。合法路径要求所选 $d$ 最终超过任意常数（类比渐近全阶所需）。对过去路径记 $n_d(i)$ 为第 $i$ 步前选过 $\le d$ 的次数，$\xi$ 无理。第 $i$ 步选项 $d$ 所能命中的标签为
\[
         E_i(d)=\{x:\{x+i\xi\}<2^{-d-n_d(i)}\}.
\]
它对 $d$ 单调递减。若命中则增 1，取相积分，无论走哪条路径，全部实际增加量之和至多 $\sum_d 2^{1-d}=2$，因为同一个 $d$ 每选一次，$n_d$ 至少增加 1。但在每条合法路径上，每个固定 $d$ 的 $n_d$ 最终恒定，故每个标签都无限次落入 $E_i(d)$。特别每根线都能自选一列批次，容许的阶数沿该列趋无穷。因而仅以“一切路径的积分预算有限”加“每次都有任意多个抽象有限阶选项”，不能去掉 (52) 中的预先速率而同时保全阶合法路径。这里不是几何反例，也不影响 §12 的全阶同幅轮廓和 §13 的预定无限串。


### 14.2 若接收判据只须紧前缀与固定阶大 $O$，可去掉模量

与 14.1 互补，R8-A §4 的前缀完备化确实给出一个更强的**条件接口**。若假设原 $X$ 中某开球全都具有固定 $G_N$ 正相量的闭坏检验，则该检验只用紧初影的上界，保持到该开球的紧前缀极限。此时在 §12 的树上还可以把 (51) 换成**固定** $d_k=d_0$ 的任意有限截断
\[
       \epsilon_*T_i^{-\sigma}
              \sum_{k=k_0}^{M'}8^{-k d_0} f(v/s_k)P_{T_i}.
\]
每一个选项的 $M'$ 有限，实际候选都是原 $X$ 的真空资料。$d_0$ 固定到够覆盖 §6.2 的 $k_0$（此处指扰动控制阶数）、真空初值构造所需的有限个额外导数及 $m+10$。任意截断统一保证低阶控制，故所有有限步仍在原开球。完整路径的紧前缀极限 $D_\infty$ 完备、光滑真空，所选阶数有 $O(r^{-\sigma})$，**不必在 $X$**。固定好初相量的闭性可直接用紧段的稳定或最终完全相同，以 Fatou 取补集，不依赖全阶尾部。

对这个 $D_\infty$，同一 $g_i$ 支配每一截断和旧备选的内预算增加积分。对每批，将两增加量的和关于 $M'\to\infty$ 取逐标签下极限；由 Fatou 其积分仍至多 $2g_i$。再对批次求和，得几乎每根好线的下极限和可和。不同极化图用有限并。现在若在这种标签上有无穷子列满足
\[
         \omega_i\ge T_i^{1+2\sigma+\delta_0},
                \qquad P_i=\omega_i^{o(1)}
\]
及 §13 的其余帽条件，取 $k$ 为充分小固定常数乘 $\log\omega_i$ 再取整。此常数可依 $\delta_0,d_0$，则 (52) 成立，且在该批内对**所有 $M'\ge k$** 的有限截断统一成立。因为每一更窄项仍有几何和界，早段用同一空白锚。两预算增量和下极限至少 1，矛盾。这里 $P_i$ 无预设速率，仍可逐标签自选子列。所需输入只是 $D_\infty$ 的紧前缀几何与固定阶重标 AF 控制。对每批入口使用下一初块上的完整原 $X$ 实现来读取，毋须为近似序列下的外部弱延拓作任何连续性声明。若接收判据硬性需要原 $X$ 全阶小 $o$ 本身，则必须回到 §12–13 的版本，不能移用此处的增强。


### 14.3 R8-G (31) 的倾斜仿射标定可与同一短脉冲并用

10:16:45 UTC 查到 G 席的新侧面选择。设原仿射坐标 $x_{\rm old}=\lambda(y)\tilde x$，入口中心 $\lambda(y_*)=1$，在所需帽 $7/8\le\lambda\le9/8$，各所需固定阶 $C^N$ 及逆有 $P$ 界，等号频率版本须统一有界。**在这个新标定上**核实本稿要求的长面纯角界和余长。则短面适配不需为不同标签改变施加的共同自由扰动。

确实内向初速度换成 $\lambda K_{\rm old}$，外向初速度换成 $L_{\rm old}/\lambda$，配对仍为 $-1$。在 $w=0$ 的真实外向短面，$v_{\rm old}=\tilde v/\lambda(y)$，新角向量只加一个沿零生成元的分量，故诱导矩阵就是原 $G_{\rm out}(\tilde v/\lambda(y),y)$。同一式用于共形部分 $S$ 及其指数中的扰动。初扭量按本稿 $a=-g(\nabla K,L)$ 约定改为 $a+d_y\log\lambda$，两膨胀分别乘 $\lambda,1/\lambda$。长面 $G_0$ 的矩阵则在旧标定的 $x_{\rm old}=\lambda\tilde x$ 代值，角向量也只加一零方向。因此初角点的全部所需界相应成立；两份资料仍有同一底面 jets。长面离开角点的 $G_0$ 纯角导含 $\tilde x\,\partial_y\lambda$ 倍的旧径向导，正是必须在新标定检验的那部分，不能由旧纯角界代替。

在 (51) 的 $t=\tilde v/s_k$ 上，主项轮廓是 $f(t/\lambda(y))$。次阶脉冲的角导至多多出 $P$ 因子：击中波形时 $t s_k/(s_{k'}\lambda)$ 在支集内本来有界。宽项仍不入 $t\le2$，所有窄项只在 $t\le(9/8)/8$，主项最早 $t=7/16$，故共同锚段 $(1/4,.4)$ 不变。中心峰和 $\omega$ 不变。单脉冲及 R7-I 的有限串同理。$u$ 的主差只乘光滑非退化极化变换和一次 $1/\lambda$，在中心后者恰为 1。所有能量只要求短边适配后的有限阶界；实际约束构造仍在全批共用的原 AF 归一化中进行。因此 G 席的仿射倾斜不在短侧另添缺口，余下是其 (28) 和倾斜后的长面角导本身。


### 14.4 同 (28) 相容的平滑角尺度

对 R8-G (30) 留下的中心，$b$ 有二阶点态余量
$|b(y_*+z)-b(y_*)-Bz|\le P|z|^2$，$|B-A|\le P\sqrt d$，$d=b(y_*)-x_*$。以下取 $d\le1$；若 $d>1$ 先取 $d_1=1$，在平滑参考截面中将 $b$ 整体减 $d-1$，由斜率有界用 $\sqrt{d_1}$。在各 $h\gtrsim d$，用偶核在数量级 $R=r\sqrt{h/H}$ 平滑 $b$，记 $b_h$。$r$ 可再缩任意所需固定 $P$ 次。于是
\[
 \big\|b_h(y_*+RY)-b(y_*)-B RY\big\|_{C^j_Y}
                                          \le C_j P R^2 .
\]
这只微分核与仿射函数，未对原 $b$ 的奇异 Hessian 作高阶导。令
$\zeta_h(Y)=[b_h(y_*+RY)-\lambda(y_*+RY)(H-h)]/h$。因 $H=x_*+d/8$ 且 $h\ge d/16$，斜率误差乘 $R/h$ 至多 $P\sqrt{d/h}\,r/\sqrt H$，另有 $(h-d/8)\partial\lambda\,R/h$。故取 $r$ 小后 $\zeta_h$ 在固定正区间内，各固定纯角阶有界，且 $b_h-b$ 的模可压至 $h/10$。在初球附近若参考片越过 $x=0$，只取已有一侧或用局部 AF 领。

由此可在独立于倾斜后精确截面的光滑坐标
\[
           (Y,\zeta)\longmapsto
          (y_*+RY,\ x=b_h(y_*+RY)-h\zeta)
\]
内检验 $G_0$ 的有限阶尺度界。若在所需正区间内该复合函数的 $C^N_{Y,\zeta}$ 及逆矩阵零阶均 $\le P$，代入 $\zeta=\zeta_h(Y)$ 立即给倾斜后的纯角界；如还要 (39)，沿所需实际原射线用额外仿射余长及 Raychaudhuri 即可。这个充分条件仍含真实光学矩阵的高导，(28) 本身没有推出它。优点是把角标选择和可变寿命统一成每层普通的有余量角盒，不要求 $b$ 的高阶光滑代表。


在上述联合 $C^N$ 充分条件下还有简化。沿固定原角标 $d x/dw=\lambda h$，在给定层冻结 $h,b_h$ 的坐标作一次导，故
\[
       2G_0\chi_0
       =-\lambda\,\partial_\zeta
         [G_0(y_*+RY,b_h(y_*+RY)-h\zeta)]_{\zeta=\zeta_h(Y)} .
\]
右侧是先求偏导再代值。因此 $W\le P$ 时 (39) 直接成立，不再另需仿射余长来证明它。多留一阶即可得 R7-I (2) 的混合输入并直接用 §§2–3。若只有纯角截面界，仍需 §8 的原函数修正或另证联合界。


### 14.5 整帽高阶输入的一种积分检验

在 R8-G (27)–(28) 的超多项式批中还可将 14.4 改为**各层统一积分界**。先把 $d\ge1$ 者的参考函数局部换成 $a+1/4$，由两函数的二阶点余量及斜率界，缩到 $P^{-1}$ 的邻域内它小于 $b$。因而只须两种固定参考函数，以下都记为 $b$。对二进 $h_j=2^{-j}$ 取同一小倍率 $r_*\sqrt{h_j}$ 在角面平滑 $b$，$r_*^{\pm1}\le P$，$r_*$ 先按 (28) 后保留的共同常数选足够小。作
\[
       g_j(t,\gamma,y,\zeta)
           =G_0\big(y,b_{h_j}(t,\gamma,y)-h_j\zeta\big).
\]
以下只积分在 $0<x<c(y)$ 的真实光滑点，不先把其余点延拓。若对两种参考、各整数 $j$ 统一有
\[
 \int dt\sum_\gamma\int dy\int_{1/10}^{100}
   \sum_{|\alpha|+l\le N+3}
   \big|( \sqrt{h_j}\partial_y)^\alpha\partial_\zeta^l
                        (g_j,g_j^{-1})\big|^2\,d\zeta\le P,        \tag{53}
\]
则再删去 $o(1)$ 投影量后，§14.4 的联合尺度界在各层同时成立。这里只对 $h_j$ 不超过最大 $H$ 的固定倍数要求 (53)。初球附近如需跨过 $x=0$，可改在 $x\gtrsim P^{-1}$ 检验并在更早段直接用 AF 领。

证明。令内层 $\zeta$ 积分为 $M_j(y)$，在相应图时和分支上分别取角球平均，半径 $C r_*\sqrt{h_j}$。这些平均量的全积分仍至多 $P$，由 Fubini。以 $P'(1+|j|)^2$ 为坏平均阈值，$P'$ 为足够大的次幂小常数，$P/P'\to0$ 并留出 R8-G 接收投影 Jacobian 的 $P$ 因子，求和即得所述删量。余下中心若 $h_j/2\le h\le h_j$，用 $b_{h_j}$ 代 §14.4 的 $b_h$，再用 $h_j$ 作 $\zeta$ 分母。$d\le 16h$，所以所需 $\zeta$ 全在内部固定子区间；由 (30) 的余量 $b-b_{h_j}=O(P r_*^2 h_j)$，整块角盒都在真实割前。由此可在较小盒内作普通三维 Sobolev，角坐标按 $r_*\sqrt{h_j}$ 重标，$N+3$ 阶平方平均给所需 $C^{N+1}$ 界。增大的 $(1+|j|)$ 只到 $O(1+\log(P\omega_0))$，对每个标签仍为 $\omega_0^{o(1)}$。取 §14.4 中 $r/\sqrt H$ 再小于 $r_*$ 固定倍数即可。初点附近的检验若只到 $x\gtrsim P^{-1}$，常数和角半径可预先再缩以保证切片穿过所需小盒时仍有这项余量。此处 (53) 是新增的高阶**积分**假设，无从仅以 (28) 或一次 $W^{1,2}$ 预算推出。


补充 (53) 的端部几何。如果在某点 $x\ge c_*/P$ 而 $h_j$ 至多 $P$，$\zeta$ 方向只保证到 $x=0$ 的余量至少 $c_*/P^2$。可在该点取所有方向 $P_1^{-1}$ 的小盒，而非固定大小的盒，其中 $P_1$ 为 $P$ 的足够大固定幂。$b_{h_j}$ 在所用归一角盒内的一阶变化代价由 §14.4 至多 $P$，所以此小盒仍在真域，Sobolev 的额外代价只是 $P$ 的固定幂。$x$ 更小的已由初始统一领覆盖，端点因此无须延拓任何有未知控制的量。


### 14.6 供交叉复用的最短路径

* 若后续接收端能给 (53)，只需用 §14.3–14.5 加 §§2–3，不需 §§7–11 的粗长向补偿。强背景的固定阶嵌入足以接 §14.2 的前缀完备化贪心，且不限制 $P_i$ 在 $\omega_i^{o(1)}$ 内的速率。
* 若接收端只给纯角不含混合，依 §8 的 (39) 版，再接 §§12–13 或 §14.2。若还要无幂余量的等号频率，才需 §§5、10–11 的逐段衰减。
* 若只是在别的框架中得到单笔固定正物理成本与任意晚支集，§4 引理 2 是独立于任何特征估计的原 $X$ 工具。


2026-12-27 10:19:02 UTC 末次交接读数。按负责人 09:19:11 UTC 起自然主攻约 60 分钟，另有先行全局接续，读数间隔全计，无另补时。稿内 §14 的状态以后续 14.1–14.6 为准。仅一项固定阶高导输入仍是实质额外条件，任何后续简化都须维持真实共同前缀及初值归一。此轮收束，等 R9 任务。


上述“仅一项”限指 G 席已给 (27)–(28) 与共同入口后的传递接口；原题仍缺一般可见性、实际余量、相量和角几何，均未自动满足。
