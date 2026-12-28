# R5 D　容许原有的无界方向原函数，局部通量的可检验条件

实际接手 UTC 16:34:52。按[原题和量词](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)和 [Dafermos–Luk 猜想 3](https://arxiv.org/pdf/1710.01722#page=21)。下面全在真空物理内工作。只向本组落盘。当轮试验目标是去掉 [R4-L §§4–5](R4-L.md) 中对通量迹的额外限制。

## 1　可以完全删掉方向原函数的有界性

沿用 [主攻 R13-P §§5、9](../OP56-025-GPT标准轮-20261227/R13-P.md) 的一般类时横截及 (17)，不作仿射图或任何锥差假设。正深至零顶连续非退化且 $W^{1,2}$，内光滑真空。设正 $r$ 通量迹满足
\[
 \mathcal K=Y\cdot D f+\mathcal W,\qquad
 f\in H^{1/2}_{\rm loc},\qquad \mathcal W\ \text{为局部有限测度}.             \tag{1}
\]
假设 $f$ 可选 $W^{1,2}$ 延拓 $G$，其径向均值 $a_u=u^{-1}\int_0^u G(r)\,dr$ 在 $u\downarrow0$ 时满足 $\|a_u\|_\infty=o(|\log u|)$，以 $u>0$ 时的逐线连续代表读取。这是 R13-P (19)–(20) 已经无条件给其特定方向原函数的性质。

**命题。** [R4-L 定理 1](R4-L.md) 的无权不穿越结论在此仍成立。对实际全回返，只要还具 R13-P §§7、9 的面积与时钟假设，仍有相同的面积非增结论。这里不要求 $f$ 有界或加权能量。R13-P (19) 的余项尚未据此得到测度性质。

写 $a_R=R^{-1}\int_0^R G(r)\,dr$。在正深区用
\[
 \sqrt R |D a_R|+\frac{|a_R-f|}{\sqrt R}\le C\sqrt F,\qquad
 F=1+|\operatorname{div}Y|+\int_0^{r_*}(|\partial g|^2+|\partial G|^2)\,dr .  \tag{2}
\]
横截类时，真实未来集的 $R$ 共同 Lipschitz，所以第一式直接由一维 Cauchy 和变上限成立。在流盒 $(v,z)$ 中计算以下积分，$\Xi$ 及其逆的 Lipschitz 界和有界正 Jacobian 均吸收到常数。原通量与分部仍在原图中测试，$D$ 当作三维底梯度。$\mathcal W$ 以全变差拉回。置
\[
 d\mathfrak F=F\,dv\,dz+d|\mathcal W|,\qquad
 A=1+\int_0^{r_*}|\partial_r T|^2\,dr .
\]

### 1.1　选短时间段

取角半径 $s$ 的盘 $B$、两颗可比子球，时间段 $J$ 长 $\ell=\sqrt s$。用 [R4-L §2](R4-L.md) 的分位差 $\Delta>0$、居中阈值 $\tau$、真实未来集 $\{T>\tau\}$ 深度 $R$。在几乎每个时间层，$B$ 中至少固定比例满足 $R=0$，另有固定比例满足 $h\ge\tau+\Delta/2$。故由 $R$ 的 Lipschitz 性，
\[
                 0\le R\le C_0s\quad\text{于 }J\times 2B.       \tag{3}
\]
令 $A_J=\int_{J\times 2B}A$、$\mathfrak F_J=\mathfrak F(J\times 2B)$，
\[
                 \lambda=c_0\Delta^2\ell s^2/A_J .
\]
选 $c_0$ 小，保证 $2\lambda<r_*$。高值侧而 $R<\lambda$ 的三维体积至多 $4c_0\ell s^2$。特别 $\lambda\le C_0s$。

欲证
\[
                        \ell\lambda\le C(s^2+\mathfrak F_J).    \tag{4}
\]
反设左边超过任意大倍右边。预先取大数 $N$，稍后才选矛盾倍数。取
\[
                  L=N s^2/\lambda,\qquad L\ge 4s,\quad L\ll\ell .
\]
将 $J$ 依次划为长度 $L$ 的小段，末尾不足一段丢弃。由两项平均可选一段 $J'$，使 $Q=J'\times 2B$ 满足
\[
 \mathfrak F(Q)\le\epsilon s^2,\qquad
 |\{h\ge\tau+\Delta/2,\ R<\lambda\}\cap Q|\le C c_0 Ls^2 .      \tag{5}
\]
$\epsilon$ 可任意预定小，只须让 (4) 的矛盾倍数充分大，依赖 $N,\epsilon$。故在 $J'$ 中间半段的固定正比例时间层，$B$ 上 $R\ge\lambda$ 和 $R=0$ 分别占固定正比例。

### 1.2　空间误差用二次积分，时间均值用一维小振荡

记 $b(v)=\dashint_{2B}f(v,z)\,dz$，$b_*=\dashint_{J'} b(v)\,dv$。对几乎每个 $v$ 有
\[
        \int_{2B\cap\{R>0\}} |a_R-b(v)|^2\,dz
                   \le C s\int_{2B} F(v,z)\,dz .                  \tag{6}
\]
其中 $a_R-f$ 用 (2)、(3)，$f-b(v)$ 用 $[0,s]\times 2B$ 上的普通迹 Poincaré，亦可先在 $r$ 作平均再用角 Poincaré。对 $H\subset J'$ 的任一子区间，令 $d=|H|$，取
$B_G(r,v)=\dashint_{2B}G(r,v,z)\,dz$。二维方块 $[0,d]\times H$ 上的迹 Poincaré 给
\[
 \dashint_H|b-b_H|^2\le C\int_{[0,d]\times H}|\nabla_{r,v}B_G|^2
                          \le C\mathfrak F(Q)/s^2\le C\epsilon .   \tag{7}
\]
这里 $d\le L\le\ell$ 趋零，延拓只用局部盒。由一维 John–Nirenberg 不等式，$\epsilon$ 足小时
\[
        \dashint_{J'} e^{2|b-b_*|}\le C .
\]
因此在 $Q\cap\{R>0\}$ 中，$|a_R-b_*|>1$ 的比例至多 $C\epsilon$（按 $|Q|$ 为分母）。这一步没有对三维 $H^{1/2}$ 函数用指数嵌入。

### 1.3　以短段均值平移窗口

记
\[
 Z=\log(R/\lambda)-(a_R-b_*)/2,\qquad
 \phi=\chi^2\gamma(Z),
\]
其中 $\chi$ 支在 $Q$ 内，在 $J'$ 中间半段乘 $B$ 为一，$|D\chi|\lesssim 1/s,\ |Y\chi|\lesssim 1/L$。$\gamma$ 是固定紧支光滑平方窗，等于一于 $[-3,3]$，$\Phi'=\gamma$ 且 $\Phi$ 有界。$R=0$ 时取 $\gamma=0,\ \Phi=\Phi(-\infty)$。用 R13-P (22)–(25) 的通量分部，只对测度以全变差估计，得
\[
 c\int_Q\chi^2\gamma(Z)\frac{|DR|^2}{R}
 \le C s^2+C\mathfrak F(Q)
          +\frac C s\int_Q\sqrt F\sqrt R\,\gamma(Z).             \tag{8}
\]
主项 $2\int\chi^2Y\Phi(Z)$ 由 $|Y\chi|\lesssim 1/L$ 及 $\operatorname{div}Y$ 支付。固定 $\lambda,b_*$ 后，径向均值的次对数条件使窗口下界离零有正距，(8) 的常数与该距离无关。深处无人工边界，由 (3) 即知。故可在窗口以下作常值延拓，并以一致有界且强 $W^{1,2}$ 的测试逼近。若测度在零容量集上的取值有歧义，直接对逼近测试使用全变差上界，余项整体验证极限即可。

在 $\gamma\ne0$ 处，若 $|a_R-b(v)|\le1$，则 $R\le C\lambda \exp(|b-b_*|/2)$。其余位置用 (3) 与 (6)。故
\[
 \int_Q R\gamma^2\le C\lambda Ls^2+Cs^2\mathfrak F(Q).
\]
由 Cauchy，(8) 右边至多 $C(1+\epsilon+\sqrt{\epsilon N})s^2$。

定义
\[
 w=\sqrt\lambda\,p(R/\lambda)\,\theta(a_R-b_*).
\]
$p$ 在 $[0,1/2]$ 为零、在 $[1,\infty)$ 为一，$\theta$ 在 $[-1,1]$ 为一、$[-2,2]$ 外为零，均取固定光滑截断。$Dp$ 项由 $\gamma=1$ 的区间覆盖，$D\theta$ 项在 $R\ge\lambda/2$ 由 (2) 控制。故
\[
 \int_Q\chi^2|D w|^2\le C(1+\epsilon+\sqrt{\epsilon N})s^2 .
\]
但 (5)–(7) 保证中间半段固定正比例时间层在 $B$ 内两块固定正比例集上 $w$ 取值 $0,\sqrt\lambda$。二维 Poincaré 下界 $cL\lambda=cNs^2$ 矛盾。先固定 $\epsilon$ 足小，再取 $N$ 足大，最后确定 (4) 的常数和足够小的 $s$。

代回 $\lambda$ 得 $\ell s\Delta\le C(A_J+\mathfrak F_J+s^2)$。于是 [R4-L §§2–3](R4-L.md) 的时间平移积分和单连通域弧链直接适用，角控制测度取 $A\,dv\,dz+d\mathfrak F$ 的角投影。这里取 $L\asymp s^2/\lambda$ 很关键。若整段 $J$ 上只知道 $\mathfrak F_J=o(\ell\lambda)$，未必可在一维时间均值上用小振荡指数估计。

**与原有结果的界限。** 若强行仅保留任意 $H^{1/2}$ 的方向原函数，窗口可能在部分标号贴零。将它强逼近并不能不加说明地移入原始通量配对，因为相应测试的 $W^{1,2}$ 范数可能无界。上面保留了真空分解已经给出的次对数径向条件。

## 2　只对一次三维有符号平均作检查

回到 [主攻 R8-F (48)、(52)、(54)–(57)](../OP56-025-GPT标准轮-20261227/R8-F.md) 的真空分解，其 $f_*$ 满足 §1 的全部原函数要求。下文在原底坐标 $x$ 中计算，$E_{ij}$ 为 (48) 的准确带符号二次源，乘统一内盘截断。取非负单位质量光滑径向核 $\eta$ 支在三维单位球，$\eta_r(x)=r^{-3}\eta(x/r)$。定义底面张量
\[
                      P_{ij}(x)=\int_0^{r_*}\eta_r*E_{ij}(r,x)\,dr .       \tag{9}
\]
这是 $L^1$ 函数，先卷积再积深度，最后才取绝对值。在有限个内盘上作此检验即可。

**命题。** 若 $P_{ij}\in L\log L$，则 §1 的无权结论成立。也可换成 $P_{ij}$ 属局部实 Hardy 空间 $h^1$，只在稍大所需底盘上要求。均不要求体内二次源具任何径向对数矩，亦不用对 $T_r$ 增加对数。对 $P_{ij}$ 的两个充分条件均可仅用于 (52) 中实际被 $\mathcal M_0$ 收缩的输入。

**证明。** (55) 的和在 $L^1$ 误差意义下恰等于
\[
                   \sum_{j\ge j_0}
       [\Delta_j\mathcal M_0(p(x),D) P](x),                       \tag{10}
\]
仍先作卷积再冻结输出参数 $p(x)=z_0(x)$。确实记 $d=2^{-j}$，固定 $r$，原输入乘子与 (10) 相差的因子为
\[
                    h_j(r)-\widehat\eta(r\xi),\qquad |\xi|\asymp 1/d .
\]
若 $r\le d$，则 $h_j=1$，在重标到单位频带后此差及任意固定有限阶导数均为 $O(r/d)$。若 $r>2d$，则 $h_j=0$，差及同样导数为 $O_N((d/r)^N)$。中间有限个带以常数控制。故各带绝对卷积核分别有上述常数乘 $C d^{-3}(1+|x|/d)^{-5}$ 的上界，参数一致。先代入输出点参数，再取绝对值核上界仍成立。对 $j$、$r$ 求和与积分即得总 $L^1$ 误差 $\lesssim\int|E|$。此步适用于任意有限带和，并给出误差的 $L^1$ 强收敛。

再将参数在其紧值域附近光滑延拓并乘截断，在参数上取 Fourier 级数。得到系数 $e^{in\cdot p(x)}$ 乘常系数零阶乘子，后者任意固定阶符号半范数为 $O_M((1+|n|)^{-M})$。每个常系数乘子连同 (10) 的有限带截断均具相同衰减的弱 $(1,1)$ 和强 $(2,2)$ 算子界，直接用环带核与 Calderón–Zygmund 定理。故在内盘从 $L\log L$ 到 $L^1$ 一致有界，先将输入 Luxemburg 范数归一，逐高度将输入按大小截断，对大部用弱 $(1,1)$、小部用强 $(2,2)$ 后积分即可。局部 $h^1$ 版本同理用标准原子估计，零均值小原子在原球外用一阶核差，单位尺度原子在内盘仅用 $L^2$ 即可。先取稠密的光滑输入，后统一逼近，得强收敛。盘外输入因固定空间余量只用 $L^1$。因此 R8-F (55) 之和在局部 $L^1$，(57) 给出 (1)，证毕。

这个检验消去了原分解逐带计费的一个障碍。例如 $E(r,x)=a(r)e(x)$ 中 $a\in L^1,\ e$ 有界紧支时，(9) 有界，即使 $\int |a(r)||\log r|\,dr$ 发散。这里仅说明两个解析条件的差别。不能由此构造非仿射真空弱出口。

## 3　仅凭通量的粗范数，(10) 的测度性确实不自动成立

下面给一个定系数解析模型，展示为何 (48) 的 $U\in L^2$、$E=\operatorname{div}U\in L^1$、$U^r=0$ 仍不足以把 (55) 之和变成测度。取 $\mathbb R^3_x$，$\mathcal M_0=(\xi_1^2-\xi_2^2)/|\xi|^2$，为二维屏幕迹零乘子的一分量。令 $\eta$ 同 (9)，$a$ 非负光滑支在 $(1,2)$、积分一。

按充分大的整数 $k$ 分组，取
\[
  r_k=2^{-k^2},\quad d_k=r_k^{4/5},\quad
  N_k=r_k^{-2},\quad m_k=r_k^2/k^2 .
\]
在同一内紧盘中放互不相交的 $N_k$ 个半径 $3d_k$ 的球，每一组均如此，组间也不交。可将一组放入边长 $C N_k^{1/3}d_k$ 的立方体，各组边长可和。以下用每球中心的局部坐标，组下标暂略。置
\[
 E^{(b)}(r,x)=\frac m{r_k} a(r/r_k)(\eta_{r_k}(x)-\eta_{d_k}(x)),\qquad
 U^{(b)}=(0,\nabla_x\Delta_x^{-1} E^{(b)}).
\]
总源和通量按球求和。径向空间源总积分为零，所以 Newton 势的梯度在 $|x|>d_k$ 严格为零。按缩放
\[
 \int |E^{(b)}|\lesssim m,\qquad
 \int |U^{(b)}|^2\lesssim m^2/r_k^2 .
\]
总和分别由 $\sum k^{-2},\sum k^{-4}$ 控制，正深内紧处光滑。对 (9) 而言，每球仍为径向零总荷，内正荷 $m$ 在 $3r_k$ 内，外负荷密度 $\lesssim m/d_k^3$。故 $\mathcal M_0 P^{(b)}$ 支在 $2d_k$ 内。在 $4r_k<|x|<c d_k$ 且 $|x_1^2-x_2^2|\ge |x|^2/3$ 的固定角扇，Newton 势的两个二阶导数之差绝对值 $\gtrsim m/|x|^3$，由 Gauss 球面积分公式和取 $c$ 足小即得。各球互不干扰。

因此内紧盘上全部这些球内部的变差至少
\[
                    c\sum_k N_km_k\log(d_k/r_k)=\infty.
\]
低频截断只添局部 $L^1$，§2 的误差也在 $L^1$。所以原 (55) 型级数在这个模型中确实不是测度。使用半阶粗界也不够，因 $P=\operatorname{div}_x\int\eta_r*U^{\rm tan}(r)\,dr$，Plancherel、Cauchy 和 $\int|\widehat\eta(r\xi)|^2dr\lesssim |\xi|^{-1}$ 给 $P\in H^{-1/2}$。这不是真空几何反例，未让 $U$ 来自同一真空度量。仍应另寻真空二次项之间的抵消，或直接控制实际窗口配对而绕开测度性。

## 4　较强的模型。任取方向原函数也救不回测度性

取 $Y=\partial_v$，改以 $z\in\mathbb R^2$ 的角分量造原子，所有量在时间内带独立于 $v$。本节记
\[
 \rho=2^{-k^2},\quad d=\rho^{3/4},\quad n=\rho^{-1},\quad m=\rho/k^2 .
\]
每组 $n$ 个半径 $3d$ 的角圆盘，置于同一内紧盘，所有组和所有圆盘不交，因 $\sum \sqrt n\,d<\infty$。在每盘以盘心为原点，取二维光滑径向单位质量核 $\zeta_\rho,\zeta_d$，支于相应半径内，记
\[
 S=\zeta_\rho-\zeta_d,\quad b=\nabla_z\Delta_z^{-1} S,\quad
 q=\partial_1 b_1-\partial_2 b_2 .
\]
两者都支在 $|z|\le d$，$|\nabla^j b|\lesssim_j (|z|+\rho)^{-1-j}$，且
\[
 \int |b|^2\lesssim 1+\log(d/\rho),\quad
 \int |Db|^2\lesssim \rho^{-2},\quad
 \int|q|\gtrsim\log(d/\rho).
\]
最后一式直接在 $2\rho<|z|<c d$ 使用二维 Newton 势及扇形。

取光滑 $H$，在 $[0,1]$ 为一，$[2,\infty)$ 为零，$\int_0^\infty H=0$。写 $a=-H'$，$A(t)=\int_0^t H$。定义三维底面上方的两组通量，所缺分量全为零，
\[
 \begin{split}
 U^{z}&=(m/\rho)a(r/\rho)b, \qquad
 E=\operatorname{div}U=(m/\rho)a(r/\rho)S,\\
 T^r&=m H(r/\rho)q,\qquad
 T^z=(U^1,-U^2),\qquad \operatorname{div}T=0 .                  \tag{11}
 \end{split}
\]
两个通量都是连续 $W^{1,2}$ 场的一阶导数组合。具体取
$h=m H(r/\rho)b,\ C=m\rho A(r/\rho)q$，便有 $U^z=-\partial_r h,\ T^r=\partial_r C=\partial_1 h_1-\partial_2 h_2,\ C_0=0$。所有原子相加时 $\|h\|_\infty+\|C\|_\infty\lesssim m/\rho=1/k^2$ 对每个单盘成立，故连续到顶。每盘
\[
 \int (|Dh|^2+|DC|^2)\lesssim \frac{m^2}{\rho}(1+\log(d/\rho)),\qquad
 \int |E|\lesssim m .
\]
乘 $n$ 后均可和。若还要有逐点二次源粗上界，可加两个标量场
\[
 w_l=\sqrt{m\rho}\,\psi(r/\rho)\,l^{-1}\chi(z/l),\qquad l=\rho,d ,
\]
其中 $\psi$ 紧支在 $(1/2,3)$、导数在 $[1,2]$ 恒为一，$\chi$ 为支在二倍盘且原盘为一的截断。则 $|E|\lesssim\sum_l |\partial_r w_l|^2$，每盘 $\int |Dw_l|^2\lesssim m$，$\|w_l\|_\infty\lesssim 1/k$。这些场也连续 $W^{1,2}$，正深内光滑。

正 $r$ 迹 $\mathcal K$ 在每个开圆盘内部就是 $m q$，在整个底盘是分布 $\partial_1 h_1(0)-\partial_2 h_2(0)\in H^{-1/2}$。由 (11) 即有该迹，亦由 $h$ 连续取分布极限。它在任一共同内时间段都**不能**表示成 $\partial_v f+\mathcal W$，即使只要求 $f\in L^1_{\rm loc}$、$\mathcal W$ 为局部有限测度。否则以积分为一的光滑紧支时间函数测之，角盘上得到有限测度，但各圆盘内部变差相加至少
\[
                    c\sum_k n m\log(d/\rho)=\infty.
\]
对 (55) 的同一迹零屏幕分量，二维纯角频率下其主符号正是 $q$ 对 $S$ 的乘子。用 (9) 时积分 $\int a=1$、每个内部团半径仅从 $\rho$ 扩为 $3\rho$，外团密度仍至多 $C/d^2$。因此该分量的同一非测度障碍在 (10) 中也存在。时间截断后内带离截断有正距，多出的核误差在内盘有界。

这个例子同时满足了通量散度、半阶迹、连续的一阶能量输入、粗二次源大小等条件。它没有实现真空动量约束 (49)，更没有从单一度量得到这套通量。故只能排除仅凭这些粗条件自动取得 (1) 的证明，不能据它否定真空无权端点。与 §3 相比，它还排除了靠更换半阶方向原函数解决粗模型的可能性。
