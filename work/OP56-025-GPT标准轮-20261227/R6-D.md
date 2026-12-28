# OP56-025 第六轮 D 席 · 四维容量集中与真空联络

2026-12-27 06:57:54 UTC 接手，按 R6-全局审视及席位说明的当前调度，预计本轮至 07:59 UTC。目标是在 R5-L §§3–5 的 C⁰ 趋平及 $W^{1,2}$ 有界假设下去掉联络物理部分的容量例外，检验相应真空反例或传递到延续。题目范围和泛型约定依 R1，研究中出现的局部课题都不改变本题量词。


## 1. 第一种容量障碍确实发生于近真空，而不只是抽象 $L^2$ 函数

在时空盒内取 $r=|y|$，$y=(x_1,x_2)$，另两坐标 $t,z$。取光滑 $\psi$，在 $[0,1]$ 为零，在 $[2,\infty)$ 为一。令 $a\downarrow0$，$\rho=\exp(-1/a^2)$，
\[
   g_a=-dt^2+dz^2+dr^2+f_a(r)^2d\theta^2,\qquad
   f_a(r)=r(1-a\psi(r/\rho)).
 \tag{1}
\]
每个 $g_a$ 光滑，$\|g_a-\eta\|_\infty\lesssim a$，$\|\partial g_a\|_2\asymp1$，$\|\mathrm{Ric}(g_a)\|_{L^1}\lesssim a$。后者因唯一曲率为 $-f_a''/f_a$，仅在 $\rho\le r\le 2\rho$，密度为 $f_a$。$r\ge 2\rho$ 的环上是平坦锥，笛卡尔坐标的角度量变化 $O(a)$ 造成平方能量 $a^2\,dr/r$。支持这个能量大部分的管 $r<\sqrt \rho$ 具有趋零的四维 $W^{1,2}$ 容量，使用对数横截断即可（环外的光滑截断可任取），平方能量的任意比例都可用 $r<\rho^\alpha$、小固定 $\alpha$ 取得。这不是光滑真空反例，核心有非零真实应力。

这里连物理投影也不强趋零。取固定内截断 $\chi\ge0$，内小柱为一，$\mathcal P$ 按 R5-L §5 的一形式脚无散投影。$R_{\rm lin}$ 为平背景标量曲率线性化。则
\[
 \|R_{\rm lin}(\chi(g_a-\eta))\|_{\dot H^{-1}}
       \lesssim \|\mathcal P(\chi\Gamma(g_a))\|_2+O(a).
\]
这是因为线性 Ricci 由联络外微分缩并，$I-\mathcal P$ 为纯导数，替换线性联络误差 $O(a)$。左边有固定正下界。对 $r>2\rho$，写 $h=g_a-\eta=c(e_\theta\otimes e_\theta)$，$c=(1-a)^2-1$，横向 $\operatorname{div}h-d\,\operatorname{tr}h=-c\,dr/r$。取支在内柱的标量测试，在 $t,z$ 乘固定非负紧支函数，在半径 $2\rho\le r\le c_0$ 取 $a\log(c_0/r)$，内外光滑衔接到常数和零。其梯度平方积分一致有界，与 $R_{\rm lin}$ 的配对主项为非零常数乘 $a c\log(c_0/\rho)$。故 (24) 的例外集不能仅用 $\mathrm{Ric}$ 的小 $L^1$ 余量去掉。

该例同时排除两种直接论证。第一，所有用光滑固定系数与 $h\,\mathrm{Ric}$ 的弱零恒等式都成立；任何仅由这类二次极限恒等式推出强收敛的论证会被 (1) 否定。第二，零阶乘子 $\Delta_{\rm Euc}^{-1}R_{\rm lin}$ 作用到一致小的 $h$，其值在芯部可达 $a\log(1/\rho)$；与非线性 $L^1$ 余项的乘积不能仅按 $L^\infty$ 小量支付。用截断高值处的办法会丢失大部分梯度能量。这正是四维余维二问题。真正真空必须进一步使用方程的精确性、时间传播、环上的旋转拓扑或者曲率张量的分量约束。


## 2. R5-L 时钟的无低 lapse 损失界

沿 R5-L §§3–4，在真空 $g$ 的近欧时空盒内取极大乘积图 $\mathcal S$。以下 $V=\partial_z$ 为额外平直维，$z$ 在图上调和。$\mathfrak N$ 是其未来单位法向，$w=g(\mathfrak N,V)>0$，$H=\sqrt{1+w^2}$，$n=w/H$；$\mathcal K$ 为图的二基形式，$N$ 是物理时钟 $\tau$ 的未来单位法向，$K$ 为其切片二基形式。用
\[
 \Delta_\mathcal S w=w|\mathcal K|^2,\quad
 |\nabla w|^2\le\tfrac34 H^2 |\mathcal K|^2,\quad
 dV_g=w\,dA,\qquad \mathcal K_{ab}=H K_{ab}.
\]
原图侧壁 $w=0$，图外法向 $\nu$ 有 $\partial_\nu z=0,\partial_\nu w\le0$。取
\[
 f(w)=1-H^{-2e}+\delta w\,\chi(w),\qquad0<e<1/6 ,
\]
$\chi$ 在 $[0,1/2]$ 为一，$[1,\infty)$ 为零，$\delta>0$ 固定充分小。在 $[1/2,1]$，新增项的 Laplace 能以原 R5-L (21) 严格控制；$w\le1/2$ 时直接多一项 $\delta w|\mathcal K|^2$。对 $0\le\phi(z)$ 光滑紧内支，
\[
 \int_{\mathcal S}\phi\,\Delta f
       \le\int_{\mathcal S}\phi''H^2 f\,dA ,
\]
边界项的有利号允许舍掉。由 R5-L (20)，在中央内盒有
\[
 \int_{\rm inner}|K|^2\,dV_g\le C .
 \tag{2}
\]
因为 $w\le1/2$ 用新项，$w>1/2$ 时原权 $n^3H^{1-2e}$ 已有正下界。尺度 $r$ 下右侧为 $C r^2$。对加速度 $a$ 的 $\mathcal K_{aE}=nH^2 a_a$ 代入只给小 $w$ 时的 $n^2|a|^2$，原 (21) 的 $|\nabla w|^2$ 还给 $n |a|^2$，尚非无权。

若 $g_j\to\eta$ 一致且 $\|\partial g_j\|_2\le C$，(2) 可用于逐子列提取弱极限。对任一 $\epsilon>0$，在 $w_j\ge\epsilon$ 的区域所需 $\int |K_j|^2$ 已由 R5-L (23) 的强收敛控制。小 $w$ 项的余量恰是侧边上 $\int\phi\,\partial_\nu w$ 是否在极限有亏损。对 $f'(0)=0$ 的逼近可令 $f\sim w^{1+\epsilon}$，使相应的轻权 $n^\epsilon|K|^2$ 和 $n^\epsilon|a|^2$ 都无集中。详细地，小区
\[
 \Delta w^{1+\epsilon}
  =(1+\epsilon)w^{1+\epsilon}|\mathcal K|^2+
      \epsilon(1+\epsilon)w^{-1+\epsilon}|\nabla w|^2
\]
而 $|\nabla w|^2/H^2=n^2H^4|a|^2+H^2\Theta^2$，中区以小常数加入原有正式，侧界导数为零，R5-L §4 的等式极限仍成立。这不能直接令 $\epsilon\downarrow0$，第二个系数正好失去一阶。

有一个确切的边界表达式。侧壁作原时空二球截面乘 $z$，取物理未来法向 $T$ 及外向空间法向 $E$，独立于 $z$。令
$\mathfrak N=\cosh\theta\,T+\sinh\theta\,E$，
$\nu=\sinh\theta\,T+\cosh\theta\,E$。则
\[
 \partial_\nu w=\mathcal K(\nu,V)=\partial_z\theta .
 \tag{3}
\]
所以每根侧边轨道的相对快度单调不增。要取得上述无低 lapse 损失的**强**收敛，已足够证明 $\theta_j$ 在侧边对 $z$ 导数的分布收敛，或对非负 $\phi$ 的适当单侧不等式。注意 (2) 的弱有界性并不需要这一步。


## 3. 一个真四维双偏振的模型结论

### 3.1 结论

先独立处理最接近 (1) 的真空模型。使用笛卡尔 $y=(x_1,x_2)$、横向极坐标 $r,\theta$ 和 $t,z$。在固定柱 $|t|,|z|<2,\ r<2$ 上取光滑真空度量
\[
 g=e^{2(\gamma-\psi)}(-dt^2+dr^2)
      +e^{2\psi}(dz+\omega\,d\theta)^2
      +r^2 e^{-2\psi}d\theta^2 ,
 \tag{4}
\]
系数只依 $t,r$，轴光滑，尤其 $\omega=O(r^2)$，$\gamma(t,0)=0$。实际长度可一致重标。设 $\|g-\eta\|_\infty=\epsilon\to0$（由笛卡尔分量定义），$\|\partial g\|_{L^2}\le C$。则对内柱光滑紧支截断 $b$，有
\[
 \|\mathcal P(b\Gamma(g))\|_2\ \lesssim_b\ \sqrt\epsilon .
 \tag{5}
\]
无需删掉任何容量小集。尤其 (1) 型近真空不能保持在此类实际真空演化中。这里考察的是四维时空内有真正余维二轴的例子，不主张一般集中集具有 (4) 的对称性。

### 3.2 降维和能量

给出所用约化的推导。二维底度量为 $e^{2l}\eta_2$，$l=\gamma-\psi$，$\eta_2=-dt^2+dr^2$；纤维矩阵 $G$ 按 $(z,\theta)$ 排序，$\det G=r^2$，令 $A_a=G^{-1}\partial_aG$。由块对角 Christoffel，混合非零项为 $\Gamma^i_{aj}=(A_a)^i{}_j/2$，$\Gamma^a_{ij}=-\tfrac12 e^{-2l}\eta_2^{ab}\partial_bG_{ij}$。纤维和底的真空方程分别给
\[
  \partial_t(r A_t)-\partial_r(r A_r)=0,\quad
  0=\mathrm{Ric}_{ab}^{(2)}
        -\nabla^{(2)}_a\partial_b\log r-\tfrac14\operatorname{tr}(A_aA_b).
 \tag{6}
\]
其中 $\mathrm{Ric}^{(2)}$ 正比于底度量。$A_a{}^\theta{}_z=e^{4\psi}\omega_a/r^2$，$A_a{}^z{}_z=2\psi_a-\omega A_a{}^\theta{}_z$。故可置
\[
 X_t=\tfrac12 e^{4\psi}\omega_r/r,\qquad
 X_r=\tfrac12 e^{4\psi}\omega_t/r .
\]
由 (6) 得到 $U=(\psi,X)$ 满足二维空间径向波映射
\[
 \begin{aligned}
 \psi_{tt}-\psi_{rr}-r^{-1}\psi_r
       &=-2e^{-4\psi}(X_t^2-X_r^2),\\
 X_{tt}-X_{rr}-r^{-1}X_r&=4(\psi_tX_t-\psi_rX_r).
 \end{aligned}                                                     \tag{7}
\]
第二式用 $\omega_{tr}=\omega_{rt}$。目标度量 $d\psi^2+e^{-4\psi}dX^2$，下文尖括号、内在模用于此度量，不需 $X$ 零阶有界。底方程的 $tt+rr$ 及 $tr$ 给
\[
 \gamma_r=e=r(|U_t|^2+|U_r|^2),\qquad
 \gamma_t=m=2r\langle U_t,U_r\rangle .
 \tag{8}
\]
例如在剪切后的纤维基底，$A_a$ 两个对角元为 $2\psi_a,2\partial_a\log r-2\psi_a$，非对角对迹的交叉贡献为 $2 e^{4\psi}\omega_a\omega_b/r^2$，代入即得。由 $g$ 一致接近可知 $|\gamma|+|\psi|+|\omega/r|\le C\epsilon$，故
\[
 E=\sup_{|t|\le3/2}\int_0^{3/2} e(t,r)\,dr\le C\epsilon.
\]
特别欧氏与目标模有统一可比性。仅有 (8) 的正号并不足以阻止 $\gamma(t,r)$ 在极细小轴环之外就达到 $\epsilon$ 的情形。

### 3.3 积分的局部能量

证明存在固定 $d\in(0,1)$，使
\[
 \int_{-1}^1\int_0^1 r^{-d}e(t,r)\,dr\,dt\le C E .
 \tag{9}
\]
这是用演化排除锥型聚集的关键。取 $R\in[1,3/2]$ 使 $\int_{-1}^1 e(t,R)\,dt\lesssim E$。所有积分在 $|t|\le1,\ 0<r<R$。令
$T=\iint r^{1-d}|U_t|^2$、$S=\iint r^{1-d}|U_r|^2$。
由 (7) 有
$\partial_t m-\partial_r e=|U_r|^2-|U_t|^2$。
以 $r^{1-d}$ 测试、边缘用 $|m|\le e$，得
\[
           (2-d)T\le dS+C E .                                   \tag{10}
\]
为控制径向梯度，不在原点用 $U$ 的值。对坐标分量写 $U_{tt}-r^{-1}\partial_r(r U_r)=F,\ |F|\le C e/r$，定义
\[
       V(t,r)=\int_0^r \rho\, U_t(t,\rho)\,d\rho,\qquad
       rU_r=\partial_t V-\int_0^r\rho F(t,\rho)\,d\rho .
\]
用普通欧氏 $U_r\,r^{-d}$ 配对。时间分部后再径向分部，主项为
\[
 \iint r^{1-d}|U_t|_{\rm Euc}^2
    -d\iint r^{-1-d} V\cdot U_t .
\]
时间边缘由 $|V|\lesssim r\sqrt E$ 及 Cauchy 至多 $C E$；径向边缘用 $R$ 的选取同样。交叉项由 Hardy
$\iint r^{-3-d}|V|^2\le C\iint r^{1-d}|U_t|_{\rm Euc}^2$
至多 $C d T$，常数在 $0<d\le1/2$ 统一。此 Hardy 由对 $r^{-2-d}$ 分部即得。余项至多
\[
 C\sqrt S\left(\iint r^{-1-d}\gamma^2\right)^{1/2}
      \le C\sqrt{E/d}\ \sqrt S\sqrt{S+T}.
\]
最后一式按 $r^{-d}$ 分部并用 $\gamma_r=e$、$0\le\gamma\le E$。故 $S\le C T+C E+C\sqrt{E/d}(T+S)$，先选 $d$ 小使 (10) 的 $d S$ 可吸收，再选 $\epsilon$ 小，即得 (9)。论证未使用波映射的高阶散射理论或 $X$ 的一致有界性。

### 3.4 物理联络

由 (9) 还有
\[
             \iint_{|t|,r\le1}\gamma^2\,dr\,dt/r\le C E^2 .
 \tag{11}
\]
在内柱按笛卡尔分量展开一次
\[
 g-\eta= 2\gamma(-dt^2+dr^2)+h_{\psi,\omega}+h_{\rm err}.
\]
$h_{\psi,\omega}=-2\psi(-dt^2+dy^2)+2\psi dz^2+\omega(dz\otimes d\theta+d\theta\otimes dz)$。其梯度 $L^2$ 至多 $C\sqrt E$。对 $\omega$ 先由 (8) 得 $\int|\partial\omega|^2/r\lesssim E$，再由 $\omega(t,0)=0$ 与分部得 $\int\omega^2/r^3\lesssim\int|\partial_r\omega|^2/r$。非线性余项的梯度至多 $C\epsilon(\|\partial g\|_2+\sqrt E+E)$，因为径向、时间导数只须在参数链式中多一个 $O(\epsilon)$，角基微分多出 $1/r$ 时只涉及 $\gamma$、$\omega/r$ 的项，分别用 (11) 和上式。精确地，先将 $e^{-2\psi}(dr^2+r^2d\theta^2)$ 合在一起，避免错误的 $|\psi|/r$ 估计。

剩下的 $h_\gamma=2\gamma(-dt^2+dr^2)$ 并不能直接声称梯度强收敛。用联络无散投影恒等式
$\|\mathcal P A\|_2\simeq\|d A\|_{\dot H^{-1}(\mathbb R^4)}$。
对 $\Gamma^{\rm lin}(h_\gamma)$ 取外微分正是线性 Riemann。计算二维底与半径 $r$ 的圆翘积（或直接在笛卡尔中微分），在正交架 $t,r,e_\theta,z$ 中只有底曲率 $\pm(\gamma_{tt}-\gamma_{rr})$ 和含两个 $e_\theta$ 的混合曲率，后者上界 $C|\partial\gamma|/r$；轴光滑不产生边界测度。由 (8)、(10) 前的恒等式，全部分量由 $C e/r$ 支配。对任意内支测试 $v$，
\[
 \int |v| e/r\,d^4x
   =\int |v|\,\partial_r\gamma\,dr\,dt\,d\theta\,dz
   \le C\left(\iint\gamma^2/r\right)^{1/2}\|\partial v\|_2
   \lesssim E\|\partial v\|_2 .
\]
角依赖不妨碍此正测度支配。截断导数乘一次联络在 $\dot H^{-1}$ 中由 $h_\gamma$ 零阶 $O(E)$ 控制。最后以 $\Gamma^{\rm lin}(g-\eta)$ 代替 $\Gamma(g)$ 只需 $C\epsilon\|\partial g\|_2$。这证明 (5)，其中潜在的锥角部分甚至有 $CE$ 的物理投影界。


## 4. 侧通量的强辨识

### 4.1 命题

下面解决 §2 留下的边界通量问题。保留 R5-L 定理 3 的构造，允许中心时刻 $s$、半径 $R$、柱长参数 $A$ 在固定小范围内选取。$b_\pm$ 始终取 (18) 的解，球为 $B_R$，边值为 $s$，常均曲率绝对值固定 $M$。物理时间上下界略增，始终在原真空盒内部。平直参考值可固定 $s=0,R=1$。

**命题。** 在 $g_j$ 一致趋平直的前提下，可选 $s_j\to0,R_j\to1,A_j\in[A_0,2A_0]$，满足 (20) 的统一上界，且在任一严格内部的侧段，
\[
                  \int |\theta_j-\theta_{*,A_j}|^2\,d\omega\,dz\to0 .
 \tag{12}
\]
这里 $\theta$ 是 (3) 的侧边快度，$\omega$ 是球面变量，$\theta_{*,A}$ 是平直参考图相应值，由旋转对称只依 $A,z$。可用相对坐标 $z/A$ 统一表示内段。若还有 $\int|\partial g_j|^2\le C$，则原时空内盒的 $K_j$（物理 $N^\perp$ 正交架分量）无任何低 lapse 权强 $L^2$ 收敛至平直参考值。$A_j$ 取收敛子列。边界辨识只需 $C^0$ 趋平直，未用统一边界斜率或联络迹。

核心是将**用于比较的有限位移**和**测量面积的微分方向**分开。前者略偏类时以控制次序，后者略偏类空以在过渡带保持非负。以下先固定 $A$ 写 $z$，参数联合选择在 §4.5。

### 4.2 辅助图及正面积微分

取 $\sigma=\pm1$，$I$ 为内闭侧段，$0\le\psi\le1$ 是关于 $z$ 的光滑内支函数，在 $I$ 上为一。必要时用 $z/A$ 的函数。辅助图两端固定为球 $B_R$、边值 $s$ 的 $b_\pm$，在中间把定义域侧半径和边值改为
\[
          r=R-b\psi(z),\qquad t=s-\sigma\lambda\psi(z),
                \qquad 0<b<\lambda\ll1 .
 \tag{13}
\]
$r=|x|$。仅在 $b/\lambda$ 离开 0、1 的固定闭区间工作，参数小于依赖 $\psi$ 的常数。记最大四维体积 $V_{j,s,R,\sigma}(\lambda,b)$。

对每个固定光滑 $g_j$，(13) 有最大图，内光滑严格类空，且在开侧面光滑严格类空。这里不要求辅助图随 $z$ 单调。说明所需正则性与 R5-L §§3.1–2 的关系。侧面数据斜率很小。侧端跨面的无因果联系在 $\psi=0$ 处由端盘投影论证，在 $\psi\ne0$ 处由离柱端的固定 $z$ 距离及 $g_j$ 的一致近似。具体地，若此距离为 $d>0$ 以上，端盘上 $|x|=r'$ 的点与侧点时间差至多 $(1+C\epsilon_j)(R-r')+\lambda$，空间距离至少 $\sqrt{((R-r'-b)_+)^2+d^2}$。同端盘内的时序关系照原证排除，异端盘由 $A$ 充分大。故最大化和无内部零弦给内部正则性。开侧面用同一零法线小领障碍。将整个光滑侧面连同两端作初始截面，在 $\psi=0$ 的两端，向内零法线 $z$ 恒定，所以领的端面就在给定端盘的坐标面上。沿端面用端盘严格类空性使障碍压在端盘上方或下方，可将 R5-L §3.2 的 $a_0$ 再缩小。内沿由严格类空和无零弦给严格间隔。由此在开侧面紧子段得到所需的光滑性。若只用端盘在开盘的正则性，端盘到侧圈的严格类空性先用同一领障碍取得。

取固定 $c>1$，沿参数方向 $D=-\partial_\lambda-c\partial_b$ 微扰，侧点位移为
\[
                 X=\psi(z)(\sigma\partial_t+c\partial_r).
\]
仅需一个下方向导数。用支在光滑开侧领内的变形推送任一最大图，因该固定图在此有严格余量，小变形可行。极大性和一次变分给
\[
       \liminf_{u\downarrow0}\frac{V_j(\lambda-u,b-cu)-V_j(\lambda,b)}u
            \ \ge \int_{\rm side}\langle X,\nu\rangle\,dA_{\partial}.
 \tag{14}
\]
$\nu$ 是辅助图的外单位伴法向。只要 $\lambda,b$ 足够小、$j$ 足够大，右端在侧面逐点非负。理由是 $\sigma\partial_t+c\partial_r$ 在侧面法向二平面中的投影严格类空且外向，由平直 $\lambda=b=0$ 时的正余量 $c^2-1$ 和紧性可知。这与 $\nu$ 的快度无关。

$V_j$ 对这条线连续。上半连续性由图的紧性和面积上半连续性，下半连续性可用同一开侧领推送。故沿 $D$ 单调，分布导数为正测度，在 Lebesgue 几乎处处其密度给 (14) 左边。等价地，沿 $D$ 的非负差商下极限（只取趋零的有理步或 $1/k$ 亦可）为右边的可测上界，积分时由 Fatou 直接以分布导数支付。

### 4.3 平台上比较两张图

记基准图为球 $B_{R-b}$、侧时刻 $s-\sigma\lambda$ 的原构造，快度记 $\theta_B$。它也有自己的两张 CMC 端盘。先取 $\sigma=+1$。辅助图在较小球的边界，即 $r=R-b$，时间值至少 $s-\lambda$。这是由每条同 $z$ 的半径段上斜率至多 $1+C\epsilon_j$，且 $\lambda>(1+C\epsilon_j)b$。端盘同理在较小球的边界严格有序，在整个球有序由 (18) 的极大图比较得到。确实限制到子球仍最大化，取最大与最小后仍是各自边值的最大图，内接触的强比较排除反序。辅助图限制到小柱，同样可用最大最小比较，故时间值处处不小于基准图。$\sigma=-1$ 时两者次序反向。

在 $I$ 上两张图有相同侧面，外向时间斜率因而满足 $\sigma\theta_{\rm aux}\le\sigma\theta_B$。快度与坐标外向时间斜率有相同单调性，直接将 $\partial_r+T_r\partial_t$ 投影到侧面法平面即得。按 (3) 的记号，平直下
\[
 \langle\sigma\partial_t+c\partial_r,\nu\rangle
      =c\cosh\theta_{\rm aux}-\sigma\sinh\theta_{\rm aux}
      \ge e^{-\sigma\theta_{\rm aux}}+(c-1)\cosh\theta_{\rm aux}.
\]
度量误差至多 $C_c\epsilon_j\cosh\theta_{\rm aux}$，由最后的余量吸收。平台的侧面积元为 $(1+O(\epsilon_j))(R-b)^2d\omega\,dz$。结合 (14) 和坡段非负，得
\[
      D_{\rm low}V_j(\lambda,b)\ge (1-C\epsilon_j)(R-b)^2
                 \int_{I\times S^2} e^{-\sigma\theta_B}\,d\omega\,dz .
 \tag{15}
\]
不要求辅助图唯一，也不要求端盘随半径可微。此处只对固定辅助端盘改变两个独立的侧边参数。式 (15) 对每一种基准图的选择同时成立。


### 4.4 极限辨识

固定辅助的 $s,R,A,\lambda,b$，$V_j$ 收敛到平直辅助值 $V_*$。R5-L §4.1 的变边值取大、取小证明原样适用。平直参考图在侧内段随 $R,A$ 在紧区间变化有统一的严格余量，且
\[
\begin{split}
 V_{*,s,R,\sigma}(\lambda,b)
   =V_{*,s,R}(0,0)+R^2\int \psi
       (\sigma\lambda\sinh\theta_{*,R,A}-b\cosh\theta_{*,R,A})
           \,d\omega\,dz+o(\lambda+b).
\end{split}                                                        \tag{16}
\]
这里 $\theta_{*,R,A}$ 对应半径 $R$ 的平直原图。说明余项。只在 $\psi$ 的支撑附近把未扰动图推送，反向把扰动图拉回，求体积差。两端完全不动。在这片紧侧领，两列图光滑收敛到同一严格类空平直图，故两个一次变分一致给 (16)。为核实侧领收敛，先用平直唯一性、紧性得一致收敛；在上述小领的固定内沿由极限严格类空有统一的零障碍间隔，端盘在平直下显式且有严格余量，故 §4.2 障碍在侧边给一致余量。若有无界倾角，内极限或距侧边尺度放大后的半空间极限产生零弦，与严格类空或领障碍矛盾，正如 R5-L §3.2。于是侧领上的通常一致椭圆估计给所述收敛。这一论证只需平直扰动图及平直未扰动图，不要求 $g_j$ 上的一致光滑性。经紧参数子列亦证余项对 $A$ 一致。

现在固定一个小 $h>0$。把基准参数写成 $p=(s',R')$，在 $|s'|<h,\ |R'-1|<h/4$ 上取相似缩放的光滑紧支概率密度 $\Phi_h$。取辅助中心、半径为
\[
        s=4\sigma h,\qquad R=1+2h,\qquad
        \lambda=4h-\sigma s',\quad b=1+2h-R'.
\]
则 $3h<\lambda<5h$，$7h/4<b<9h/4$。两个符号给同一批基准参数。对 (15) 用 $\Phi_h$ 积分。在 $(\lambda,b)$ 中右端的积分上界（指由左端支付的数）为
\[
                \int V_j(\partial_\lambda+c\partial_b)\Phi_h .
 \tag{17}
\]
这里作参数拉回，Jacobian 绝对值为 1。可先固定 $h$ 令 $j\to\infty$，再令 $h\downarrow0$。常数项消失，由 $\|\nabla\Phi_h\|_1=O(1/h)$，(16) 的余项消失，得上界
\[
       \int\psi(z)
                (c\cosh\theta_{*,A}-\sigma\sinh\theta_{*,A})
                                      \,d\omega\,dz.
\]
令 $c\downarrow1$、$\psi$ 从外逼近 $1_I$ 即得 $\int_I e^{-\sigma\theta_{*,A}}$（包括球面积分）。上述有序极限对任意固定有限组内段同时可用。也可再对 $A$ 乘任意有界非负权后积分，因 $V_j$ 有统一上界。若需避免可测选择，(15) 左边由差商给出联合可测上界。端盘只依固定辅助 $R,s,j,\sigma$，与 $A,p$ 无关，$V_j$ 的联合上半连续性由最大图紧性即得。

### 4.5 选择参数并回到物理时空

在相对内段上分割成有限小段 $I$，按分段常数从上逼近 $e^{\sigma\theta_{*,A}}$，允许依赖 $A$。对两个符号的 (15) 加权相加。利用 (17) 的极限和 $R'\to1$，可使
\[
      \int 2(\cosh(\theta_B-\theta_{*,A})-1)\,d\omega\,dz
 \tag{18}
\]
的参数平均任意小，按 $\Phi_h(p)$ 及 $[A_0,2A_0]$ 上均匀概率取平均。精确地可先取分段和 $\psi,c$，再取 $h$，最后取充分大的 $j$；有非负可测上界也满足该结论。内段逐渐扩大，作对角。因 $2(\cosh u-1)\ge u^2$，存在 $p_j$，使一大半 $A$ 对任一基准图均满足 (12) 的趋零要求。再固定此 $p_j$，伸长比较 (20) 给除去小于四分之一测度的 $A$ 外均有统一 $\int H^2dA\le C$（增大绝对常数即可）。取交集得所需 $A_j$。不必把端盘对 $p$ 求导。

(3)、(12) 给侧面积分
\[
          \int \phi(z)\partial_\nu w\,dA_{\partial}
          =-\int \phi'(z)\theta\,dA_{\partial}
          \longrightarrow -\int \phi'(z)\theta_*\,dA_{\partial,*}.
\]
原侧面的面积密度不依赖 $z$。因此 §2 中 $f'(0)=\delta>0$ 的测试改回等式时，整个正二次积分的极限就是平直参考值。另一个体项 $\int \phi'' H^2 f\,dA$ 中 $H^2$ 的常数倍由调和通量守恒删去，余下仅有 $H^{2-2e}$ 和有界小 $w$ 项。依 R5-L §4.2，以正定平方根和物理时空密度换元后辨识弱极限，用总平方范数收敛得强收敛。在任何固定物理内盒，$|K|^2dV_g$ 已由该正二次型一致控制，系数在极限图处连续，故 $K$ 无权强收敛。得证。

此法没有消除 $|a|^2$ 的低 $n$ 损失，也没有处理所有时钟同时相对原坐标极端倾斜的集合。其所得无权结论是各时钟自身的 **空间** 二基形式。与 R5-L §5 的区别是这里不必对 $K$ 删掉容量小集，不得因此直接宣称 $\mathcal P\Gamma$ 已全域强收敛。

记录 07:13 UTC。前段发生一次正常上下文压缩，按现行调度自然时间累计，接续核查 (12) 的应用和未解步骤。


## 5. 无倾角假设的四速度方向 $W^{1,2}$ 界

§4 的无权 $K$ 可把低 lapse 下缺失的加速度换成真正的坐标时空导数界。此段不要求四个方向的独立性。取原坐标下未来时间单位场 $T$，$\|\partial T\|_{\rm Euc}\lesssim|\partial g|$。令
\[
 \gamma=-g(T,N),\quad V=N/\gamma,\qquad
 Y=a+g(T,a)V,\qquad u=\log n .
\]
则 $V$ 有界，$Y\perp T$。在物理内盒中有
\[
             \int (|Y|^2+|\partial V|_{\rm Euc}^2)
                    \le C\left(1+\int|\partial g|^2\right).
 \tag{19}
\]
常数不含对 $N,n^{-1}$ 的任何点态界。$Y$ 是加速度相对原时间轴的投影，纵向恰少一倍 $\gamma$。注意 (19) 的导数包括坐标时间导数。

### 5.1 反对称恒等式

写 $\gamma=\cosh\rho,\ S=\sinh\rho,\ v=\tanh\rho$，取空间单位向量 $E$ 使
\[
          N=\gamma T+S E,\qquad L=S T+\gamma E.
\]
$L$ 是 $N^\perp$ 的纵向单位向量，两横向指标记 $A$。则 $Y=a_A e_A+(a_L/\gamma)E$。用
\[
   \nabla_X N=K(\pi_N X)-g(X,N)a,\quad
   N u=-\beta\Theta,\quad \nabla_{\rm slice}u=a,\quad
   0\le\beta=1-n^2\le1,\quad\Theta=\operatorname{tr} K .
\]
记 $C_X=g(E,\nabla_X T)$，$k=\sum_A K_{AA}$，$H_T=\sum_A g(\nabla_A T,e_A)$，$H_L$ 同理。则
\[
 \rho_N=a_L-C_N,\quad \rho_L=K_{LL}-C_L,\quad
 \rho_A=K_{AL}-C_A,\qquad v H_L=k-H_T/\gamma.
 \tag{20}
\]
下标 $N,L$ 表示沿相应方向微分。写 $F=T\wedge V=v N\wedge L$，约定 $(\operatorname{div}F)^b=\nabla_a F^{ab}$。设
\[
                     U=u+\log\gamma .
\]
这是关键修正。直接对 $N\wedge L$ 求散度，
\[
 \operatorname{div}(N\wedge L)
       = k L-H_L N+
          \left(\frac{\gamma}{S}a_A-K_{LA}
                 -\frac1S g(\nabla_N T,e_A)\right)e_A .
\]
法平面内的联络在楔积中消失。因 $dU=du+v\,d\rho$，
\[
\begin{split}
 B:=(\operatorname{div}F)U
  ={}& v k(a_L+v\rho_L)-(k-H_T/\gamma)(-\beta\Theta+v\rho_N)\\
    &+\gamma^{-2}(\rho_N a_L+\rho_L\beta\Theta)\\
    &+\sum_A(a_A-vK_{LA}-\gamma^{-1}g(\nabla_N T,e_A))
                    (a_A+v\rho_A).
\end{split}                                                       \tag{21}
\]
$\rho=0$ 处取连续延拓，亦可直接用 $F=T\wedge V$。第一行的危险项 $v k a_L$ 已消失，因为
\[
  v k(a_L+v\rho_L-\rho_N)
       =v k(C_N-v C_L+v K_{LL})
       =v k(C_T/\gamma+v K_{LL}) .
\]
剩余的 $H_T\rho_N/\gamma$、$\gamma^{-2}C_N a_L$ 至多 $C|\partial g|(|Y|+|\partial g|)$，其余项同阶或由 $K$ 控制。故
\[
 B\ge \tfrac12|Y|^2-C(|K|^2+|\partial g|^2).
 \tag{22}
\]
推导没有用 $|\partial g|$ 在倾斜架内的有界性。

### 5.2 弱积分

记 $\Pi Z=Z+g(T,Z)V$。则
\[
       \nabla_X V=\gamma^{-1}\Pi K(\pi_N X)
             -g(V,X)Y+V\,g(V,\nabla_X T).
 \tag{23}
\]
$\Pi$ 在 $N^\perp$ 上横向不放大，纵向缩小 $\gamma$ 倍；坐标单位 $X$ 的 $\pi_N X$ 在 $N^\perp$ 中长至多 $C\gamma$。故
\[
            |\partial F|+|\partial V|
                     \le C(|Y|+|K|+|\partial g|).
\]
坐标盒中的 $\int\gamma/n\le C$，因为 $T=\partial_t/\sqrt{-g_{tt}}$，$\partial_t\tau=\sqrt{-g_{tt}}\,\gamma/n$，而每条坐标时间段上时钟的总增量有界。因此 $\int|U|^2\le C$。$F$ 反对称给 $\operatorname{div}\operatorname{div}F=0$，故对物理内盒截断 $\phi$，
\[
       \int \phi^2 B\,dV_g
          =-2\int U\phi\,(\operatorname{div}F)\phi\,dV_g .
\]
这里右端最后的 $\phi$ 被向量场微分。代入 (22) 和 (23)，Cauchy 吸收，用 §2 的无权 $K$ 即得 (19)。即使仅有无权 $K$ 有界，这个估计也有效。R5-L §4 的测度收敛与 $\int\gamma/n$ 界还说明 $U$ 在内盒强收敛于任意有限 $L^p$，因此 (21) 在内支测试下精确收敛到参考值，非线性缺陷的总和为零。尚不能把 (22) 中的 $\partial g$ 平方成本自动删掉。


## 6. 不用 lapse 或时钟 Gram 行列式的物理投影辨识

### 6.1 命题与结论的边界

每一把 §4 时钟分别都有如下性质。$\mathcal P$ 一直作用在联络的一形式脚。设 $b$ 是物理内盒的固定光滑内截断，$C$ 是任意有限常数。则
\[
       \left\|1_{\{\gamma\le C\}}\,
                    N^\nu\mathcal P(b\Gamma^\alpha{}_{\cdot\nu})
       \right\|_{L^2}\longrightarrow0 .
 \tag{24}
\]
此结论允许 $\gamma\le C$ 的区域中 $n$ 在全部联络能量上趋零，允许其他时钟也同时失效。若有三把时钟在每点上给出有界倾角、统一线性无关的法向，则原 $\mathcal P(b\Gamma)$ 全域强趋零，不需要 lapse 条件。这里的三把可在有限多把中逐点选择。后述条件只是一种应用，并未证明。

### 6.2 以度量梯度为一侧的角度检验

给出证明，尤其说明为何不需 $\log n$ 在全域的无权导数。可统一取稍大的内截断 $b_0$ 在所用区域为一，$h_j=b_0(g_j-\eta)$，$G_j=|D| h_j$。$\partial h_j$ 的角符号是 $i\xi H$，$\xi$ 为欧氏单位余向量。$\mathbf V$ 记有限把时钟的全部 $V$ 及需要的固定光滑位置截断，在较大内盒外平滑截断。$\mathbf V$ 一致有界于 $W^{1,2}\cap L^\infty$。角度检验要点如下。

1. 在 $G_j$ 一侧，任意光滑角乘子 $m(D)$ 可与有统一 $W^{1,2}\cap L^\infty$ 界的系数 $B_j$ 交换，误差强 $L^2$ 趋零。记作 $[m,B_j]G_j=o_{L^2}(1)$。这是 R5-L (29)，先用 $G_j$ 是 $\partial h_j$ 的有限个角乘子和及乘子复合的交换恒等式。所有位置截断均在内盒，$\|h_j\|_\infty\to0$。
2. 对 $\sum_\ell B_\ell(\mathbf V)m_\ell(D)G_j$ 的内积取子列极限，可用 $(\mathbf V,\xi)$ 上一个有限正半定矩阵测度表示，位置也可列入变量。说明构造。在系数与角乘子的可数稠密代数上取子列，交换和伴随给乘积规则。对固定向量 $q$ 和分离函数 $B(\mathbf V)m(\xi)\ge0$（两因子均非负），用光滑正平方根逼近，作用在 $qG_j$ 的二次极限非负。对一般连续的有限分离和，可先对 $\mathbf V$ 作有限非负单位分割，将每项 $B$ 在小支片上冻结，误差至多 $\sum_\ell\operatorname{osc}_{\rm small}(B_\ell)\|m_\ell\|_\infty \sup_j\|G_j\|_2^2$。故逐点非负的实分离和也有非负极限，连续延拓并极化即可。取迹测度 $\mu$ 和矩阵密度平方根，其列记作 $H$；下列平方和及内积对所有列求和。这样 $G_j$ 的符号就是 $H$，$\Gamma_j$ 为 $i\Gamma(\xi,H)$，后者指平直线性化，常数 $i$ 单列。
3. 任意另一侧弱有界的 $L^2$ 量 $Q_j$ 与上述检验量的配对由 Riesz 表示给出同一 $\mu$ 上的行向量，称为混合符号。具体地，检验张量 $C$ 的范数极限为 $\|CH\|_{L^2(\mu)}$，取 $Q_j$ 沿可数检验的配对子列，其极限为这个范数下的有界泛函，代表向量取在 $CH$ 的闭包。故有界光滑系数及光滑角乘子作用在 $Q_j$ 上，混合符号照常相乘，前提只是把乘子移到 $G_j$ 一侧才作交换。强 $L^2$ 收敛项的混合符号为零，因为 $G_j\rightharpoonup0$，固定的 $\mathbf V$ 连续系数在测度中收敛。这里没有假设 $[m,B_j]Q_j\to0$。

尤其若 $Q_j$ 是某梯度，其混合符号平行于 $\xi$。局部版也成立，具体到 $u=\log n$，在 $\gamma$ 的任一紧范围，取 $\chi=\chi(V,g)$ 支在稍大紧范围且在此恒为一。则
\[
 \chi^2\,du=(\chi\cos u)\,d(\chi\sin u)
                  -(\chi\sin u)\,d(\chi\cos u).
 \tag{25}
\]
右边两个有界因子均有统一 $W^{1,2}$ 界，因 (19) 在 $\gamma$ 有界处控制 $a$，$Nu=-\beta\Theta$。所以 $\chi^2du$ 的混合符号仍平行于 $\xi$。此处若直接把 $\chi u$ 微分，会遇到 $u\,d\chi$ 不受控的问题。对 $dN$ 用稍大的截断即可。$g_j$ 的零阶系数一律可按一致收敛换成 $\eta$。

### 6.3 使用真空的散度恒等式

在 $\gamma$ 有界区令 $a^\flat$ 的混合符号为 $i A$。由 (25)、$Nu=-\beta\Theta$ 强收敛及 $du=a^\flat+\beta\Theta N^\flat$，
\[
          A\parallel \xi,\qquad A(N)=0 .
 \tag{26}
\]
由 $\partial N+\Gamma N=K-N^\flat\otimes a$，用 $dN$ 的混合梯度性质消掉第一项，得
\[
      P_\xi \Gamma(\xi,H)N
                   =-P_\xi N^\flat\otimes A^\sharp .
 \tag{27}
\]
$P_\xi$ 是欧氏一形式脚向 $\xi^\perp$ 的投影，升降依平直 Lorentz 度量。开集 $\xi(N)\ne0$ 上 $A=0$。若 $\xi(N)=0$，以 $N$ 收缩 (27) 的一形式脚，因 $\eta(N,N)=-1$，得
\[
                        A=-\tfrac12\xi H(N,N).
 \tag{28}
\]
不需要还原 $dN$ 与自身的角度积。

由 Raychaudhuri 在真空中有
\[
           \operatorname{div}_g(a-\Theta N)=|K|^2-\Theta^2 .
\]
用 $\chi^2 h_j(N,N)$ 作测试，$\chi$ 仍包括任意所需位置截断。右边因 $h_j$ 一致消失而趋零。微分击中 $N$ 或截断的项同样，因支撑上 $\partial N,\partial\chi,a$ 均有 $L^2$ 界。$\Theta N$ 项含有强收敛的 $\Theta$，与 $\partial h_j$ 配对趋零。故
\[
       0=\operatorname{Re}\int \chi^2\eta^{-1}(A,\xi)
                             \overline{H(N,N)}\,d\mu
        =-\tfrac12\int_{\xi(N)=0}
                \chi^2\,\eta^{-1}(\xi,\xi)\,|H(N,N)|^2\,d\mu .
\]
第二式按 (26)–(28)。在 $\xi(N)=0$ 上，$\eta^{-1}(\xi,\xi)>0$。故 $A=0$，(27) 的左边消失。$G_j$ 一侧可作平方，且可交换 $\mathcal P$ 与位置、$N$ 的紧截断，故得 (24)。此论证同时给 $a$ 在有限倾角区域对全部度量梯度角乘子无混合缺陷，并未断言其自身无缺陷。

对三把方向一致独立的情形，取三者联合的 $\mathbf V$。频率下，线性 Riemann 的任一外二指标固定后，余下二脚是 Lorentz 反对称矩阵。由 (24) 它在三个独立方向上为零，故全零，等价于 $P_\xi \Gamma=0$。有界倾角及一致独立把这个结论变成有限维统一不等式，或者直接用最小奇异值。若只有一把或两把，仍可能留下空间旋转。


## 7. 两把均匀时钟即够，用真空对偶排掉剩余空间旋转

这是另一个解除容量例外的充分条件。R5-L §5 的线性无关法向从四个减少到两个。本节专门处理只用两个还会剩下的 $SO(2)$ 旋转，不能仅从 §6 的行列式论证推出。

### 7.1 命题

设物理内盒中有两把上述时钟 $\tau,\sigma$，其法向记 $N,M$。本节额外假设
\[
  c\le n_\tau,n_\sigma\le1-c,\quad
     |N|_{\rm Euc}+|M|_{\rm Euc}\le C,\quad -g(N,M)\ge1+c
 \tag{29}
\]
在略大内盒上一致成立。则对内支 $b$，$\|\mathcal P(b\Gamma)\|_2\to0$。不要求第三个法向，不对剩余二平面选取全域坐标图，也不要求两个法向同收敛方向的偏差在 $L^\infty$ 变小。下文 $j$ 下标省略。

### 7.2 协变导数的乘子估计

记
\[
           D_0=|K_\tau|+|a_\tau|+|K_\sigma|+|a_\sigma| .
\]
它在 $L^2$ 强收敛到有界参考量。此外对略小内盒任意内支测试有
\[
                   \|D_0 f\|_2\le C\|df\|_2 .                  \tag{30}
\]
确实取 R5-L (21) 的有界 $f_0(w)$，在图上用物理 $f^2$ 拉回测试 $\Delta_\mathcal S f_0$。在 (29) 下该 Laplace 一致控制对应的 $|K|^2+|a|^2$，且 $|df_0|_{\mathcal S}\le C(|K|+|a|)$，图面积和导数模与物理坐标的一致可比，分部后吸收即得。强收敛用 R5-L §4。设 $F_j$ 是内支、$\|F_j\|_2\to0,\ \|dF_j\|_2\le C$，于是
\[
                          \int |F_j| D_0^2\to0 .               \tag{31}
\]
将其中一个 $D_0$ 替为参考值加 $L^2$ 小误差，另一个用 (30)，即证。

### 7.3 余下二平面的联络

置 $\gamma_0=-g(N,M)$，$L=(M-\gamma_0 N)/\sqrt{\gamma_0^2-1}$，正交架写成 $N,L,e_1,e_2$，后两个有正定取向。在可缩内球先任选光滑的后两架。$\omega_R=g(\nabla e_1,e_2)$，$\omega_B=g(\nabla N,L)$，其他非平凡联络是 $N,L$ 与 $e_A$ 的四个混合分量。除 $\omega_R$ 外均由 $C D_0$ 控制，包括 $\omega_B$。真空在四维给 Riemann 的左右 Hodge 对偶相等（按符号约定可相差整体负号），故
\[
             d\omega_R=\pm *_g\,d\omega_B+Q,\qquad
                         |Q|\le C D_0^2 .
 \tag{32}
\]
这是 Cartan 结构式的 $12$ 与 $NL$ 分量，二次项只有两项混合联络相乘。左右对偶关系也可按正交架检查，Ricci 为零时电部和磁部是对称无迹矩阵，余下纯空间部由电部给出。

不能把 $e_1,e_2$ 的坐标导数有界性当作显然。先在内球把 (32) 作为 $H^{-1}$ 估计。$\partial(*_g)$ 乘 $\omega_B F$ 的积分由 $\|\partial g\|_2 \|D_0 F\|_2$ 控制，余项直接用 (30)。故 $d\omega_R$ 在内球 $H^{-1}$ 一致有界。在稍小球可转动 $e_1,e_2$ 使 $\omega_R$ 在 $L^2$ 一致有界。给出局部证明。令 $\Omega=d\omega_R$，截断在略大球后在全空间取 $A=\delta\Delta^{-1}(\chi\Omega)$，这里是欧氏 Hodge 算子。则 $\|A\|_2\lesssim1$，内球 $\Omega-dA=\delta\Delta^{-1}(d\chi\wedge\Omega)$ 由远核和 $H^{-1}$ 界在更小球光滑有界且闭。以径向同伦补一个有界原函数后，原 $\omega_R$ 与所得一形式之差为恰当形式，用其标量原函数作转角即可。因此后两架的坐标导数均在 $L^2$ 有界，因 $\partial g$ 和其余联络已控制。无需假定法向的像落在某个特殊坐标邻域。

### 7.4 用闭的时钟面积形式作测试

令
\[
                       \Sigma=d\tau\wedge d\sigma .
\]
关键是 $d\Sigma=0$，而 $|d(*_g\Sigma)|\le C D_0$，后者由 Levi-Civita 导数保持 Hodge 星、外微分为协变导数的反对称化即得。因此对 §7.2 中的 $F_j$，
\[
                     \int \omega_R\wedge dF_j\wedge\Sigma\to0 .
 \tag{33}
\]
事实上以 $F_j\Sigma$ 配对 (32)，左侧分部精确给 (33)。右侧把 Hodge 星移到 $\Sigma$，再分部，含 $F_j$ 的项全用 (31)，含 $dF_j$ 的项为 $\omega_B\wedge dF_j\wedge *_g\Sigma$，由 $\omega_B$ 和 $\Sigma$ 的有界系数强收敛及 $dF_j\rightharpoonup0$ 得证。若随意取坐标常数二形式替代 $\Sigma$，则会多出 $F_j|\partial g|D_0$，(30) 只给有界，无法完成同一步。

取 $F_j$ 为 $h_j$ 分量的任意平滑零阶角乘子，乘固定内截断（也可乘在测试符号中的位置项）。这给出 §6.2 的角度检验。把 $N,L,e_1,e_2,\Sigma$ 的坐标分量都纳入有界 $W^{1,2}$ 系数组，必要时取子列使其在测度中收敛。$\omega_R=g(de_1,e_2)+g(\Gamma e_1,e_2)$ 的第一项里 $de_1$ 在混合符号下平行于 $\xi$，与 $dF_j$ 楔积为零。故 (33) 说明其余项的符号 $g(\Gamma(\xi,H)e_1,e_2)\wedge\xi\wedge\Sigma$ 为零。这里说明一个定位细节。若要求检验符号也含 $\mathbf V$ 等变动系数，直接将它们乘在 $F_j$ 外会出现未受控的 $F_j\,d\mathbf V$。处理方法见下段，不能预设这种代入合法。


实际只需一个固定角符号就能得到上述消失。由 (24) 或直接由 $N,L$ 的强协变导数结论，$P_\xi\Gamma(\xi,H)$ 同时杀 $N,L$。故线性 Riemann 符号 $\mathcal R=\xi\wedge\Gamma(\xi,H)$ 降首脚后，由对偶两脚的反对称性和成对交换对称性，只能是
\[
              \mathcal R=r\,(e_1^\flat\wedge e_2^\flat)^{\otimes 2}.
\]
其平直标量曲率符号为 $2r$（整体号随曲率约定）。这正是固定的光滑角符号作用于 $H$，不含任何时钟分量。又
$\Sigma=\sqrt{\gamma_0^2-1}(n_\tau n_\sigma)^{-1}N^\flat\wedge L^\flat$。
所以在 (33) 中只取这个标量曲率的单位频率符号作为作用到 $h_j$ 的乘子，对复数用共轭检验，得
\[
            \int b^2 \frac{\sqrt{\gamma_0^2-1}}{n_\tau n_\sigma}
                           |r|^2\,d\mu=0 .
\]
$b^2$ 是固定位置截断。系数严格有正下界，故 $r=0$。这样先以单次固定检验得到符号消失，避开变动的零阶乘子测试。由 $\mathcal R=0$ 得 $P_\xi\Gamma=0$，故 $\mathcal P(b\Gamma(g_j))\to0$ 于全域 $L^2$，证毕。

这一步还解释了两把时钟的几何作用。只用各自的正二次能量，余下的角向曲率与 §1 的锥完全相容。用真空对偶配合**闭**的时间面积形式后，旋转项可由同一二平面的 boost 分量支付。故无需排除预设的余维二几何形式，也无需把体积逆矩阵的微分乘以无界的角势。


## 8. 另一构造使高端 $n\uparrow1$ 的问题不出现

§7 所需的 $n\le1-c$ 可以事先设计；下界和倾角问题仍在。此处不再使用 CMC 端盘。取 $B_R\times[-A,A]$，$A,R$ 固定在 $1$ 附近。侧边 $t=s$，两端完全自由。在光滑近直真空盒中最大化
\[
           \int dA_4-\int_{\rm cyl} \mathfrak h(z)
                       \int_s^{T(x,z)} \sqrt{|\det g(t,x)|}\,dt\,dx\,dz .
 \tag{34}
\]
$\mathfrak h$ 是小的奇函数，在中央一段恒为零，$\mathfrak h'\le0$ 且不恒为零，在 $z=\pm A$ 邻域各为常数。取 $\|\mathfrak h\|_{C^1}\le k$，$k$ 为足够小的固定正数，保持归一后的形状。这里的号约定保证极大解 $\operatorname{tr}\mathcal K=\mathfrak h$，由体积在未来法向速度 $f$ 下的一次变分为 $\int f\operatorname{tr}\mathcal K$ 可核。

弱类空图由侧面限高，直接法取最大者。沿两端偶反射，得到 $z$ 周期 $4A$ 的图，$\mathfrak h$ 同样反射而保持光滑。反射图在整个周期上仍最大化，因为任一竞争者限制在两个半周期都不超过原最值。无内部零弦及侧面小领的证明与 §4.2 一样，现侧面无角，处方平均曲率光滑有界，故可用同一变分正则性。具体地，若奇异零线在周期柱中跨到侧面，两端同 $t=s$ 不可能；不达侧面的无端零线也不可能，因时空紧区中每单位空间长度必有一致正的时间增量。由反射对称 $w=0$ 在 $z=\pm A$，原半周期的侧边也有 $w=0$。

记 $H^2=1+w^2$。由 $\nabla w=\mathcal K(\nabla z,\cdot)$ 及 Codazzi 取迹，
\[
       \Delta w=|\mathcal K|^2 w+\mathfrak h'(z)H^2,\quad
       \Delta z=\mathfrak h(z) w .
\]
故半周期内部 $w>0$。又 $\Delta(z^2)=2H^2+2z\mathfrak h w\ge H^2$，从而
\[
                    0<w\le k(A^2-z^2).                       \tag{35}
\]
这是逐点比较，常数不含任何度量导数。物理内盒仍由时钟覆盖。事实上，若 $g_j\to\eta$，(34) 的平直参考值问题仍严格凹，参照 R5-L §4.1 得图一致收敛和参数梯度强收敛，平直图按 $z$ 严格单调且奇对称，故 $s=0$ 附近的固定小物理盒都投到 $\mathfrak h=0$ 的中央段。盒半径可依赖固定 $k$，不依赖 $j$。对旋转后的有限多个物理盒同样成立。

中央段完全满足 R5-L §§3.4–4 的等式和 §2 的 $K$ 界，(35) 已替代拉伸估计。若还需 §4 的无权 $K$ 强结论，用同样的辅助侧面 (13)，$\psi$ 支在中央段。在每个参数问题两端仍自由，处方函数不变，反射后侧面成光滑周期面。两张图在较小半柱的比较不再有任何端盘次序条件，因两端均自由，取最大最小后仍最大化；若接触发生在自由端可先反射。辅助体积微分仍是 (14)，因为 (34) 的体积势在侧微扰区恒为零。平直极限 (16) 同理成立。故仍能选侧参数得 (12)，且 $A$ 这次无需选取。(35) 用于未扰动图，无需假定辅助图有此界。

这一构造的直接好处是对适当改选的时钟，§7 的高端 lapse 假设可无条件满足，且所有时钟的 $\nabla n$ 在有界倾角区域有强 $L^2$ 控制。由于 $w$ 起初正而可很小，(35) 没有给出低端结论。


## 9. 一把时钟的改进，用四维加权 Hodge 估计过非交换项

这是本轮后段主要结果。两把时钟可再减为一把，代价是要求 lapse 的相对振荡在固定盒中足够小和法向一致有界。这里不要求法向逐点接近同一参考方向，法向的坐标振荡可以在容量小集上很大。先在 §9.1 写一个纯几何充分条件，§10 说明如何由单时钟应用。给出完整候选论证以便独立复核。

### 9.1 局部正交架引理

在四维坐标单位立方 $Q$ 上有光滑真空度量 $g$，未来单位向量场 $N$，记
\[
       G=g+2N^\flat\otimes N^\flat,\qquad B_0=|\nabla^g N|_G .
\]
$G$ 正定，假定 $G,G^{-1}$ 按普通坐标均以固定 $\Lambda$ 为界，$g,g^{-1}$ 亦然。$M_Q(F)$ 表示延零后 $F$ 作为 $\dot H^1(\mathbb R^4)\to L^2$ 的乘子范数，即 $\|Fv\|_{2,Q}\le M_Q(F)\|dv\|_{2,\mathbb R^4}$。假设
\[
        M_Q(B_0)\le\epsilon,\qquad
           \|G\|_{\mathrm{BMO}(Q)}\le\delta .                   \tag{36}
\]
BMO 取所有坐标子立方上的平均绝对振荡半范数。常数 $\epsilon,\delta$ 依 $\Lambda$ 充分小。结论是存在 $N^\perp$ 的定向正交架，使其 $SO(3)$ 旋转联络 $A$ 在坐标中满足
\[
      \delta_0 A=0,\quad A_\nu|_{\partial Q}=0,\qquad
      M_Q(A)\le C M_Q(B_0),\quad \|A\|_2\le C\|B_0\|_2 .         \tag{37}
\]
$\delta_0$、$\nu$ 分别为欧氏余微分和外法向。所有条件和结论作同步尺度变换。

再假定为一列，$\|\partial g_j\|_2\le C$，且 $B_{0,j}^2$ 一致可积、$\nabla^{g_j} N_j$ 坐标分量在 $L^2$ 强收敛，$N_j,g_j$ 在测度中收敛。则上述 $A_j$ 可取为 $L^2$ 预紧。若 $g_j\to\eta$ 一致，推出
\[
               \|\mathcal P(b\Gamma(g_j))\|_2\to0             \tag{38}
\]
对所有内支 $b$ 成立。本处证明不使用任意坐标导数的乘子界，尤其不假设 $\partial g$ 所生成的能量避开小容量集。

选定任一正交架，令 $B$ 为 boost 联络即 $\nabla^g N$ 的三分量，$|B|\simeq B_0$。所有 $SO(3)$ 旋转均保持该界。四维真空的两种用法如下。
\[
\begin{split}
 dA&=\mathcal L_g(dB)+O((|A|+B_0)^2),\\
 \mathrm{Rm}(G)&=\nabla^G_\alpha C^\alpha+E,\qquad
                   |C|_G\le C_\Lambda B_0,\quad |E|_G\le C_\Lambda B_0^2 .
\end{split}                                                       \tag{39}
\]
第一式是 (32) 的三个分量，$\mathcal L_g$ 是固定的内部指标交替以及时空 Hodge 星，$\nabla^G\mathcal L_g=O(B_0)$。第二式中不需要架导数。由 $\mathrm{Ric}(g)=0$ 和四维，知道 $R^g(X,Y)N$ 就知道全曲率，因为其余纯空间三维 Riemann 由空间 Ricci 决定。此重建系数代数依赖 $N,g$，其协变导数为 $O(B_0)$。$R^g(X,Y)N$ 为 $\nabla^g\nabla^g N$ 的反对称化。又 $\nabla^G-\nabla^g=O(B_0)$，取曲率差即得 (39)。

### 9.2 测容量的权与临界指数

将 $G$ 延到 $\mathbb R^4$，保持统一椭圆性。可用光滑延拓，或在后述变系数投影中另用偶反射的分量延拓。两处不必用同一外部系数。对 $Q$ 中光滑紧子集 $K$（可取有限光滑小域的并），取其 $G$ 容量势 $u$，即在 $\dot H^1(\mathbb R^4)$ 中以约束 $u\ge1$ 于 $K$ 极小化 Dirichlet 积分。$0<u\le1$，$\Delta_G u\le0$。只取非零容量情形。固定
\[
                            p=2/3,\qquad w=u^{-2p}.
\]
四维一致椭圆方程正上解的弱 Harnack 对指数 $2p<4/(4-2)=2$ 成立，因此 $u^{2p}$ 是统一 $A_1$ 权，$w$ 及其倒数为统一 $A_2$ 权。这里用通常的平均值不超过常数乘同球下确界的版本，在二倍球上用全空间上解即可。由分部或容量势的能层公式，
\[
               \int |d(u^p)|^2\le C_p\operatorname{Cap}(K) .
\]
例如 $\int u^{2p-2}|du|_G^2\,dV_G$ 等于 $G$ 容量除以 $2p-1$，先在无穷远截断或使用正部幂的逼近。以下还允许 $u=1$ 作普通无权估计。

在 $Q$ 中对紧支二形式 $\Psi$，以 $\mathcal D=d+\delta_G$ 表示 Riemannian Hodge–Dirac 算子。证明
\[
        \|\nabla^G\Psi\|_{L^2(w)}
           +\||d\log u|\,\Psi\|_{L^2(w)}
                      \le C_\Lambda\|\mathcal D\Psi\|_{L^2(w)} .
 \tag{40}
\]
此段内范数和测度都按 $G$；使用等价常数时才换坐标。令 $b=|d\log u|$，$\lambda=-\Delta_G u/u\ge0$。令
\[
   I=\int w\,(\lambda+(2p+1)b^2)|\Psi|^2 .
\]
分布分部给 $I=2\int w|\Psi|\langle d\log u,d|\Psi|\rangle$，所以
\[
               I\le\frac4{2p+1}\int w\,|d|\Psi||^2 .          \tag{41}
\]
这些式子可先对正光滑近似作，或直接在 $u\equiv1$ 的光滑边面分部，保留正的表面测度。Weitzenböck 公式对 $w\Psi$ 测试给
\[
 \int w|\nabla^G\Psi|^2\le
   \int w|\mathcal D\Psi|^2+C\int wb|\Psi||\mathcal D\Psi|
               + p I +\left|\int w\langle\mathscr R\Psi,\Psi\rangle\right|.
 \tag{42}
\]
其中 $\mathscr R$ 线性依赖 $\mathrm{Rm}(G)$，$p I$ 来自 $\tfrac12\Delta_G w$。按 (39) 分部，最后一项至多
\[
 C\int w\{ B_0|\Psi|(|\nabla^G\Psi|+b|\Psi|)+B_0^2|\Psi|^2\}
                     \le C\epsilon\int w|\nabla^G\Psi|^2 .
\]
末步用 (36) 对 $\sqrt w |\Psi|$ 和 (41)。若直用普通 Kato 不等式，$p I$ 系数在 $p>1/2$ 无法吸收。这里用
\[
       |d|\Psi||\le \sqrt{3/4}\,|\nabla^G\Psi|
                               +\tfrac12|\mathcal D\Psi| .
\]
在完整外代数上，Clifford 收缩 $c:T^*\otimes\Lambda\to\Lambda$ 有 $c c^*=4I$，单位简单张量 $\alpha\otimes v$ 投影到 $\ker c$ 的长度为 $\sqrt{3/4}$，将 $\nabla\Psi$ 按此分解便得。于是 $p I$ 在纯梯度项上的系数可任意接近
\[
                     \frac{3p}{2p+1}=\frac67<1 .
\]
小量吸收证明 (40)。这一步正好允许用严格大于 $1/2$ 的容量势幂。仅取 $p<1/2$ 无法给上面的容量成本。


### 9.3 平直检验与变系数检验的比较

在 $Q$ 上记 $\mathcal B=\sqrt{\det G}\,\wedge^2 G^{-1}$ 为二形式内积密度矩阵。下文 $L^2(w)$ 的坐标范数与几何范数可互换。对每个 $\Psi_0\in C_c^\infty(Q;\Lambda^2)$，存在紧支于 $Q$ 的 $\Psi$ 满足
\[
\begin{split}
 \|\Psi\|_{L^2(w)}&\le C\|\Psi_0\|_{L^2(w)},\\
 \|\mathcal D\Psi\|_{L^2(w)}&\le C\|\partial\Psi_0\|_{L^2(w)},\\
 \|\delta_0(\mathcal B\Psi-\Psi_0)\|_{L^2(w)}
                          &\le C\delta \|\partial\Psi_0\|_{L^2(w)} .
\end{split}                                                       \tag{43}
\]
这里 $\delta$ 就是 (36) 的小振荡，不要求 $\mathcal B-I$ 小。

先证明所需全空间投影界。将 $\mathcal B$ 分量偶反射并周期延拓，仍正定且 BMO 半范数 $\le C\delta$。小立方跨边者折回后由可比大小的子立方比较，大立方用完整周期平均值。记 $P$ 为欧氏二形式到闭形式的正交投影，符号 $\xi\wedge\iota_\xi$（单位频率）。则
\[
                      P\mathcal B P+I-P
\]
在 $L^2(w)$ 上可逆且逆一致有界。说明论证。平滑零阶角乘子 $m$ 由 [加权 Calderón–Zygmund 定理](https://annals.math.princeton.edu/2012/175-3/p09) 在统一 $A_2$ 权上有界，常数由有限阶角导数控制；标量 $a$ 与之交换的范数 $\le C_m\|a\|_{\mathrm{BMO}}$。后者可对 $e^{za}m e^{-za}$ 用 Cauchy 微分，在 $|z|\le c/\|a\|_{\mathrm{BMO}}$ 内由 $A_2$ 的反 Hölder 及 John–Nirenberg 保持新权 $we^{2\operatorname{Re}(za)}$ 一致 $A_2$，这里实际只用有界的 $a$。取矩阵符号
\[
             S(x,\xi)=(P_\xi\mathcal B(x)P_\xi+I-P_\xi)^{-1}.
\]
该逆在所有所用参数上正定有界，连同对矩阵参数的一次导数，对 $\xi$ 任意阶一致光滑。按球面谐波或角图 Fourier 级数展开，各分量为系数 $s_\ell(\mathcal B)$ 乘角乘子，$C^1$ 系数任意快衰减，乘子界仅多项式增长。用左量化，和原算子两边复合，把**标量分量**移过角乘子，矩阵指标仍按原次序相乘。故左右乘积均为恒等加 $O(\delta)$，可逆性成立。由此解
\[
    Z\ \text{闭},\qquad \delta_0(\mathcal B Z-F)=0,\qquad
                         \|Z\|_{L^2(w)}\le C\|F\|_{L^2(w)}
 \tag{44}
\]
只须对 $PF$ 施以上述逆。

在 $Q$ 内作 Whitney 分割，$Q_\ell$ 的边长 $r_\ell$ 与距边界成固定小比例，相应 $\psi_\ell$ 将 $\Psi_0$ 分解成 $\Psi_{0\ell}$，支于略放大立方。取 $\eta_\ell$ 在该支为一，略再放大后为零，两个放大量均固定且有界重叠。令 $\mathcal B_\ell$ 为后一放大立方上的平均，$U_\ell=\mathcal B_\ell^{-1}\Psi_{0\ell}$。用 (44) 解 $Z_\ell$，$F=(\mathcal B_\ell-\mathcal B)U_\ell$。于是
\[
 \|Z_\ell\|_{L^2(w)}
       \le C\min\{\|\Psi_{0\ell}\|_{L^2(w)},
                  \delta r_\ell\|\partial\Psi_{0\ell}\|_{L^2(w)}\}.
\]
第二项在放大立方上用带权 Hölder。BMO 因子在任一固定有限次的加权平均模至多 $C\delta$，由 John–Nirenberg 和权的反 Hölder。另一因子用 $A_2$ 权的带零边值增积性 Poincaré，即在某个 $2+\eta$ 次的加权平均模由 $C r_\ell$ 乘梯度加权平方平均根控制。为见后者可直接用逐点的球壳积分界。$x$ 处以 $r_\ell 2^{-k}$ 分层，欧氏一次势的每层至多 $C r_\ell 2^{-k}$ 乘该球上的加权梯度平方平均根，用 $A_2$ 即得。权对同心放大的增长指数至多 $8$，故球平均平方根同时由宏观平方平均根乘 $C2^{4k}$、以及加权极大函数的平方根控制。两者分段求和给弱 $L^{8/3}$，取任一稍小的 $2+\eta$ 即够。

取 $\Psi=\sum_\ell\eta_\ell(U_\ell+Z_\ell)$。$dZ_\ell=0$，且未乘截断时 $\delta_0(\mathcal B(U_\ell+Z_\ell)-\Psi_{0\ell})=0$。乘后误差仅在 $\partial\eta_\ell$ 支上，那里 $U_\ell=0$，故有 $C r_\ell^{-1}\|Z_\ell\|_{L^2(w)}$ 界。又 $\delta_G$ 与 $\delta_0\mathcal B$ 仅差输出有界可逆的矩阵。分割梯度平方和损失 $\|\Psi_0/\operatorname{dist}(\cdot,\partial Q)\|_{L^2(w)}$，由带权 Hardy 估计可付。具体对紧支光滑函数延零，在以距边界为尺度且有固定零集比例的球上，普通 Poincaré 和嵌套球平均值望远镜给 $|\Psi_0|/\operatorname{dist}\le C\mathcal M(|\partial\Psi_0|)$，$\mathcal M$ 为欧氏极大算子，取 $A_2$ 界。由有界重叠得 (43)。这些构造对单个紧支检验只用有限个 Whitney 片。因 $G$ 在内域光滑，(44) 的解在使用处由局部椭圆正则性光滑，或先在无权 $H^1_{\rm loc}$ 中逼近。


### 9.4 从外微分负范数到欧氏 Coulomb 联络

若 $\delta_0 A=0$ 且边界法分量为零，则
\[
 \|A\|_{L^2(w^{-1},Q)}
 \le C\sup_{\Psi_0\in C_c^\infty(Q)}
     \frac{|\int_Q\langle dA,\Psi_0\rangle_{\rm Euc}\,dx|}
          {\|\partial\Psi_0\|_{L^2(w,Q)}} .                       \tag{45}
\]
给出域和权的细节。令 $P_N$ 为立方上的无散且零法分量的欧氏正交投影。其在 $L^2(w)$ 有界，因把一形式按沿各面的反射拉回延拓（法分量奇、切分量偶），将权偶延拓为一致 $A_2$，在周期环面施以无散投影再限制。此周期投影保持反射，非零频率是欧氏 Riesz 二次乘子；局部核等于欧氏核加光滑核，用有限张图和 $A_2$ 界即可。零频率按平均值处理。

取光滑平均的星形 Poincaré 同伦 $J$，中心在 $Q$ 中央小球，$A=dJ A+J dA$。对任意测试 $F$，
\[
                  \langle A,F\rangle=\langle dA,J^*P_N F\rangle .
\]
$J^*$ 的输出支于 $Q$ 闭包，且 $\|\partial J^*P_N F\|_{L^2(w)}\le C\|F\|_{L^2(w,Q)}$。这是因为在周围固定紧区域截断的平均同伦是 $-1$ 阶经典伪微分算子，见 [Costabel–McIntosh 定理 3.2](https://arxiv.org/abs/0808.2614)；导数为带紧截断的零阶算子，可用上面的加权 Calderón–Zygmund 定理。支持性质也直接来自取线段。对 $P_NF$ 可先用内支光滑逼近，该近似的 $J^*$ 支在 $Q$ 内紧集，然后取极限。或用本处每个给定容量权在 $Q$ 上有上下界（不需统一），以 $H^1_0$ 密度论证。对偶证 (45)。

### 9.5 小乘子的闭合

设已取此类欧氏 Coulomb 架，先在 $M_Q(A)\le\epsilon_1$ 的连续性范围内工作。对 (45) 中的 $\Psi_0$ 取 (43) 的 $\Psi$。则
\[
 \left|\int\langle dA,\Psi_0\rangle_{\rm Euc}\,dx
       -\int\langle dA,\Psi\rangle_G\,dV_G\right|
     \le C\delta\|u^p A\|_2\|\partial\Psi_0\|_{L^2(w)} .
\]
用 (39) 对第二项分部，$dB$ 是 $\nabla^G B$ 的反对称化，不对内部指标加联络。输出端 $\nabla^G\mathcal L_g=O(B_0)$。又由 (40)、(43)
\[
       \|\nabla^G\Psi\|_{L^2(w)}
              +\|d(\sqrt{w}|\Psi|_G)\|_2
                      \le C\|\partial\Psi_0\|_{L^2(w)} .
\]
故所有二次项由
\[
 \int (|A|+B_0)^2|\Psi|
      \le C(\|u^p A\|_2+\|u^p B_0\|_2)
                   (\epsilon_1+\epsilon)\|\partial\Psi_0\|_{L^2(w)}
\]
控制。合并 (45) 并吸收，得到
\[
                 \|u^p A\|_2\le C\|u^p B_0\|_2 .                \tag{46}
\]
取 $u=1$ 得普通平方界。取容量势得 $\int_K |A|^2\le C M_Q(B_0)^2\,\operatorname{Cap}(K)$。这推出 $M_Q(A)\le C M_Q(B_0)$。具体地，零阶测试函数按 $|v|>2^k$ 分层，将层的容量以 $\min(1,2^{1-k}(|v|-2^{k-1})_+)$ 测试，梯度积分在各层分开。若层达边界先用内紧子集耗尽。故在 $\epsilon$ 足够小时，连续性范围严格改进。

### 9.6 架的取得

说明连续性法不需要对 $\mathrm{Rm}(g)$ 有任何统一正范数。固定一张光滑盒的度量场和 $N$，先取光滑参考架。把中心缩放 $x\mapsto tx$ 的拉回族置在固定立方，作为长度缩放联络按 $t$ 乘，$t=0$ 为常系数零联络。$G$ 的振荡假设和 $M_Q(B_0)$ 均被继承。对 $t$ 取 $W^{1,6}$ 的 $SO(3)$ 规变换，求欧氏 Coulomb 条件和 $M_Q(A)<\epsilon_1$。$L^6$ 系数的乘子范数连续，来自四维 Sobolev。解集开。事实上取零均值 $W^{1,6}$ 反对称矩阵作右侧指数变化，线性化方程在 Neumann 弱式为
\[
          \int\langle d\varphi+[A,\varphi],d\zeta\rangle .
\]
对零均值 $\varphi$，由立方 $H^1$ 延拓和 Poincaré，后项在能量配对中小于 $C M_Q(A)\|d\varphi\|_2^2$。故无核。该算子在 $W^{1,6}$ 至 $(W^{1,6/5})^*$ 的零均值空间间是同构，因 Neumann 主部由立方反射及周期 Riesz 估计可逆，余项由 $W^{1,6}\Subset C^0$ 紧。隐函数定理即给开性。

闭性只需对这个固定的光滑缩放族作估计。旋转曲率在任一旋转规中以固定有限常数 $C_j$ 控制，故
\[
               |dA|\le C_j+C|A|^2 .
\]
在立方上欧氏无散、法分量零的一形式有 $\|\partial A\|_q\le C_q\|dA\|_q$，$q=2,3$，用同一奇偶反射和周期乘子。每个已有 $L^6$ 解因此属于 $W^{1,3}$。先有
\[
 \|A\|_4^2\le C M_Q(A)(\|\partial A\|_2+\|A\|_2),
\]
由延拓后以 $|A|$ 测试。小量吸收得 $W^{1,2}$ 及 $L^4$ 有界。再以 $|A|^2$ 测试，
\[
 \|A\|_6^3\le C M_Q(A)
                    (\|A\|_6\|\partial A\|_3+\|A\|_4^2).
\]
代入 $q=3$ 的界吸收，得 $L^6$ 及 $W^{1,3}$ 界，不要求 $C_j$ 小。因此子列在 $L^6$ 强收敛，规变换由其一阶方程在 $W^{1,6}$ 有界且一致收敛，极限仍是规变换。§9.5 的严格改进使其保留在开范围中，得闭性。由 $t=0$ 到 $t=1$ 证明 (37)。


### 9.7 列紧性及回到原坐标

取 (37) 的架。正交架在坐标中一致有界，导数由 $C(|\partial g|+|A|+B_0)$ 控制，故子列在测度中收敛。$B$ 在此架中强 $L^2$ 收敛。取 $A_j\rightharpoonup A_*$，令 $a_*=\limsup\|A_j-A_*\|_2$。在 (45) 的无权情形对差取达到固定比例的测试，必要时减去其 $H^1_0$ 弱极限。因差弱趋零，可得 $\Psi_{0,j}\rightharpoonup0$ 于 $H^1_0$，梯度范数至多 2，并使 $\langle dA_j,\Psi_{0,j}\rangle$ 的上极限至少 $c a_*$。这里和下文可取相应上极限子列及绝对值。作 (43) 的无权修正，得
\[
        \Psi_j\to0\text{ 于 }L^2,\qquad
        \nabla^{G_j}\Psi_j\rightharpoonup0\text{ 于 }L^2 .
\]
第一式由 (43) 和 Rellich。第二式由 (40) 的有界性及分布收敛，因 $\|\partial G_j\|_2\le C$，坐标导数和协变导数之差趋零于 $L^1$。$\delta_0(\mathcal B_j\Psi_j-\Psi_{0,j})$ 也弱趋零于 $L^2$，故修正成本的上极限至多 $C\delta a_*$。

再用 (39)。$dB_j$ 的配对分部后含 $\nabla^{G_j}\Psi_j$ 的项趋零。含 $B_{0,j}^2|\Psi_j|$ 的项也趋零，因 $\|B_{0,j}|\Psi_j|\|_2\le C\epsilon$，而 $B_{0,j}$ 在 $L^2$ 强收敛，可先以有界函数逼近其中一因子。$|A_j|^2|\Psi_j|$ 中同样用一因子作乘子，另一因子拆为固定的 $|A_*|$ 与差，上极限至多 $C\epsilon_1 a_*$。混合项同理。得到
\[
                  c a_*\le C(\epsilon_1+\delta)a_* .
\]
常数预先取小便有 $a_*=0$。这一步必须用变系数修正；直接分部会出现 $\partial g_j$ 乘 $B_j\Psi_{0,j}$，仅由 $B_j$ 的强收敛还不够。

现在设 $g_j\to\eta$ 一致。以正交架为列的矩阵 $U_j$ 及其逆皆有界且属 $W^{1,2}$ 有界集。其方程是
\[
            dU_j+\Gamma_j U_j=U_j\Omega_j,\qquad
                  \Omega_j=(A_j,B_j)\text{ 按 Lorentz 块排列}.
\]
右侧强收敛。对任意紧支 $b$，用 R5-L (29) 将 $U_j$ 移出 $\mathcal P(b\Gamma_j U_j)$，其误差趋零。$\mathcal P(b\,dU_j)=-\mathcal P(U_j\,db)$ 强收敛。故 $\mathcal P(b\Gamma_j)$ 强收敛，因它弱趋零，得 (38)。

## 10. 单时钟的推论

### 10.1 条件与证法

沿 R5-L §§3–4 或 §8 取**一把**中央极大时钟。在统一物理盒中另假定
\[
          n_j\in[c,1-c],\qquad
          |N_j|_{\rm Euc}\le C_0,\qquad
                       \operatorname{osc} n_j\le d_0 .
 \tag{47}
\]
则对 $d_0=d_0(c,C_0)$ 充分小，(38) 在内域成立。这里也可用条件“$n_j$ 有统一的正下界、离 1 的余量且等度连续”替换全盒小振荡，用固定小盒覆盖。无第二把时钟及角度假设。以下说明两个小量，尤其不从小 lapse 振荡直接断言坐标倾角小。

首先在内支测试 $\phi$ 下，由 $\Delta_\mathcal S w=w|\mathcal K|^2$ 且 $w$ 的振荡 $\le C d_0$，以 $(w-\inf w)\phi^2$ 测试给
\[
                  \|\phi\,\nabla_\mathcal S w\|_2
                    \le C d_0\|\nabla_\mathcal S\phi\|_2 .
\]
再以 $\phi^2$ 测试一次得 $\int\phi^2|\mathcal K|^2\le C d_0\int|\nabla_\mathcal S\phi|^2$。由 (47) 的度量可比性，转到物理内盒有 $\|\phi B_0\|_2\le C\sqrt{d_0}\|d\phi\|_2$。对双倍立方仍在内盒的每一小立方，用双倍立方的截断乘一般测试，截断成本由四维 Sobolev 控制，故 $M_Q(B_0)\le C\sqrt{d_0}$。

其次有下述紧性事实。若 $g_j\to\eta$ 一致、$|N_j|\le C_0$、$n_j$ 取值紧且振荡趋零，在固定盒的中央取直径趋零的任意子立方，则 $N_j$ 在该小立方上的平均振荡趋零。证明为反证放大。以小立方作单位盒，对 $\tau_j$ 同步长度重标并减中心值，再乘所选中心 lapse 得 $\alpha_j$。取极限域为全 $\mathbb R^4$，$\alpha_j$ 一致局部 Lipschitz，$|d\alpha_j|_{g_j,\rm time}=1+o(1)$。极限 $\alpha$ 在任意未来平直类时段的增量至少为该段固有时，因为可在原图上用逆 Cauchy 后取极限。

沿过中心的未来 $N_j$ 积分线，以坐标时间为参，两方向都有任意固定长的子段，因坐标倾角有界。取极限为全时域曲线 $\gamma$。沿每一子段 $\alpha_j$ 的增量等于 $(1+o(1))$ 乘固有时。极限曲线斜率有统一严格类时余量，长度上半连续，故 $\alpha$ 增量至多该段极限曲线的长度，又至少端点间直线段的长度。因此每段是直线，$\gamma$ 是一条完整类时直线。用此直线的正负无穷端点和任意给定点比较增量，下上夹持得 $\alpha$ 必是对应的仿射单位时函数。最后 $d\alpha_j$ 弱星收敛到此常数，且在双曲单位壳的一致紧区间，和极限单位法向作 Lorentz 配对的非负亏损控制法向的欧氏平方差。故在小立方上强收敛，矛盾。

由此对 (36) 的任意预设 $\delta$，有依赖 $c,C_0,\delta$ 的固定相对小半径和振荡阈值，使 $j$ 大时中央小盒及所有其子立方上的 $G$ 平均振荡均小于 $\delta$。若无，则令半径、lapse 振荡、度量的一致误差一起趋零，用上一段反证即可。R5-L §4 加 (47) 给 $\nabla^g N$ 在内盒强收敛。对每一选定的小立方应用 §9，有限覆盖即证。

### 10.2 首个实质缺口

(47) 仍是额外条件。§8 只给离 $1$ 的余量。即使 $\int|\partial g|^2$ 统一有界，(19) 对低 lapse 的正规化方向有控制，不能反推 $n$ 的一致振荡。特别是位于容量小集上的 $n$ 几乎为零和 $N$ 的异常快度，仍可使 (36) 的小乘子假设或 $G$ 的一致椭圆性失效。不能把上述单时钟推论写成原题终局。


## 11. 无时钟版本和判据的规范局限

### 11.1 只需一个近似平行的时间方向

事实上下面条件已经足够。仍设 $g_j\to\eta$ 一致，$\|\partial g_j\|_2\le C$，在统一较大物理盒上，对某一列任意光滑未来单位时间方向 $N_j$，有
\[
                |N_j|_{\rm Euc}\le C_0,\qquad
          M_Q(|\nabla^{g_j}N_j|_{G_j})\le\epsilon(C_0) .       \tag{48}
\]
则 (38) 在内盒成立。不要求 $N_j$ 来自时钟，也不要求 $\nabla N_j$ 强收敛。若只在固定小尺度以下的每个邻域有这样的场，有限覆盖即可。

先处理 (36) 的振荡项，说明可由 (48) 的阈值足够小而得。在反证的缩放列中令 $\epsilon\to0$，度量一致误差趋零，内立方直径趋零，放大后覆盖整个 $\mathbb R^4$ 的任意紧部。每一紧部中 $\|\nabla^{g_j}N_j\|_2\to0$，故
\[
      d(N_j^\flat)\to0,\qquad
           \partial_a\big(\sqrt{|\det g_j|}N_j^a\big)\to0
                              \quad\text{于 }L^2_{\rm loc}.
\]
第一式用无挠，第二式用迹。由普通 div–curl，弱星极限 $N$ 仍是未来单位时间方向。也可在每一球内将第一项的一形式分成梯度与强 $L^2$ 趋零误差，势在 $L^2$ 紧，再与第二项分部。推得强 $L^2_{\rm loc}$ 收敛，因为 $-\eta(N_j,N)-1$ 在统一的未来类时紧范围按 $|N_j-N|^2$ 有下界，差一个一致趋零项。极限可写 $N^\flat=-d\alpha$，是全空间有界方向，$\operatorname{div}N=0$，$\alpha$ Lipschitz。

证明此 $N$ 为常数。正卷积得光滑 $N_\ell$，一致有界，$\operatorname{div}N_\ell=0$，$-\eta(N_\ell,N_\ell)\ge1$。平滑后 $\alpha$ 满足的逆距离比较沿直线积分，再取极限，故 $\alpha$ 沿任意未来平直类时段增量至少为固有时。沿 $N_\ell$ 的完全流考察 $d\alpha(N_\ell)$。它在每个紧区 $L^1$ 趋于 1。流保 Lebesgue 测度，故对初点在单位球均匀取平均，在任意固定参数区间上 $|d\alpha(N_\ell)-1|$ 的轨道积分趋零。几乎所有初点沿流都可用 Lipschitz 链法则，因微分例外集零测且流保测。选一列越来越长的轨道段，积分误差趋零，紧性给极限全线。其任意参数子段有 $\alpha$ 增量等于参数长；而端点差向量的固有时至少是参数长，来自每段速度的逆三角不等式。故只能等号，得完整直线。按 §10.1 的两端夹持得 $\alpha$ 仿射。此证不需要 Lipschitz eikonal 解自动光滑之类的正则性命题。

因此在任意预设的 (36) 振荡阈值下，取 (48) 的乘子阈值、度量误差和相对小盒半径足够小，即可在全部小盒用 (37)。在一个这样的固定小盒上取 $U_j$，则 $dU_j+\Gamma_j U_j=U_j\Omega_j$，$M_Q(\Omega_j)\le C$，不要求 $\Omega_j$ 强收敛。由 R5-L (24) 有例外集 $E_j$，取 $0\le\chi_j\le1$ 在 $E_j$ 上为一，$\|\chi_j\|_{\dot H^1}\to0$。可取所需的略小内盒并加固定外截断。于是
\[
       \|\chi_j b\,U_j\Omega_j\|_2+\|d(\chi_j b)\,U_j\|_2\to0 .
\]
用 $U_j$、$\chi_j U_j$ 的一致 $W^{1,2}$ 界及 R5-L (29) 把 $\chi_j U_j$ 移过乘子，得 $\chi_j\mathcal P(b\Gamma_j)\to0$ 于 $L^2$。与例外外的结论合并即得 (38)。故单独的 (37) 已足够用在一般有界一阶能量列，§9.7 的较强架紧性有额外的协变导数收敛假设。

### 11.2 即使在平直真空中，(48) 也不自动成立

令 $x=(t,x_1)$，$r=|x|_{\rm Euc}$，余下两坐标记 $y$。取快速参数 $a\downarrow0$，$\ell=a^{-2}$。用二维 Lorentz boost 矩阵 $B(s)$ 定义
\[
          \Phi_a(x,y)=(B(f_a(r))x,y),\qquad g_a=\Phi_a^*\eta .
\]
$f_a$ 是 $a\log(1/r)$ 在 $1\le\log(1/r)\le\ell-1$ 内的值，在外端、内端平滑截为常数 $0,a\ell$，导数 $r|f'_a|+r^2|f''_a|\le C a$。微分在 $x$ 平面为
\[
                B(f_a)(I+J x\otimes df_a),\qquad J=B'(0).
\]
第二因子距恒等至多 $Ca$，故处处局部微分同胚。可延到全域为恒等于大半径外的平面微分同胚，再直积 $y$。拉回度量一致趋平直且 $\|\partial g_a\|_2\le C$，因 $|\partial g_a|\lesssim a/r$，在核心为零。此处是真实光滑平直真空。

若有一列全内盒均匀坐标有界的未来单位 $N_a$，将其推到平直帧，记 $W=d\Phi_a N_a$。写
\[
     \zeta(W)=\operatorname{arctanh}(W^1/W^0).
\]
双曲单位壳上 $|d\zeta|\le1$，因 $(W^0)^2-(W^1)^2=1+|W^\perp|^2$。上式微分分解给 $\zeta(W)=f_a+O(1)$，常数只依方向先验界。沿每条固定 $y$ 及 $x$ 角方向，有
\[
 \int_{\ell/2}^{\ell-1} |\partial_s\zeta(W(e^{-s}))|^2\,ds
       \ \ge\frac{(a(\ell/2-1)-O(1))^2}{\ell/2}\ \ge c>0 .
\]
坐标有界使 $G_a=g_a+2N_a^\flat N_a^\flat$ 一致椭圆。上式经 $y$ 和角度积分，推出管 $r<e^{-\ell/2}$ 内 $\int|\nabla^{g_a}N_a|_{G_a}^2\ge c'$。该管相对固定内盒的容量 $\lesssim1/\ell$，故 (48) 的乘子范数至少为 $c''\sqrt\ell$。然而 $g_a$ 的物理联络投影全域强趋零。直接写拉回联络为
\[
             \Gamma_a=P^{-1}J P\,df_a+P^{-1}dP,\qquad
                      P=I+Jx\otimes df_a
\]
（其余坐标加恒等），与 $J df_a+dP$ 的差在 $L^2$ 为 $O(a)$。物理内支截断与这两个恰当导数交换的余项也消失，因 $P-I\to0$ 一致，$f_a\to0$ 于 $L^2$。此例说明要应用 §11.1 还需有机制去除无限共同 boost 的坐标效应，单靠一致近直和坐标一阶预算不能强制产生所需有界方向。


## 12. 大倾角纵向加速度的无条件尾控制

回到 §5 的一把时钟，不加 (47) 或 (48)。这里 $q=\gamma^{-2}$，$v=\tanh\rho=\sqrt{1-q}$，$Y_L=a_L/\gamma$ 是 $Y$ 的 $E$ 分量。$q$ 不再表示 $|d\tau|$。证明对更小物理内盒有
\[
       \int_{q<d} |Y_L|^2
              \ \le C\,d^{1/2}\big(1+\log^2(1/d)\big),\quad 0<d<1/4 .
 \tag{49}
\]
特别是 $d q$ 在通常坐标 $L^2$ 中的大倾角尾一致消失，并有
\[
       \int \gamma^{1-\eta}|Y_L|^2
                  +\int |d(q^{3/4+\eta})|^2\le C_\eta,\qquad\eta>0 .
 \tag{50}
\]
这不是纯代数的投影损失；需要第二次使用真空。沿 §5 记号另置 $J=\nabla_V T-V\operatorname{div}T$，则
\[
       \operatorname{div}J=\operatorname{tr}(\nabla V\,\nabla T)
                               -(\operatorname{div}V)(\operatorname{div}T)
\]
由 $\mathrm{Ric}(V,T)=0$。故 $J$ 在 $L^2$、$\operatorname{div}J$ 在 $L^1$ 有界。记 $D=|K|+|\partial g|+|Y|$，在内盒 $D$ 有统一 $L^2$ 界。由 (20)，当 $q<1/4$，在原坐标模中
\[
\begin{split}
 d q &=-2qv\,d\rho
       = 2v Y_L V^\flat+O(\sqrt q\,|K|+q|\partial g|),\\
 d q(J)&=2v^2 Y_L C_V+O(\sqrt q D^2),\\
 d q_\alpha F^{\alpha\beta}\partial_\beta U
    &=-2qv^2(\rho_N a_L+\beta\rho_L\Theta)
       =-2v^2(Y_L-C_V)Y_L+O(\sqrt q D^2).
\end{split}
\]
第一式用 $\nabla_X N=K(\pi_N X)-g(X,N)a$，第二式用 $g(V,\nabla_V T)=v C_V$ 及 $g(V,V)=-q$。记号 $d q_\alpha$ 表示 $(dq)_\alpha$。两条末式相减，恰好剩 $-2v^2Y_L^2$，危险的坐标联络项完全消失。

以 $f=\min(q,d)$，取光滑内支 $\phi$。对 $\operatorname{div}J$ 测 $f\phi^2$，得
$\left|\int\phi^2 df(J)\right|\le Cd$。另一式用
\[
   (\operatorname{div}(fF))U=f B+(df)_\alpha F^{\alpha\beta}\partial_\beta U .
\]
§5 的 $B$ 在 $L^1$ 一致有界。积分 $\phi^2(\operatorname{div}(fF))U$ 时按 §5.2 把导数移到 $\phi$；$|\operatorname{div}(fF)|\le CdD+C1_{q<d}(|Y_L|+\sqrt q D)$。因 $\|U\|_2\le C$，Cauchy 并吸收给
\[
       \int_{q<d}\phi^2|Y_L|^2\le
             C\sqrt d + C\int_{q<d}|U|^2 .
\]
可先对 $f$ 光滑逼近，或逐个光滑盒使用 Lipschitz 链规则。最后 $\int\gamma/n\le C$，$|U|\le\log(\gamma/n)$，且 $q<d$ 时 $\gamma/n\ge d^{-1/2}$，得 (49)。分层和首式即 (50)。特别地，极端倾角处加速度的候选缺陷只剩两个横向分量。


## 13. 由 Hölder lapse 到真空内域的几何图，及接近边界的统一估计

这部分是比 $\mathcal P\Gamma$ 的平方积分更直接的几何应用。设在有界坐标盒（可仅为边界的一侧）中，$g$ 光滑真空，在逼近边界时相对固定坐标有统一的连续模，局部近 $\eta$。假设有一把物理时钟，乘积图极大、$c\le n\le1-c$，法向 $N$ 一致坐标有界，且
\[
                   \operatorname{osc}_{B_r} n\le C r^\alpha,
                          \quad 0<\alpha\le1 .
 \tag{51}
\]
只要求内球。**不要求**原图 $\|\partial g\|_2$ 的任何尺度界。设 $\beta=\alpha/2$。以下证明存在统一 $r_0>0$，使每个半径 $r<r_0$、扩大固定倍仍在给定域内的球，在固定内比例上有几何坐标 $X$，$X^0,\dots,X^3$ 为 $G=g+2N^\flat N^\flat$ 的调和函数，坐标变换双 Lipschitz 常数统一，且
\[
  \|g_X-\eta\|_\infty+\|G_X-I\|_\infty+\|N_X-e_0\|_\infty\le C r^\beta,
  \qquad [g_X]_{C^\beta}+[G_X]_{C^\beta}+[N_X]_{C^\beta}\le C,
 \tag{52}
\]
\[
        \int_{B_s} (|\partial g_X|^2+|\partial G_X|^2+|\partial N_X|^2)
                                \le C s^{2+2\beta}              \tag{53}
\]
在相应内球上成立。相同结论也适用于任意未来单位方向，只要 $N$ 一致有界、每个内立方满足 $M_{Q_r}(B_0)\le C r^\beta$；不要求它是预设的坐标基向量。

### 13.1 逐球选架与 Morrey 界

§10.1 的第一段给 $M_{Q_r}(B_0)\le C r^\beta$。$G$ 在小内立方的 BMO 半范数一致趋零。为包括接近边界时只能按固定比例扩大的球，补充 §11.1 的局部紧性论证。放大反证时，极限可只是一个固定立方的内域，$N^\flat=-d\alpha_0$，$\Box_\eta\alpha_0=0$，$|d\alpha_0|_{\eta,\rm time}=1$，$N$ 一致有界。每一内小球中通过任意一点有固定短参数长度（依小球距边界）双向达到等号的直线段。沿用 §11.1 的卷积无散流，只需在该点的任意小初点球中选近乎等号的流线，再让初点球缩到该点。由双向端点的平直时间距离函数，$\alpha_0$ 在该点同时有上下光滑支撑，梯度相同且 Hessian 在固定小邻域统一有界。统一二次支撑给 $\alpha_0\in C_{\rm loc}^{1,1}$。例如比较两点处的仿射近似在距两点同阶球上的差，即得梯度 Lipschitz。分布 Bochner 于是给
\[
             0=\tfrac12\Box_\eta|d\alpha_0|_\eta^2
                    =|\nabla^2\alpha_0|_\eta^2 .
\]
可用内部卷积平滑的波解在 $W_{\rm loc}^{2,2}$ 取极限。Hessian 杀掉时间方向 $N$，故其模平方正定，$\alpha_0$ 仿射。即使极限只在开立方成立，坐标有界性也允许最后舍去薄边层。此即所需小 BMO。

在目标球的略大立方取 (37) 的**一副**架，记相应旋转联络 $A$。已知 $\|A\|_{2,Q_r}\le C r^{1+\beta}$。在任一内立方 $Q_s$，取 (43) 的无权修正测试，§9.5 在 (45) 之前的论证直接给
\[
       \|dA\|_{H^{-1}_0(Q_s;\mathrm{dual})}
           \le C s^{1+\beta}+\varepsilon(r)\|A\|_{2,Q_s},
                   \qquad \varepsilon(r)\longrightarrow0 .    \tag{54}
\]
这里左边表示对紧支二形式按梯度 $L^2$ 取对偶的模。小量来自全大立方 $M(A)$ 和 $G$ 的 BMO，故在子立方仍有效，不要求此架满足子立方的法边值。用 (45) 的无权版作用到 $A|_{Q_s}$ 在子立方的 Neumann 无散投影，其 $L^2$ 由 (54) 支付，余下是欧氏调和梯度，因原架在全盒无散。故同心小立方有
\[
         \|A\|_{2,Q_{\theta s}}
            \le (C\theta^2+C\varepsilon(r))\|A\|_{2,Q_s}
                      +C s^{1+\beta}.
\]
先固定小 $\theta$，再令大球半径充分小，使括号不超过 $\theta^{1+\beta}/2$。迭代，从任一内中心取可比 $r$ 的初始半径，得
\[
        \|\Omega\|_{2,Q_s}\le C s^{1+\beta},\qquad
              \Omega=(A,B),\quad M_{Q_r}(\Omega)=o(1).        \tag{55}
\]
以 $\Theta$ 记完整正交余架，其对 $G$ 亦为正交余架，$\nabla^G\Theta=O(\Omega)$。故 $|d\Theta|+|\delta_G\Theta|\le C|\Omega|$。这些估计不使用 $\partial g$ 的绝对值。

### 13.2 调和坐标及内部振荡衰减

在稍小球按欧氏 Hodge 分解或平均同伦取函数 $Y^a$，满足 $\|dY-\Theta\|_2\le C r\|d\Theta\|_2$。以 $Y$ 作边值解 $\Delta_G X=0$。对 $X-Y$ 作能量估计，由 $\delta_G\Theta=O(\Omega)$ 和 Poincaré 得
\[
                  \|dX-\Theta\|_2\le C r^{2+\beta}.           \tag{56}
\]
以下用立方或球皆可。记 $P$ 是 $dX=P\Theta$ 的系数矩阵，$p_s$ 为 $P$ 在 $Q_s$ 的平均，$E(s)=(\fint_{Q_s}|P-p_s|^2)^{1/2}$。有固定 $\theta\in(0,1/4)$ 使
\[
           E(\theta s)\le \tfrac12\theta^\beta E(s)
                                  +C s^\beta |p_s| .          \tag{57}
\]
证明如下。令 $\xi=dX-p_s\Theta$，则 $|d\xi|+|\delta_G\xi|\le C|p_s||\Omega|$。对截断乘 $\xi$ 用 (40) 的无权一形式版（同证），在内半球得
\[
 \|\partial P\|_{2,Q_{s/2}}+\|\nabla^G\xi\|_{2,Q_{s/2}}
       \le C\big(s^{-1}\|\xi\|_{2,Q_s}+ |p_s|\|\Omega\|_{2,Q_s}\big).
 \tag{58}
\]
因为从协变导数换到系数导数的误差 $C|\Omega||\xi|$ 由乘子界及截断后的普通 Kato 控制。避免误取 $|\partial\Theta|$ 作为此误差。

若 (57) 在趋零尺度、任意增大的末项常数下失败，放大到单位立方，除以 $E(s)$，则 $s^\beta |p_s|/E(s)\to0$。归一化 $P-p_s$ 由 (58) 在内半立方 $L^2$ 紧。$G$ 由小 BMO 一致有界并在测度中趋于常数。$\Theta$ 的每行同样在测度中趋于某个常余架。事实上其外微分趋零，余微分方程给密度逆度量乘该行的散度趋零，模由 (55) 缩放后为 $O(s^\beta)$；用 div–curl 和一致椭圆的极限，得内域强 $L^2$ 收敛。极限为常度量的闭且余闭单位一形式，由平直 Bochner 必为常数。因此除以 $E(s)$ 的 $\xi$ 极限是常度量闭且余闭一形式，归一化系数极限调和，内半立方平方平均一致有界。小立方上的均方振荡根至多 $C_\Lambda\theta$。取 $C_\Lambda\theta<\theta^\beta/2$ 矛盾。此即 (57) 的定性紧性证明，常数可取统一。

由 (56) 有初始 $|p_r-I|+E(r)\le C r^\beta$（内中心取可比半径）。联用 (57) 和 $|p_s-p_{\theta s}|\le C_\theta E(s)$，先在 $|p_s|\le 2|I|$ 范围迭代，再用几何级数保持这一范围，得 $E(s)\le C s^\beta$，$|P-I|\le C r^\beta$。Campanato 及 (58) 给 $[P]_{C^\beta}\le C$、$\int_{Q_s}|\partial P|^2\le C s^{2+2\beta}$。因 $G_X^{-1}=PP^t$，$g_X^{-1}=P\eta P^t$，$N_X$ 为 $P$ 的时间列，即得 (52)–(53)。

最后说明坐标的单射性。$X$ 在所得内球的微分及其逆一致有界。取像中心附近的固定小比例球，以原中心作初值提升直线段，提升长度受控，不能跑出大内球。得到一支光滑局部逆定义在整小像球上，且 Lipschitz 常数统一。再缩小原球，使每条从中心发出的原直线段的像都落在该小像球，沿像路径的提升唯一，故此支确是原球上单射图的逆。这给所需固定比例域；正则性也可先由 $W^{1,6}$ 规及光滑度量的内椭圆性逐步取得。


## 14. 拼到整片 Lipschitz 边界的 Hölder 图

以下把 §13 的内球结论变成单张逼边图，避免只取得一列不相容的内盘。假设的单时钟与 (51) 仍是额外条件。在一侧
\[
       \mathcal O=\{(t,x): s=t-f(x)>0\},\qquad f\text{ 为 Lipschitz},
\]
局部有 §13 的条件，$g$ 在原图连续延到边。取相反侧时把 $s$ 的号反过来。则缩到任一边点附近，有一张双 Lipschitz 图 $Y$，内侧光滑，其中 $g_Y,G_Y,N_Y$ 延至边界为 $C^\beta$；特别 $g_Y$ 有局部非退化的 $C^\beta$ Lorentz 延拓。这里首先是几何图的结论，不能由 Hölder 本身推出新图有 $W^{1,2}$ 延拓。下面给出拼接和界，尤其说明如何避免在任意细的相邻边界格上遗留早期固定的旋转误差。

### 14.1 固定形状的层块

固定大 $L$ 和稍后才固定的小 $\theta\in(0,1/20)$。对横向中心 $v$ 和尺度 $h$，用域
\[
       |x-v|<L h,\qquad \theta h/4<s<8h .                     \tag{59}
\]
所有构造留稍大的固定余量。以下 $C$ 只依前述统一界和 $L$，$C_\theta$ 还可依 $\theta$。在 (59) 上可以取一张图 $X_{h,v}$，满足如下性质。

* 微分及其逆有与 $\theta$ 无关的统一界。图与 $g,G,N$ 的关系同 (52)，但用 $C_\theta h^\beta$ 及 $C_\theta$。在半径 $r$ 的小内球上 (53) 也可用 $C_\theta$。
* 在任意相邻同尺度块或相邻父子尺度块的局部交叠区，转移映射的微分距一固定的 $\operatorname{diag}(1,R)$ 至多 $C_\theta h^\beta$，$R\in SO(3)$，并有 $C^\beta$ 半范数 $C_\theta$。这里用同一取向，交叠区留固定余量，尺度较小时取较小的 $h$。二阶导数的局部平方积分也满足 (53)。
* 每一块可给一组仿射函数 $L_{h,v}(X_{h,v})$，线性部分和逆的范数统一，且与原坐标 $(t,x)$ 的偏差在块上一致 $o_\theta(h)$，即固定 $\theta$ 后比 $h$ 小任意固定倍。只在取分割函数时用这个粗近似，**不对它要求 Hölder 误差**。

证明如下。以 §13 的固定内比例球作有限覆盖，按 $h$ 重缩时球半径有依 $\theta$ 的正下界。两局部图的转移 $Z$ 满足 $dZ$ 的全部欧氏奇异值为 $1+O_\theta(h^\beta)$，由正定 $G$ 的 (52) 即得。在小凸内球上一致接近刚体至 $O_\theta(h^{1+\beta})$。确实两方向的直线段长度比较可先用逆支缩球；再选一个非退化单形比较各点至其顶点的距离，极分解校正其线性部分即可。因为两图均为 $G$ 调和，对转移分量在重缩域做散度型内 Schauder 估计，扣去刚体后，右端是 $C^\beta$ 大小 $O_\theta(h^\beta)$ 的向量场散度，零阶误差同阶，故得微分的同阶 $C^\beta$ 界。时间列由 $N$ 的 (52) 控制，旋转可取 $\operatorname{diag}(1,R)$。转移二阶导数的平方界由联络变换和 (53) 得。局部之间再由重叠比较统一。

为说明这里有限拼接无拓扑假设，可将 $(s,x)$ 的长方体略扩后剖成固定细网格，使每个顶点星都落入一个局部图的余量球；$s=t-f(x)$ 只在选网格时使用。相邻图的上述近刚体统一转移，沿一棵树旋转和平移至同一标号。在三重交叠的环上，近刚体乘积距恒等的线性误差 $O_\theta(h^\beta)$，平移误差 $O_\theta(h^{1+\beta})$，由对直径可比于 $h$ 的小交叠球的函数和微分比较得。网格任意环可用有限个单形面填充，故树外相邻对也满足同阶估计。取局部图中半径可比 $h$ 的光滑球截断，归一化和作拼接。可先把网格步长选得远小于内球余量，用以顶点为中心的这种球截断覆盖；让支撑落在略大顶点星内，或将相交顶点以固定小网格路径比较。每个局部图中的梯度、Hölder 梯度和二阶导数尺度分别为 $O_\theta(h^{-1}),O_\theta(h^{-1-\beta})$ 和相应的 $L^2$ 界，乘上相邻图的值差及导数差后保留 (52)、(53)。例如小球半径 $r\le h$ 上的平滑二阶代价 $h^{\beta-1}r^2\le r^{1+\beta}$。也可用若干立方相交至凸的网格覆盖代替顶点星。对邻块转移再经有限覆盖中共同的较小球比较即可；转移不必整体调和。

最后把尺度 $h$ 归一，在任意反证列的子列上，图域趋于一固定 Lipschitz 形状。§13.1 的局部论证给 $G$ 在紧内域趋于常矩阵。在各小球上 (55) 的余架由 div–curl 强趋于常数，(56) 给局部图趋于仿射。拼接图因重叠误差趋零而仅有一个仿射极限，其微分和逆有与 $\theta$ 无关的界。双 Lipschitz 形状给一致收敛，可在略大块上先作论证。这给第三点，也给整块单射。若两点距离相对 $h$ 有正下界，用仿射近似；若趋零，则同在一有效小内图中，拼接相对它在微分上接近固定刚体。故结论对全块成立。

### 14.2 递推仿射标号

尺度 $h=h_0,\theta h_0,\theta^2 h_0,\ldots$，每层横向用 $h$ 网格。将给每一块一个**一般仿射**标号 $J_{h,v}$，线性部分与逆有统一界，记 $Y_{h,v}=J_{h,v}X_{h,v}$。相邻指中心距离 $\le L_1 h$，其中固定 $L_1$ 远大于分割的覆盖倍数，$L\gg L_1$。令 $D_h$ 表示相邻对在共用内区的上界
\[
        h^{-1}|Y_{h,v}-Y_{h,w}|
                    +|dY_{h,v}-dY_{h,w}| \le D_h .           \tag{60}
\]
梯度模可以用原坐标，比较梯度**变化**则必须在块图中做。内区取 $s\in[\theta h/2,6h]$ 及横向相邻中心的固定倍邻域。最上层只在一个横向 $O(h_0)$ 的区域开工，直接用同一较大块图作所有初始标号，$D_{h_0}=0$。往下用收缩的横向区域，逐层保留 $C h$ 余量；这些宽度总和有限，初始块的常数可相应扩大。或先在初始大块的中央固定边片取所有所需祖先。

以 $L_{h,v}(X_{h,v})$ 的后三个分量作横向近似位置，在中心 $v$ 附近取固定形状、尺度 $h$ 的横向光滑截断，归一后权为 $\lambda_{h,v}$。因粗误差 $o_\theta(h)$，覆盖性成立，且有统一有界的重叠数。它们只在同层内段使用。记
\[
                     Z_h=\sum_v\lambda_{h,v}Y_{h,v}.
\]
在同一支上的各块图内 $\|d\lambda_{h,v}\|_\infty\le C/h$。在一个父层局部图中比较相距 $\ell\le C h$ 的点，梯度差至多
\[
                    C\ell/h^2+C_\theta h^{\beta-1}.          \tag{61}
\]
第一项来自固定光滑截断的二阶导数，第二项来自转移微分距常数的误差。前一项常数与 $\theta$ 无关，因为转移微分本身有统一界。若比较沿块内短路径，分段用同一组相邻块即可。

设父层尺度 $H=h/\theta$。在每个子中心 $p_v=(f(v)+2h,v)$，取 $Z_H$ 相对于 $X_{h,v}$ 的一阶 Taylor 仿射函数为 $J_{h,v}$。在相邻子中心和 $s$ 位于 $[h,4h]$ 的共同内段，父层的 $Z_H$ 在这一子图中的**微分振荡**至多
\[
                      C\theta D_H+C_\theta H^\beta .          \tag{62}
\]
说明该递推的常数。先扣一个共同父图的仿射预测 $Y_{H,w}$。余下是权乘相邻父预测的差。求导后，一项为权乘导数差，另一项为权导数乘值差。前者的振荡中，权的变化代价是 $C(h/H)D_H$，其余来自各父图到子图的转移微分误差。后者用 (61) 乘 $H D_H$，加 $C/H$ 乘父预测差在长度 $O(h)$ 路径上的变化 $O(h D_H)$。扣去项自身的微分振荡也至多 $C_\theta H^\beta$。这里走在 $s\asymp h$ 的带内，路径长界的常数只依 $L_1$ 及边界 Lipschitz 常数。$D_H\le1$ 和标号矩阵的统一界先作连续性范围。

故子预测与父层插值 $Z_H$ 在此段上的缩放值差和微分差均由 (62) 控制。比较两子预测，再用同层转移近仿射性把相邻误差传至 (60) 的整个子层内区，得
\[
                         D_h\le C_1\theta D_H+C_\theta H^\beta,
 \tag{63}
\]
其中 $C_1$ 不依 $\theta$。传递时只用微分距常数的误差及长度 $\le C h$ 的路径，故不会按子层细格数乘大 $D_H$ 的系数。取 $\theta$ 使 $C_1\theta<\theta^\beta/2$。于是 $D_h\le C_\theta h^\beta$。子标号的线性部分距某个父标号线性部分右乘 $\operatorname{diag}(1,R)$ 至多 $C D_H+C_\theta H^\beta$。这些误差沿祖先链可和，$h_0$ 充分小后保持所有矩阵及逆的统一界与 $D_H\le1$。这也解释为何须传递仿射一阶量，不可只在边界树上按固定转角逐层平移。

### 14.3 最终拼接和边界

在 $s\asymp h$ 的过渡段混合 $Z_h,Z_H$，例如在 $[h,3h]$ 内切换，$3h\le s\le H$ 仅用 $Z_H$。取横向块图中原坐标的仿射近似，用按小固定倍 $h$ 光滑化的 $f$ 代替边图，组合成 $s$ 的光滑近似；在同层按 $\lambda_{h,v}$ 平均，误差小于 $h/10$。因此可作光滑切换且在块图中导数估计同前。**切换时不直接微分原坐标 $t,x$ 与边图 $f$**。令所得图为 $Y$。由 (62)–(63)，在任一 $s\asymp h$ 的固定比例小邻域内，
\[
   h^{-1}|Y-Y_{h,v}|+|dY-dY_{h,v}|\le C_\theta h^\beta
\]
对所用同层预测成立，且在 $X_{h,v}$ 中微分 $C^\beta$ 半范数统一有界。后者由 (60) 的值、微分误差，转移 $C^\beta$ 界及尺度截断的导数界直接作乘法估计。二阶导数的 $L^2$ 局部界同 (53)，用相邻转移的 (53) 和光滑分割的尺度二阶界即可。对单层段用该层尺度，二者至多差一个固定因子。

由此在原域中把 $g_Y,G_Y,N_Y$ 当作矩阵、向量值函数，它们在每个上述小邻域都有统一 $C^\beta$ 界。跨到不同深度也有同一指数：两点相距 $d$，若不在一有效内邻域，先各沿增加 $s$ 的方向按几何级数连到深度 $C d$，再在该层横连，误差和为 $O(d^\beta)$。这里若原深度大于 $d$ 的固定倍则两点已可在一内邻域比较。故这些系数在原侧延至边界，保持 $G_Y$ 的一致正定及 $g_Y$ 的一致非退化。

$Y$ 自身有统一 Lipschitz 上界，局部微分有下界。为核实到边界的单射性，若一对趋近同一边点的点距为 $d\to0$ 而像距为 $o(d)$，在深度比 $d$ 大任意固定倍时用内图的局部逆即排除。否则按 $d$ 重标，在内侧极限 Lipschitz 上图域的任意紧部，$Y$ 的归一化极限为单一非退化仿射映射。确实 §13.1 给 $G$ 在此趋于常数，任一固定内小球上由第一段的预测、§14.1 的粗仿射近似得 $Y$ 一致逼近某个非退化仿射。交叠使全域同一。由沿深度方向的统一 Lipschitz 控制，该极限也决定趋边点的像，矛盾。故缩到该边点的某邻域，$Y$ 双 Lipschitz 至闭侧。转到像域，所得 $C^\beta$ 结论不变。在边点附近将各系数用 Hölder 延拓到邻域并保持对称，连续性保证 Lorentz 符号。此处不声称外侧满足真空方程。一个自动的弱导数范围是内侧 $W^{1,p}$，$1\le p<1/(1-\beta)$，由 (53) 在深度 $h$ 的球覆盖后分层求和。$p=2$ 的端点不能由这条求和推出。


## 15. 加上积分条件时新图同时保留 $W^{1,2}$

### 15.1 条件

在 §14 的条件上再有
\[
                      \int_{\mathcal O_{\rm loc}} B_0^2<\infty
 \tag{64}
\]
时，可以使同一新图上的 $g_Y,G_Y,N_Y$ 同时有 $C^\beta\cap W^{1,2}$ 延拓，且若原图 $g$ 在内侧亦属 $W^{1,2}$，则坐标变换两个方向在内侧属于 $W^{2,2}$。本段之所以单列，是 (53) 的简单边层求和会丢端点。特别重要的充分条件是 **lapse 在原坐标中 Lipschitz**，此时 $\alpha=1,\ \beta=1/2$，(64) 自动成立。确实 $w=n/\sqrt{1-n^2}$ 在乘积图上梯度一致有界，在 $\Delta_\mathcal S w=w|\mathcal K|^2$ 中测试距边大于 $h$ 的边层截断乘固定局部截断。截断梯度 $L^1$ 一致有界，因 $s=t-f(x)$ 是 Lipschitz，图体积与原坐标体积统一可比。分部并令 $h\to0$ 给 (64)。只要内侧平行层上的 $|dw|$ 积分有一列统一上界，同一论证仍可用。

### 15.2 补足逐块能量

先在 §13 的小球上记 $b_r=\|B_0\|_{L^2(\text{略大球})}$。由 (37)、(56) 有
\[
       \|\Omega\|_2\le C b_r,\qquad
                     \|dX-\Theta\|_2\le C r b_r .
\]
用 (58) 的证明对 $dX-\Theta$ 而非减平均值的量，得目标内球上 $\|\partial P\|_2\le C b_r$，因此
\[
       \|\partial g_X\|_2+\|\partial G_X\|_2+\|\partial N_X\|_2
                       \le C b_r .                             \tag{65}
\]
两图的转移二阶导数由 Levi-Civita 联络变换有同一界。于是，在任一可比尺度的内共同球，用 Poincaré 两次，转移与某个刚体的缩放值误差和导数误差之平方平均根皆 $\le C b_r/r$。这里刚体可保持时间轴，因为 $P-I$ 的平方平均根也 $\le C b_r/r$，所以某个常数矩阵近似转移微分后，至 $\operatorname{diag}(1,SO(3))$ 的距离同阶。相同选取同时享有原来的 Hölder 尺度界，可取平均矩阵的最近旋转，以平均位置定平移。对 §14.1 的固定数目拼合，将 $b_r$ 改为略大层块的 $B_0$ 平方积分根，常数为 $C_\theta$。在三重交叠比较刚体时，用矩阵及仿射函数在小球上的均方模控制常系数；各支分割的一、二导数乘相邻误差，用带 $L^2$ 的误差界，若分割的二阶导数来自转移二阶导数，直接用其 $L^2$ 界乘已有的统一值差。故拼合后的块图仍有 (65) 及转移的二阶 $L^2$ 界。

为书写递推，记
\[
 e_{h,v}=h^{-1}\|B_0\|_{2,\widetilde Q_{h,v}},
\]
$\widetilde Q_{h,v}$ 是含所用同层重叠和相邻比较余量的固定扩大块，保持 $c_\theta h<s<C_\theta h$。可在右边各加有限个相邻尺度的同类量。因 $\theta$ 已固定，
\[
                   \sum_{h,v} h^2 e_{h,v}^2\le C_\theta\int B_0^2 .
 \tag{66}
\]
在尺度 $h$ 归一的块上，任一相邻转移的二阶导数 $L^2$ 及相对某单一仿射的 $W^{1,2}$ 误差 $\le C_\theta e_{h,v}$，可同时取到 §14 的一致和 Hölder 误差界。

### 15.3 平均一阶数据及平方求和

§14.2 中仅改一处：子标号不取单点一阶 Taylor 式，而在 $p_v$ 的固定小比例内球取平均一阶式。具体在 $X_{h,v}$ 的球上取父层插值的平均微分，再使值差平均为零。§14.2 的上确界递推原样成立，因为平均不超过相应统一误差。另设 $d_{h,v}$ 是 $Y_{h,v}$ 与同层相邻预测的缩放值差及微分差的平方平均根的最大值。平均在该中心 $s\asymp 2h$、半径固定小倍 $h$ 的球上，球半径比例和邻居阈值均不依 $\theta$。有
\[
 d_{h,v}
   \le C_2\theta\,\max_{w\sim v} d_{H,w}
             + C_\theta \sum_{w\sim v}
                   (e_{H,w}+\text{相邻子块的 }e\text{ 之和}),\qquad H=h/\theta .
 \tag{67}
\]
$w$ 在横向距 $v$ 为固定倍 $H$ 内；为避免重复，式中只使用实际存在的块。**首项常数独立于 $\theta$**。以下给出这一点的论证。

在任一子块的共同核心，以一个父图为工作图。父预测和所有参与分割的父标签仿射近似位置，先代以该工作图中的真正仿射函数。由 (65) 和 Poincaré，其缩放 $W^{1,2}$ 误差至多 $C_\theta e$，这里 $e$ 表示 (67) 的末项和。可先在父中心取平均一阶式，再沿交叠块传送，允许固定 $\theta$ 的损失。具体而言，父层各相邻预测的仿射差在父核心的均方模 $\le C d_{H,w}+C_\theta e$，所以在整个相关父块上，线性部分及除 $H$ 的零阶部分至多 $C\max d_{H,w}+C_\theta e$，其中第一常数只依父核心的固定占比以及目标块直径与 $H$ 的比，不依深度的下限。上述仿射替换可同时取到 $o_\theta(1)$ 的一致缩放误差，因 §14 的近仿射性质和均值选取。故光滑横向分割的分母在替换后仍有固定正下界。在组成加权和时先扣一共同父预测，所有剩余函数在缩放后有统一的一阶上界，乘法与固定光滑组合使替换误差在缩放 $W^{1,2}$ 中仍 $\le C_\theta e$。可在一小段共同区域使用一组固定参与者，包括截断在该区可能刚好为零的邻居。

替换后，父插值为若干仿射函数用光滑尺度 $H$ 的权组合，在工作图中二阶导数的大小至多
\[
                 H^{-1}\big(C\max d_{H,w}+C_\theta e\big).
\]
过到子图时再将工作图与子图间的转移换成一个仿射，误差在子尺度 $W^{1,2}$ 至多 $C_\theta e$。故在一组相邻子核心上，相对单一仿射的缩放均方一阶误差至多 $C\theta\max d_{H,w}+C_\theta e$。取各子核心的平均一阶式并用相邻子转移比较，得 (67)。这个论证避免从二阶导数的 $L^2$ 界估计任一指定点的导数。

令 $D_h^{(2)}=(\sum_v h^2 d_{h,v}^2)^{1/2}$。一个父邻域参与的子中心数至多 $C\theta^{-3}$。故 (67) 给
\[
           D_h^{(2)}\le C_3\sqrt\theta\,D_H^{(2)}
                                  +C_\theta E_h^{(2)},
          \qquad \sum_h (E_h^{(2)})^2\le C_\theta\int B_0^2 ,
\]
其中 $E_h^{(2)}$ 收集 (66) 的相邻层。最初选择 $\theta$ 时同时要求 $C_3\sqrt\theta<1/2$，与 §14.2 相容。几何级数给 $\sum_h (D_h^{(2)})^2<\infty$。与 §14.3 同样拼接，块内从工作图到 $Y$ 的二阶导数平方积分至多 $C_\theta h^2$ 乘参与的 $d,e$ 平方和。对二阶分割项，用光滑部分的 $O_\theta(h^{-2})$ 乘值差的 $L^2$，导数分割项用 $O_\theta(h^{-1})$ 乘微分差的 $L^2$；转移的二阶项直接用 (65) 和其他因子的缩放一致界。相邻层切换处的缩放平均误差已由 (67) 的证明同时控制。于是 (65)、(66) 和刚得的求和给目标三组系数在整片新图中的内侧 $W^{1,2}$。若原有 $\partial g\in L^2$，两个方向的坐标 Hessian 再由联络变换式和双 Lipschitz 界得 $L^2$。

### 15.4 保持两种正则性的延拓

像域为局部双 Lipschitz 的半盒像。可直接在外侧 Whitney 立方作内侧平均延拓。说明用于本处的细节。对每一外立方，选最近边点，并于其原像处沿内深度增加可比边长的距离，取像域中一个可比比例的内球，以内球平均作外立方标号。相邻外立方的内球可在同量级深度用有界数个重叠球连接，因原图为 Lipschitz 上域且 $Y$ 双 Lipschitz。各尺度这些链的重叠数统一有界。标准光滑 Whitney 分割后，$C^\beta$ 由相邻平均值差 $O(h^\beta)$ 和跨尺度求和保持。梯度平方在外立方的积分由连接内球链上的梯度平方积分控制，来自 Poincaré 和分割导数界。为核实弱导数穿过边界，可在离边小于 $h$ 的两侧同时临时改用尺度 $h$ 的内球平均插值，和原函数在深度 $[h,2h]$ 混合。由同一内球链和 Poincaré，临时函数 $W^{1,2}$ 一致有界，且一致收敛；故极限是跨边 $W^{1,2}$。最后缩小邻域保持 Lorentz 符号。

以上仅是有额外几何时钟条件的正则性提高。$C^{1/2}\cap W^{1,2}$ 图仍不足以调用光滑真空发展的 Cauchy 唯一性。对一般连续弱出口，尚无从延拓定义取得 (51)、(64) 或有界倾角的论证。


## 16. 在非时类边图上将 (64) 化为半阶边值条件

此处再用原题已有的 $\int|\partial g|^2<\infty$。假定 §14 的 Lipschitz 边图在原延拓度量中非时类，即在适配的近直坐标 $|Df|\le1+o(1)$（无时序相关即给这一点），并保持单把极大乘积时钟、$c<n<1-c$、有界法向。证明如下改进。

* 若 $\int|dn|^2<\infty$，则 $\int|\nabla^g N|^2<\infty$。只在此条不需要 $n$ 的一致连续性。
* 如果 $n$ 一致连续，且在逼边的一列平行内层 $s=s_j\downarrow0$ 上，$w=n/\sqrt{1-n^2}$ 的局部 $H^{1/2}$ 模一致有界，则上述两个积分都有限。
* 特别，(51) 的 $\alpha>1/2$ 即足够给 §15 的同时 $C^{\alpha/2}\cap W^{1,2}$ 图。含更一般的统一模 $\omega$ 且 $\int_0^1\omega(r)^2\,dr/r^2<\infty$ 时亦给两个平方积分。最后这个条件本身若不指定幂次，只作积分结论使用。

### 16.1 沿非时类图的二阶子式

固定 $(s,x)$，令 $v=N^x/N^t$，$F=D f(x)$，$H=(\partial_{ij}\tau)_{1\le i,j\le3}$ 是**原图**的空间 Hessian，$E=|\partial g|+|\partial n|$。由 $d\tau=-N^\flat/n$ 的模，$|N^a\partial_{ab}\tau|\le C E$。又 $N\log n=-(1-n^2)\Theta$ 控制 $\Theta$，从而 $|\Box_g\tau|\le C E$。把原盒缩小至 $g$ 任意近 $\eta$，由有界倾角可固定 $|v|\le v_0<1$。消去时间导数给
\[
 \partial_{ti}\tau= -v^k H_{ki}+O(E),\quad
 \partial_{tt}\tau=v^i v^k H_{ik}+O(E),\qquad
      (I-vv^t):H=O(E)+O(\|g-\eta\|_\infty)|H| .                 \tag{68}
\]
令
\[
       b_j(x)=(\partial_j\tau)(s+f(x),x),\qquad
             A_{ij}=\partial_{x_i} b_j
               =\big((I-Fv^t)H\big)_{ij}+O(E).
\]
不要将 $b$ 换成 $\tau$ 在边层上的梯度，否则会错误地需要 $D^2 f$。核心代数是第二基本对称式
$\sigma_2(A)=\tfrac12((\operatorname{tr}A)^2-\operatorname{tr}(A^2))$，即三个主二阶子式之和。存在统一常数使
\[
                    -\sigma_2(A)\ge c_1 |H|^2-C_1 E^2 .       \tag{69}
\]

给出需核实的三维正性。先取 $D=I-vv^t$，$S=D^{1/2} H D^{1/2}$，$\operatorname{tr} S=0$，$|F|\le1$。由 $\operatorname{adj}S=S^2-\tfrac12 |S|^2 I$，
\[
    \det D\ \sigma_2((I-Fv^t)H)
             =\operatorname{tr}\big((S^2-\tfrac12|S|^2 I)W\big),
    \qquad
    W=\operatorname{sym}\big[D^{1/2}((1-F\cdot v)I+Fv^t)D^{1/2}\big].
\]
旋转使 $v=u e_3$，$F=(y,0,z)$，记 $a=1-uz,\ d=1-u^2$。$W$ 的对角为 $a,a,d$，仅非零的非对角对是 $W_{13}=W_{31}=uy\sqrt d/2$。故
\[
 (\operatorname{tr}W)^2-2\operatorname{tr}(W^2)
        =d(4a-d-u^2 y^2)\ \ge d(1-uz)(3-uz)>0 .
\]
$W$ 正定，亦可由这个不等式和正迹推出。在 $W$ 主轴下，$S$ 的各非对角平方在上式右边的系数是剩余特征值的负数。对角的无迹平面，需 $\sum_i(\operatorname{tr}W/2-\lambda_i) S_{ii}^2>0$，两两系数和为剩余特征值，消掉第三个分量后二阶行列式为 $\big((\operatorname{tr}W)^2-2\operatorname{tr}(W^2)\big)/4>0$。故严格负定。$|v|\le v_0<1$ 保证统一余量。$|F|\le1+o(1)$ 仍然成立，(68) 的小迹误差及 $O(E)$ 项由 Young 吸收，得 (69)。

固定内支横向截断 $\chi(x)$，沿每层对 (69) 积分。$\sigma_2(\partial b)$ 为散度，例如两倍等于 $\partial_i(b_i\partial_j b_j-b_j\partial_j b_i)$。$b$ 一致有界，故分部后由 $\chi|d\chi|(|H|+E)$ 支付。Lipschitz 边图上 $b$ 在每一固定内层局部 Lipschitz，子式恒等式由普通平滑逼近即可。因而每层均有
\[
       \int\chi^2 |\partial^2\tau|^2\,dx
                 \le C\int(\chi^2 E^2+|d\chi|^2)\,dx .
 \tag{70}
\]
该式**没有**在 $s$ 端面的通量，允许先乘任意非负 $\phi(s)^2$ 再在任意内层之间积分。换元 $dt\,dx=ds\,dx$。所以第一条成立。

### 16.2 边层吸收

在一块足够小的内侧邻域，$\operatorname{osc} w$ 可小于任意预设 $d_1>0$。每层 $s=s_j$ 的数据作延拓 $h_j$ 到 $s\ge s_j$，保持 $w$ 的值域并有局部 $\|dh_j\|_2\le C$。这是半空间 $H^{1/2}$ 迹的标准右逆，缩小横向域后取，最后夹到值域。若直接用连续模，可取尺度 $s-s_j$ 的非负空间卷积，所有导数至多 $C\omega(s-s_j)/(s-s_j)$，故得到上述平方界。因 $f$ Lipschitz，回到原图成本统一。

令 $\zeta=\chi(x)\phi(s)$，$\phi$ 在小深度为一，在邻域的内端前消失。在 $\Delta_\mathcal S w=w|\mathcal K|^2$ 的区域 $s>s_j$ 上拿 $(w-h_j)\zeta^2$ 测试，端层迹为零。度量可比及分部吸收给
\[
     \int_{s>s_j}\zeta^2|dw|^2
       \le C+C d_1 \int_{s>s_j}\zeta^2
                             (|\partial^2\tau|^2+|\partial g|^2).
\]
由 (70) 和 $|dn|\le C|dw|$，右侧至多 $C'+C''d_1\int\zeta^2|dw|^2$。先取 $d_1$ 小，再定截断常数；$C''$ 只依椭圆性、倾角和边图的统一界。吸收且令 $j\to\infty$ 即证。注意用的是**内层上一列真实半阶界**，不能仅从延拓图中度量 $W^{1,2}$ 推测时钟有这种边值。


### 16.3 边图另有单侧二阶界时，只需真正边值

再给 (51) 且 $0<\alpha\le1/2$ 的一个改进。假定 $s=t-f(x)$ 的 $f$ 局部半凸，即 $D^2 f\ge-C I$，或更一般地在内侧有分布上界
\[
                      \Delta_{\mathcal S} s\le b,\qquad b\in L^2 .
\]
前者推出后者，因为乘积图极大，环境标量 $s$ 限制在图上的 Laplace 只取环境 Hessian 的切向迹。该上界由 $C(1+|\partial g|)$ 支付，不出现时钟 Hessian；半凸时用横向光滑逼近。相反侧须对选定为正的 $s$ 保持同向上界。在这附加条件下，只要求真正的边值 $w|_{s=0}\in H^{1/2}_{\rm loc}$，即可推出 (64)。不需要内层的一致 $H^{1/2}$ 假设。

以边值按尺度 $s$ 作空间光滑延拓 $h$，则 $|w-h|\lesssim s^\alpha$ 且 $\int |dh|^2<\infty$。后一条也可由卷积核导数有零均值及分数阶差分模积分直接得到。取
\[
              1-2\alpha<\lambda<1,\qquad
              \rho_r=\min(1,(s/r)^\lambda),\quad u=w-h .
\]
按图度量在 $s<r$ 有
\[
       \Delta_{\mathcal S}\rho_r
           \le C_\lambda\rho_r b^2-c_\lambda \rho_r/s^2 ,
\]
因为 $|ds|_{\mathcal S}$ 有正下界，凹幂的负二阶项吸收一次项，$s=r$ 的额外测度也非正。用 $\zeta^2\rho_r u$ 测试 $\Delta_\mathcal S w$，$\zeta$ 同 §16.2。将含 $u\,du\cdot d\rho_r$ 的项按 $\tfrac12d(u^2)$ 分部，保留 $c_\lambda \rho_r u^2/s^2$ 的一部分，用来吸收 $u\,dh\cdot d\rho_r$ 和截断交叉项。得到
\[
       \int \rho_r\zeta^2 |dw|^2\le
           C+C d_1\int \rho_r\zeta^2
                       (|\partial^2\tau|^2+|\partial g|^2).
\]
为使分部严格，先把 $\rho_r$ 在 $s<2l$ 改成单调光滑接到 $s=l$ 的零，$l\ll r$。可取乘一个非降光滑截断的平方。此段正的二阶成本及 $|d\rho|^2/\rho$ 由 $C r^{-\lambda}l^{\lambda-2}$ 控制，一次 $b$ 项用同样估计和 $b^2$。额外误差至多 $C r^{-\lambda}l^{\lambda-1+2\alpha}$，固定 $r$ 时趋零。对改过的权直接沿每层应用 (70)，因其只依 $s$，吸收与 §16.2 一样。先令 $l\to0$，再令 $r\to0$，即证。这里不能将半凸性归给任意连续延拓中的非时类边图。


还可把上界放宽至 $\Delta_{\mathcal S}s\le b+C\,dt\,d\mu(x)$，其中 $\mu$ 为局部有限非负测度，密度按图体积作等价转换。譬如 $Df$ 局部有界变差即给这种上界，不限 Hessian 符号。上证中关于测度的额外成本至多
\[
 C\int d\mu(x)\int_0^r r^{-\lambda}
                              s^{\lambda-1+2\alpha}\,ds
                 \le C'\mu(\operatorname{supp}\chi)\,r^{2\alpha}.
\]
严格地，先把边图只在空间变量平滑化，以其对应 $s_\nu$ 作截断、权和分部，$l,r$ 固定，$|D^2 f_\nu|$ 的空间总量统一，$s_\nu\to s$ 一致，$D f_\nu\to Df$ 几乎处处。其余积分均在距边正的内域极限，再对真 $s$ 按 (70) 吸收。由 $|u|\le C s^\alpha$ 得所示上界。此处用到了边图 Hessian 的正坏部分在时间方向平移，不能把任意四维有限测度直接代入同一估计。


## 17. 自核和交接

按本轮要求，主目标始终为一般光滑完备渐近平坦四维真空的 Christodoulou 版本，泛型沿用 R1 所定的全初值拓扑。本稿没有改变这些量词，也没有解决它们。便于复核的独立结果如下。

* §3 单独给了双偏振圆柱真空中无容量例外的定量强收敛，最接近 §1 的非真空锥。与一般多方向传播还有距离。
* §4 的两参数微扰只改辅助侧壁，不微分 CMC 端盘。若 R5-L §§3–4 的极大图正则性和弱识别成立，它给一把时钟自身的 $K$ 无低 lapse 权强收敛。§5 的 $V$ 以及 §12 的纵向尾界不需 §4 的强结论。§6 已可不用低 lapse 下界检验有限倾角的一把法向。§8 用处方平均曲率端帽消掉高 lapse 的问题。
* §9 的局部架引理可独立于时钟变分复核。关键是 (40) 的 $6/7$ 吸收、(43) 中不微分度量的二形式修正，及 (46) 的小乘子改进。§11.1 说明它在任意有界、协变导数为小乘子的时间方向下可解容量例外。§11.2 是实质警告：存在平直真空列，逼使所有均匀坐标有界方向的该乘子范数发散。故固定一张图逐点要求这种方向，作为普遍路线会失败。
* §§13–16 进一步从一把好时钟逼近真实边图得较高正则性。这里一个具体推论是，原图 $C^0\cap W^{1,2}$，边图非时类，若内侧有同一把极大乘积时钟，$N$ 有界、$n$ 离开 $0,1$ 且统一 $\alpha$-Hölder、$\alpha>1/2$，则局部可取 $C^{\alpha/2}\cap W^{1,2}$ 新图；坐标变换在内侧双 Lipschitz 且 $W^{2,2}$。证明中最宜另核的是 §14.2、§15.3 的尺度递推，和 §16 的切层子式正性。切层积分完全在空间变量，不对 Lipschitz 边图的梯度再求导。
* 全问题仍需摆脱任选图中的大共同 boost、低 lapse 与真实边层缺乏统一极大时钟的困难。即使取得上述改良图，也还需把它真正接到从初值出发的动力与泛型，而非将弱图内的局部判据当作完整解。未做优先权终审；§9 引用的是标准算子输入，无独立新颖性认定。



本席第六轮主攻从 2026-12-27 06:57:54 UTC 接手，到 2026-12-27 07:58:56 UTC 记录交接，自然经过约 61 分钟。期间一次正常上下文压缩，未发生需另扣的核实故障。依当前任务停于此，下一轮等负责人调度。
