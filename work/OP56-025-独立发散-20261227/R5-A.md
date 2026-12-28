# R5 A　用三条真空流直接读出平顶压力的角梯度

只在 R13-P §5 的直顶 $Y=\partial_v$，物理侧光滑真空，至顶 $C^0\cap W^{1,2}$。下面是对 R8-F (55) 的另一种完全在原图中的定位。给出严格的顶面恒等式和有附加条件的消项，尚未推出无条件端点。全文 $A,B,C$ 作屏幕指标，$i$ 作底指标，$a,b$ 作四指标。只用物理侧。取
$$
 J=\sqrt{|\det g|},\quad \pi^{ab}=Jg^{ab},\quad
 \mu=\pi^{rv}_0>0,\qquad q_{AB}=g_{AB}|_0 .
$$
顶上 $\pi^{rA}=\pi^{rr}=0$，$g_{vi}=0$，$\pi^{AB}=Jq^{AB}$。通量迹一律取正 $r$ 分量。$\mu\mathcal K$ 以下指 R13-P §5.1 去掉 $\Omega$ 后的通量迹，避免用粗系数直接乘一般分布。

## 1　角动量源的精确顶迹

按 [R7-L §6.1](../OP56-025-GPT标准轮-20261227/R7-L.md) 的 (25) 写
$$
 F^i_B=\delta^i_B D^r-\pi^{ia}\Gamma^r_{aB}
                        +\pi^{ra}\Gamma^i_{aB},
 \quad D^r=-\partial_a\pi^{ra}-\pi^{ra}\partial_a\log J.
$$
令 $t^a_B=(\partial_B\pi^{cd})A^a_{cd}$（$a=r$ 或 $v$ 或角向，先暂只用 $a=r$），其中 $A^a_{cd}=\Gamma^a_{cd}-\delta^a_{(c}\partial_{d)}\log J$。则 $t^r_B=\partial_i F^i_B$。定义 $L_B$ 为 $F^v_B$ 在趋零薄层平均的分布极限。下式所有极限均存在，
$$
 \boxed{\displaystyle
 \mathscr T_B:=\lim_{r\downarrow0}t^r_B
    =-\partial_B(\mu\mathcal K)
       +\partial_v L_B+\partial_A S^A_B ,\qquad
 S^A_B=\mu q^{AC}\partial_v q_{CB}
    -\delta^A_B(\partial_v\mu+\mu\partial_v\log J_0).} \tag{1}
$$
这里左边极限可以取逐层分布极限。$L_B$ 属 $H^{-1/2}_{\rm loc}+L^1_{\rm loc}$。特别 $S$ 只有沿生成线的导数，(1) 没有任何屏幕二阶曲率的迹。

证明。把 $t^a_B$ 在全部四个分量补成
$$
  \widehat t^a_B=t^a_B
       -\tfrac12\delta^a_B(\partial_b\pi^{cd})A^b_{cd}.
$$
由 (25) 对每个坐标作同一个计算，它是反对称密度的散度，故 $\partial_a\widehat t^a_B=0$。径向分量不变。所有分量在体内 $L^1$，因而对固定底测试 $t^r_B$ 配对关于 $r$ 的导数绝对可积，得到逐层迹。这也说明试图对零阶压力只作一次 Bianchi 分部，必须处理这个真实端面。

$F^A_B$ 中 $D^r$ 的平均迹为 $-\mu\mathcal K-\partial_v\mu-\mu\partial_v\log J_0$。这是因为 $\pi^{rr}\partial_r\log J$ 薄层平均趋零。对其余两项先把未微分系数换成顶值，代价为 $o(1)$ 于薄层平均 $L^1$，用径向 Cauchy。$\Gamma^r_{vB}$ 的平均迹为零，$\Gamma^r_{CB}$ 为 $-g^{rv}_0\partial_v q_{CB}/2$，$\Gamma^A_{vB}$ 为 $q^{AC}\partial_v q_{CB}/2$。这些式子中法向导数前系数为零，消失的顶面分量只作切向微分。所有切向乘积均以半阶对偶读，或先把系数和度量分别在体内延拓，取强半阶切片极限。于是 $F^A_B$ 的平均迹为 $-\delta^A_B\mu\mathcal K+S^A_B$。

写 $c=g^{rv}_0$，法向项的消去另需一次 Ricci 方程。令 $P^a_B=-2\pi^{rv}Q^a_{rB}$，采用 R8-F (47) 的 $Q$。直接相加在薄层平均意义得到
$$
 L_B=\operatorname{Tr}P^r_B+
        \mu c\,\partial_B(g_{rv})_0
       +\mu(g^{vA})_0\partial_v q_{AB}.                         \tag{2}
$$
确实 $F^v_B$ 中含径向导数的两项是 $-\mu\Gamma^r_{rB}+\mu\Gamma^v_{vB}$，第二个联络的 $r$ 槽和第一个相加后，恰等于 $-2\mu\Gamma^r_{rB}+\mu c\partial_B g_{rv}$，另一个角槽与 $-\pi^{vA}\Gamma^r_{AB}$ 合并为末项。$Q^r_{rB}=\Gamma^r_{rB}$，故不需要法向分量本身的逐层界。

$P\in L^2$ 且 $\operatorname{div}P\in L^1$。局部乘截断，以底测试的调和 Poisson 延拓并加固定径向截断作分部，梯度项给 $H^{-1/2}$，源项给 $L^1$，后者因每个正深度的 Poisson 核有一致的 $L^1$ 范数。任意 $a\partial_i b$，其中 $a,b$ 是有界半阶迹，也有这一分解。取有界 $W^{1,2}$ 延拓 $A,B$，用径向分量 $A\partial_i B$、第 $i$ 分量 $-A\partial_r B$ 的体通量，其散度是两项可积乘积。由此证得对 $L_B$ 的断言，亦适用于 $S$ 和 $\mu\mathcal K$。薄层平均原动量约束即得 (1)。

## 2　Bianchi 分部留下的量

在直顶内盘固定 $r_1>0$。由上面的守恒式有
$$
 \mathscr T_B=t^r_B(r_1)+\partial_i\int_0^{r_1}\widehat t^i_B\,dr .
                                                               \tag{3}
$$
因此 $\mathscr T_B$ 至多是 $W^{-1,1}$ 型。若将 (1) 取角散度再以全底 $\Delta^{-1}$ 反演，会出现
$\Delta^{-1}\partial_B\partial_A\int\widehat t^A_B\,dr$。其角方向零阶乘子在 $\xi_v=0$ 的符号为 $k_Ak_B/|k|^2$，仅其迹部分是常数。换一种写法，直接把 $\partial_A\widehat t^A_B$ 按守恒式换成 $-\partial_v\widehat t^v_B-\partial_r t^r_B$ 时，正是 (3) 的 $\mathscr T_B$ 重现。再把这一端面换回 (1)，$\partial_B(\mu\mathcal K)$ 的系数恰为 $-1$，在纯角频率上恢复整个待估的未知量。故这条直接分部没有得到测度界。这里并未断言两种表示下各个零阶源逐项相等，也没有排除其他真空消项。

## 3　角平均的沿线原函数即使无界亦足够

这一节独立于 (1)。设直顶全盒有
$$
 \mathcal K=\partial_v(f(v,y)+a(v))+W,\qquad
 f\in H^{1/2}\cap L^\infty,\qquad
 a\in H^{1/2}_{\rm loc}(dv),\qquad W\in\mathcal M_{\rm loc}.        \tag{4}
$$
则 [R4-L §1](R4-L.md) 的定理 1 及其面积推论成立。不要求 $a$ 有界。证明对 R4-L §5 作如下改动。

先在稍大内时间窗用截断延拓 $a$，取紧支光滑单位平均核的卷积 $a_r$，$F_*=f_r+a_r$，其中 $f_r$ 是有界的 $W^{1,2}$ 延拓。卷积延拓有 $W^{1,2}$ 界，由 Fourier 缩放即可。对任意短区间 $J$ 长 $\ell$，$c_J=\dashint_J a$，有
$$
 \int_J \exp\big(\sup_{0<r\le\ell}|a_r(v)-c_J|\big)\,dv
     \lesssim \ell,\qquad
 |c_J|+\sup_{\ell\le r\le r_*}\|a_r\|_\infty
         \lesssim 1+\sqrt{|\log\ell|}.                          \tag{5}
$$
第二式用 Cauchy 对 Fourier 变量在 $|\xi|\le 1/\ell$ 及其外分开，区间平均核的 Fourier 衰减 $O((\ell|\xi|)^{-1})$ 即够。第一式可不用指数型 BMO 定理。以 $3J$ 为单位区间缩放，$a-c_J$ 的非齐次半阶范数一致有界，由半阶差商和均值控制。反射截断延拓到实线后，$L^p$ 范数 $\le C\sqrt p$，$p\ge2$，这是 Hausdorff–Young 与 $(1+|\xi|)^{-1/2}$ 的 $L^{2p/(p-2)}$ 界。局部卷积上确界由 Hardy–Littlewood 极大函数控制，$p\ge2$ 的算子范数一致，故展开指数级数即得。此处核支在单位区间，$F_*$ 取 $0<r<r_*$ 的内延拓。

取 [R4-L §2](R4-L.md) 的角半径 $s$、时间长度 $\ell=\sqrt s$、分位差 $\Delta$、未来集真深度 $R$。将该节 $\lambda$ 换成
$$
 \lambda=\min\{s,\ c_0\Delta^2\ell s^2/A_J\}.
$$
高低两块的结论保持，且 Markov 例外可任意小于固定比例。令
$g_R=R^{-1}\int_0^R F_*(r)dr$，
在 $\log(R/\lambda)-(g_R-c_J)/2$ 上使用紧支平方窗。取窗为一的固定内区充分大，覆盖 $\lambda/2\le R\le\lambda$ 且
$\sup_{0<r\le\ell}|a_r(v)-c_J|\le C_0$ 的部分。由 (5) 可使不满足条件的时间占比任意小。窗的原函数振荡仍有统一界，允许随分位下界变动。若有效支撑上 $R\ge\ell$，则
$$
 \log(R/\lambda)\ge\tfrac12|\log s|,\qquad
 |g_R-c_J|\lesssim 1+\sqrt{|\log\ell|}.
$$
后式对径向平均同样成立，将 $O(1+\sqrt{|\log r|})$ 积分即可。故小 $s$ 时整个支撑有 $R<\ell$，再用 (5) 得
$$
 \int_{J\times B_{2s}} R\,\mathbf1_{\text{窗有效}}\lesssim
                           \lambda\ell s^2 .
$$
固定 $s,\lambda$ 时有效窗也与零深度分离，因 $g_R=o(|\log R|)$ 一致成立。

现在按 R13-P §5.2 的 (23) 及 R4-L §4 的 (6)。下界只取时间中段中上述好时间，角 Poincaré 仍给 $c\ell\lambda$，最后截断项用刚证的积分界与 Cauchy 即至多 $C\sqrt{F_J\ell\lambda}$。将 $|W|$、延拓能量并入 $F_J$，得
$$
                \ell\lambda\lesssim s^2+F_J .
$$
若取的是原深度，便是 R4-L (3)。若取的是上限 $s$，由 $\Delta$ 一致有界，仍有 $\ell s\Delta\lesssim s^2+F_J$。接下来时间积分与角 Whitney 链原样成立。因此角平均产生的一维半阶原函数无需另验有界性。

这里对 (23) 只用紧支窗分部本身，没有使用 (21) 的频带计数。关于 $W$ 和粗测试的配对仍按 R4-L §5 作有界强逼近。低正深度以下的截断可在固定 $s,\lambda$ 之后选取。

## 4　用三项可分开的输入推出端点

结合 (1)–(5) 得如下条件判据。取 $\mu$ 局部 Lipschitz，$S\in L^2_{\rm loc}$，另设
$$
 \mathscr T_B=m_B+\partial_A H^A_B,\quad
 m_B\in\mathcal M_{\rm loc},\quad H\in L^2_{\rm loc},\qquad
 L_B\in H^{1/2}_vL^2_y\cap L^\infty_v L^p_y\quad (p>2) .         \tag{6}
$$
所有空间均作内盘局部读。则 R4-L 定理 1 及其面积推论成立。没有对体内联络附加对数矩，也不要求 $\mathcal K$ 自身为测度。$S\in L^2$ 例如由 $\partial_v q,\partial_v(g_{rv})_0\in L^2$ 保证。条件 (6) **尚未由原假设推出**。

证明。先取角凸盘，固定盘内 $\theta\in C_c^\infty$，非负，积分一。取角反梯度
$$
 \mathcal R U(y)=\int\theta(z)\!\int_0^1
            (y-z)^B U_B(z+t(y-z))\,dt\,dz .
$$
于是 $\mathcal R D_y u=u-\int\theta u$。这一算子的核在内盘满足
$|K(y,w)|\lesssim |y-w|^{-1}$，故可将时间与角的联合有限测度送到局部有限测度，也将 $L^p_y$ 送到 $L^\infty_y$。还用到 $\mathcal R:L^2_y\to H^1_y$ 和 $\mathcal R\partial_A:L^2_y\to L^2_y$ 的局部界。直接核查如下。令 $s=1-t$，对输入 $e^{iw\cdot\xi}$，提出 $e^{iy\cdot\xi}$ 后，符号为
$$
 \int_0^1\!\int\theta(z)(y-z)^B e^{is(z-y)\cdot\xi}\,dz\,ds .
$$
任意固定阶 $y$ 导数下，内积分至多 $C_N(1+s|\xi|)^{-N}$，故符号及其 $y$ 导数均为 $O((1+|\xi|)^{-1})$。乘输出截断，在固定大盒展开 $y$ 的 Fourier 级数，系数按模数任意次衰减，以 Plancherel 求和便得两项界。输入可先乘在所有用到的线段邻域为一的固定截断。核界由换元 $w=y+s(z-y)$ 及 $s\gtrsim|w-y|$ 得到。

在 (1) 施 $\mathcal R$，有
$$
 \mu\mathcal K=\langle\mu\mathcal K,\theta\rangle_y
       +\partial_v(\mathcal R L)+\mathcal R\partial_A(S^A-H^A)
       -\mathcal R m .                                         \tag{7}
$$
后三项分别是有界半阶函数的方向导数、局部平方可积函数、局部有限测度。第一项在 $H^{-1/2}_v+L^1_v$，因为 $\mu\mathcal K$ 是 §1 的真实体通量迹。局部地它等于 $\partial_v a(v)+b(v)$，$a\in H^{1/2}_v$，$b\in L^1_v$，对负半阶项高频除 $i\xi_v$ 即可。所有等式对分布成立，取角反梯度时也可先在略大盒光滑卷积再取极限。

将 (7) 除以 $\mu$。此处乘积与原来归一真空通量迹一致，因为可先把 $1/\mu$ 作 Lipschitz 径向常延拓，同 R13-P 的 $\Omega$ 相减后顶值为零，乘 $L^2$ 体通量的薄层平均趋零。方向分部产生的 $\partial_v(1/\mu)$ 项均属 $L^1$。所以 (4) 中只须允许将 $a(v)$ 换成 $a(v)/\mu(v,y)$。§3 的证明保持，只需在 $J\times B_{2s}(y_*)$ 中取中心常数为 $c_J/\mu(v_J,y_*)$，其中 $v_J$ 为 $J$ 中点，取延拓 $a_r(v)/\mu(v,y)$。额外振荡为 $O((\ell+s)|c_J|)=o(1)$，(5) 的指数可取任意固定倍，故全部估计成立。证毕。

(6) 也有局部移项的自由度。若 $\mathscr T_B$ 还含 $\partial_v Z_B$，只需 $L_B-Z_B$ 满足最后一项。若 $S^A_B$ 含 $\partial_v G^A_B$，则只须再把 $\partial_A G^A_B$ 加到 $L_B-Z_B$，也可直接检验 $\mathcal R(L-Z+\partial_A G^A)$ 有界半阶。此处所有改动均在 (7) 内完成。

## 5　更一般的角振荡条件

§3 还有一个直接推广，适用于 (7) 的原函数有一定角振荡时。设
$$
       \mathcal K=\partial_v u+W,\quad
       u\in H^{1/2}_{\rm loc},\quad W\in\mathcal M_{\rm loc}.
$$
允许从 $u$ 中先减去任一有界半阶函数。对余下部分仍记 $u$。只须它在以下长方盒有一致消失的平均振荡，
$$
 \lim_{b\downarrow0}\sup_Q\dashint_Q|u-u_Q|=0,
 \quad u_Q=\dashint_Q u,\qquad
 Q=J_t\times Q_d,\quad d\le t\le\sqrt d,\quad t\le b,             \tag{8}
$$
其中 $J_t$ 为时间长 $t$ 的区间，$Q_d$ 为边长 $d$ 的角方块。全在略大内盒取。则 R4-L 定理 1 及其面积推论仍成立。固定倍扩大 $t/\sqrt d$ 的上界，或缩小 $t/d$ 下界，只改变常数，由包含在可比合法盒即知。

证明。每个盒同时平分三个方向后的八个子盒仍合法。因而对每个固定 $p$，充分小的盒有
$\dashint_Q e^{p|u-u_Q|}\le C_p$。具体地若子盒各代平均振荡至多 $\epsilon$，按 $|u-u_Q|$ 的平均大于 $2\epsilon$ 作首次停格，质量减半，子平均值与母平均值相差至多 $16\epsilon$。在各停格内部重作即有指数尾，选 $\epsilon$ 小即可。对一串逐倍扩大的合法嵌套盒，每次平均值变化也只须 $C\epsilon$。特别由普通立方体列得紧内盒的光滑卷积延拓 $u_r=o(|\log r|)$ 一致成立，仍是 $W^{1,2}$ 延拓。

同 §3，取 $Q$ 含 $J\times B_{2s}$，边长可比 $(\ell,s,s)$，$\ell=\sqrt s$，取中心常数 $c=u_Q$，上限仍是 $\lambda\le s$。写 $g_R=R^{-1}\int_0^R u_r\,dr$。当 $R\le s$，用固定倍放大的盒及普通三维极大算子控制
$$
       \int_Q\exp\big(p\sup_{0<R\le s}|g_R-c|\big)
                           \lesssim_p |Q|.                         \tag{9}
$$
即先取 $e^{p|u-c|}$ 的局部极大函数，由 Jensen 和卷积核界控制左边，再用极大算子的 $L^2$ 界及前述 $2p$ 指数估计。有界的被减部分只改变窗宽。

对 $d=2^k s$, $k\ge1$，取中心不变的放大盒 $Q^{(k)}$，其边长可比 $(\max(\ell,d),d,d)$，有固定倍的余量。均满足 (8) 的可比版本。仍用 (9) 的证明，得到
$$
 \int_Q\exp\big(p\sup_{0<R\le d}|g_R-c|\big)
      \le C_p |Q^{(k)}| e^{C p\epsilon k}
      \lesssim_p |Q|\,2^{3k} e^{C p\epsilon k}.                 \tag{10}
$$
这里只取 $d$ 在固定充分小的尺度内。任何大于该尺度的 $R$ 都不可能在窗内，因为 $|c|=o(|\log s|)$（沿上述嵌套盒一直放大），$\log(R/\lambda)\ge|\log s|-O(1)$，而这样的 $g_R$ 一致有界。固定尺度阈值附近的一带可先将阈值取半。

此处 (9) 只保证好点在时空盒占大比例，不保证某些时间层整角盘都好。为免把过渡漏掉，改用**指数衰减窗**及角向 $L^1$ Poincaré。具体记
$$
 z=\log(R/\lambda)-(g_R-c)/2,\quad
 \gamma(z)=e^{-\sqrt{1+z^2}}\eta(z/L)^2,
$$
其中 $\eta$ 光滑紧支在 $(-2,2)$，在 $[-1,1]$ 为一。$L$ 任意充分大，允许依赖 $s,\lambda$，使得 $\lambda/2\le R\le\lambda$ 时 $|z|\le L$。这可由 $g_R$ 在固定正深度带有界得到。$|\gamma'|\lesssim\sqrt\gamma$ 及原函数振荡均与 $L$ 无关。为避开人工底面，再乘 $R$ 的固定光滑平方截断，在小常数 $R_0$ 以下为一，$2R_0$ 以上为零。时间分部打到该截断的代价至多 $C|Q|$，因 $DR$ 有界，测试导数的额外项同样由 $F_J+|Q|$ 控制。另一端 $R\downarrow0$ 时因 $g_R=o(|\log R|)$ 而与有效支撑分离。

此时真正所需的上界是 $\int_Q R\gamma^2\lesssim\lambda|Q|$，含人工底截断。对 $R\le s$ 用
$R\gamma^2\le C\lambda e^{|g_R-c|/2}$ 及 (9)。对 $d/2<R\le d$ 直接将 (10) 按 $p=8$ 用 Hölder 降至一次指数矩，得
$$
 \int_{Q\cap\{d/2<R\le d\}} R\gamma^2
  \le C\lambda^2 d^{-1}\int_Q\exp\big(\sup_{0<R'\le d}|g_{R'}-c|\big)
  \lesssim \lambda^2 d^{-1}|Q|\,2^{3k/8}e^{C\epsilon k}.
$$
这可求和，取 $2R_0$ 足小保证涉及的所有放大盒均可用 (10)。所以截断项 $\int \sqrt{FR}\gamma|D\chi|$ 仍是 $O(\sqrt{F_J\ell\lambda})$。

另一方面，取 §3 的 $w=\sqrt\lambda\,p_0(R/\lambda)$，$p_0$ 光滑从零升为一，导数支在 $(1/2,1)$。中间时间段用角 $L^1$ Poincaré，高低集在固定比例时间上都有固定角比例，因此
$$
 c\ell s\sqrt\lambda\le \int |D_y w|
  \lesssim \left(\int\chi^2\gamma\frac{|DR|^2}{R}\right)^{1/2}
           \left(\int_{Q\cap\{\lambda/2\le R\le\lambda\}}
                                   \gamma^{-1}\right)^{1/2}.
$$
左侧积分只取 $\chi=1$ 的中段内角盘。最后因子由 (9) 至多 $C|Q|^{1/2}$，故恢复 $c\ell\lambda$ 的耗散下界。接 §3 的截深讨论即证。

综上，(8) 是不要求角方向原函数有界的另一条充分条件。R8-F (58) 的逐带一致 $o(1)$ 本身没有给出 (8)，尤其是时间长 $\sqrt s$ 而角宽 $s$ 时的中间频率。本文没有从一般物理侧真空推出 (6)、(8) 或 (4)。原题正反均未决。


## 6　仅用守恒和体内可积性，零阶项确可不是测度

这里独立检验 §2 的分部，不作真空反例。取角盘中心为零，$0<r<a\ll1$，时间独立。记 $\chi$ 径向光滑，支在小盘，在原点附近为一，置
$$
 V(r,y)=\frac{\chi(y)}{(|y|^2+r^2)\log^2(1/\sqrt{|y|^2+r^2})}.
$$
取只有 $B=1$ 非零的流
$$
 j^r_1=\partial_1 V,\qquad j^1_1=-\partial_r V,\qquad
 j^2_1=j^v_1=0 .
$$
它在物理侧光滑，四维散度为零，且 $j\in L^1$，因为在三变量 $(r,y)$ 中一阶导至多为 $C\rho^{-3}|\log\rho|^{-2}$，$\rho=\sqrt{r^2+|y|^2}$。但其端面 $\mathscr J_1=\partial_1 V(0,\cdot)$ 的角纵向势 $\Delta_y^{-1}\partial_1\mathscr J_1$ 不是局部有限测度。确实令 $\Delta_y u=V(0,y)$，取径向解，原点处无额外原子，则小 $s=|y|$ 时有
$$
  u'(s)=\frac1{s\log(1/s)},\qquad
  \partial_{11}u=\frac{1-2\cos^2\theta}{s^2\log(1/s)}
                      +\frac{\cos^2\theta}{s^2\log^2(1/s)} .
$$
首项绝对质量在穿孔盘无穷。它也不能写成测度加 $\partial_v$ 的任一局部可积原函数，因为用固定非零积分的光滑时间测试会得到角测度加局部可积函数。这个例子只表明 $\operatorname{div}j=0, j\in L^1$ 单独不够。它没有满足 (1) 的其他联络约束，不涉及度量存在性。任何进一步的无条件消项仍应利用真实真空张量在 (1)、(2) 中的相互关系。
