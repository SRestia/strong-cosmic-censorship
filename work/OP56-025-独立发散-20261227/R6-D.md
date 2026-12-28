# R6 D　局部化真空约束使一般横截的时钟对数幂降到半次

接手 UTC 17:08:37。用 [主攻 R13-P §§5、7–10](../OP56-025-GPT标准轮-20261227/R13-P.md) 的一般类时横截和 [本组 R4-L §§2–3](R4-L.md) 的两球与平面弧。保留 R13-P (17)。真空只用于物理侧。与 [主攻 R14-P §§1–6](../OP56-025-GPT标准轮-20261227/R14-P.md) 的区别是这里既不要求仿射图，也不假定余项为测度。与 [R5-L §5](R5-L.md) 的区别是这里对度量的一阶能量完全不加权。

## 1　结论

设 $T$ 有界，物理内局部 Lipschitz，沿未来非减，$e=-T_r$。按 R13-P 取真迹和顶流标号。若局部有
\[
 \int e^2\, w\big(\log(2+e)\big)<\infty,\qquad
 w(n)=(1+n)^{1/2}\log^\gamma(2+n),\qquad \gamma>1/2 ,            \tag{1}
\]
则有 R4-L 定理 1 的高值穿越支排除。特别可用 $e^2\log^\beta(2+e)$，任意 $\beta>1/2$。在普通全回返且具 R13-P §9 的连续流 Jacobian 时，对尊重全局物理因果序、一致陡峭的上述时间，搬运顶面积非增。于是 R13-P (35) 同一真实负上支撑所给开片内的严格面积增加，推出对任意 $\beta>1/2$ 的发散，亦可用 (1) 的权。

后一结论沿 R13-P P13.5–8、R14-P P14.5–6。固定晚源和早靶，严格容量盈余给正面积低值源落入必穿到外圈的开高值支之并的闭包，恰与穿越支排除冲突。频率积分若有限，R13-P (35) 的紧初相换元给同一个 $T$ 的 (1)，因新权下 $t^2w(\log(2+t))$ 在大 $t$ 凸，且乘固定倍数只改变常数。所有额外几何和真实负盘来源要求保留。

## 2　有限尺度通量分解

在三维底原坐标中写正 $r$ 通量迹为 $\mathcal K$，归一方向为 $Y$，记号用 R13-P §§5.1–2。取尺度 $s$，$n=1+\lceil|\log s|\rceil$，$d=2^{-m}s$，其中 $s/(2 n^4)< d\le s/n^4$，故 $m=O(\log(2+n))$。用 $Q$ 表示长 $\ell=\sqrt s$、角半径 $2s$ 的流盒柱在原底的像，$Q^+$ 为它在原底各向扩大固定倍 $s$ 的邻域。所有柱在固定内盒留有余量。记
\[
    D_Q=\int_{Q^+}\int_0^{C s}|\partial g|^2\,dr\,dx .
\]
以下 $C$ 及扩大倍数取统一足够大。对任意支于 $Q$ 的测试 $\phi\in W^{1,2}$、$|\phi|\le1$，有
\[
 \left|\left\langle\mathcal K-Y\cdot D f,\phi\right\rangle\right|
 \le C\left((1+m)D_Q+
               \sqrt{D_Q |Q|/s}+\sqrt{d D_Q}\,\|D\phi\|_2\right). \tag{2}
\]
这里的 $f$ 随 $s$ 而定，可选延拓 $P(r,x)$，满足
\[
 \sup_{r\ge0,x\in Q}|P(r,x)|=o(1)(1+m),\quad
 \int_{Q}\int_0^\infty |\partial P|^2\,dr\,dx\le C(1+m)D_Q ,
 \qquad P(0)=f .                                                \tag{3}
\]
在使用一般有界 Sobolev 测试时，可总是先取同界光滑逼近，通量迹用下述体积分来读。

### 2.1　紧支核

用 [主攻 R8-F §§10.1–4](../OP56-025-GPT标准轮-20261227/R8-F.md) 的 (47)–(52)，$\Omega=1/B^v$，$z=(g,\Omega)$。对零平面参数 $p$，写
\[
             D_0(p,\xi)=\lambda^2+|k|^2
\]
为其冻结标架下的底频率平方，$L_p$ 为这个正符号的常系数椭圆算子。可在一个小盒中光滑选标架。取其三维基本解 $N_p$，以固定光滑截断 $\theta$ 在单位球外为零，在半径 $1/2$ 的球上为一。令
\[
  J_{p,a}=\delta_0-L_p(\theta(\cdot/a)N_p).
\]
这是支于 $a/2\le|x|\le a$、质量一的光滑核，尺度归一后连参数导数一致有界。符号 $J_{p,a}-J_{p,2a}$ 的卷积算子乘上 $D_0^{-1}$ 后，核恰是
$(\theta(\cdot/(2a))-\theta(\cdot/a))N_p$。因此将 (50)、(52) 中的各乘子乘以这个核差，所得核全部支于 $|x|\le 2a$，若乘子阶为 $j$，核和第 $b$ 阶导数分别有界于 $C_b a^{-3-j-b}$。这里“乘以核差”指在 Fourier 侧乘以核差的符号。确实两式分母都可仅用一个 $D_0$，清分母并除去方向因子后，含 $p_{ab}$ 型法射流的项是多项式作用于法射流，含 $h_{ab}$ 型项还含至少一次切向频率，可抽一次作为一阶量。因而只需对上述紧支核求整数阶导数。此处没有采用带长尾的频率投影。

取 $p_a(x)$ 为 $z_0$ 在尺度 $a$ 的普通紧支平滑，再光滑投回零平面参数流形。由连续性这些投影存在且导数一致有界。在 $Q$ 及所用固定小倍 $s$ 的扩大柱上，有
\[
 \begin{split}
 \|p_a-z_0\|_2+\sup_{r\le 2a,\ |y|\le 3a}
          \|z(r,\cdot-y)-p_a\|_2 &\le C\sqrt{aD_Q},\\
 \|Dp_a\|_2&\le C\sqrt{D_Q/a},\qquad
 \|Dp_a\|_\infty\le C/a .                                       \tag{4}
 \end{split}
\]
先从顶到 $[a,2a]$ 平均层作径向 Cauchy，再在平均层用切向平移估计，最后对去均值的导核用同一估计即可。设 $S_a u(x)=(J_{p_a(x),a}*u)(x)$，冻结只在输出处。

### 2.2　首尾及逐带误差

用 R8-F (47) 的 $T^\alpha$ 记为 $\mathcal T^\alpha$ 以区别于时间。正 $r$ 分量的迹为 $-\mathcal K$，$|\mathcal T|\lesssim|\partial g|$，$|\operatorname{div}\mathcal T|\lesssim|\partial g|^2$。在层 $[a,2a]$ 平均正深迹，以梯形径向权 $h_a$ 如 R8-F (54) 作分部。对支在所需柱内的一般测试 $\psi$ 得
\[
 |\langle\mathcal K,\psi\rangle|\le C\left(D_Q\|\psi\|_\infty+
        \sqrt{D_Q/a}\|\psi\|_2+\sqrt{aD_Q}\|D\psi\|_2\right).       \tag{5}
\]
$S_s^*\phi$ 的三项测试范数至多 $C,C|Q|^{1/2},C|Q|^{1/2}/s$，故粗项得到 (2) 的前两种费用。$(1-S_d^*)\phi$ 亦有一致上界，且
\[
 \|(1-S_d^*)\phi\|_2\le C d\|D\phi\|_2+C\sqrt{dD_Q},\qquad
 \|D(1-S_d^*)\phi\|_2\le C\|D\phi\|_2+C\sqrt{D_Q/d}.
\]
首式在输入点与输出点间换参数，差用 (4) 与核界，余下用单位质量。次式把导数转到 $\phi$ 和参数上，后者仍用 (4)。代 (5) 得精细端费用。

将 $S_d-S_s$ 按 $a=d,2d,\dots,s/2$ 展开。对 $S_{2a}$ 一侧把参数换成 $p_a(x)$，这项差的伴随作用于 $\phi$ 后三范数至多 $C,C\sqrt{aD_Q},C\sqrt{D_Q/a}$，因为导数直接打在核上。由 (5) 每带费用 $C D_Q$。

现在同一带核为 $J_{p_a,a}-J_{p_a,2a}$。按 R8-F (54) 展开，平均层取 $[a,2a]$。其中 $E_T$ 项直接支付 $C D_Q$。另两项照 R8-F (50)、(52) 使用动量约束和 $U$ 通量，均只用 §2.1 的紧支核。具体地，平均 $\mathcal T^r$ 后的约束项为负一阶核作用于 (49)，费用 $\le Ca\dashint_a^{2a}\|\partial g(r)\|_2^2\,dr$。切向散度积分后的屏幕项为零阶核作用于 $\int h_a E_{ij}\,dr-\dashint_a^{2a} U^r_{ij}\,dr$，第一项费用 $\le C D_Q$，第二项同样由 $g^{rr}_0=0$、(4) 和 Cauchy 得出。这里所有体内范数只用扩大柱。每次把一阶线性式的输入系数换成 $p_a(x)$ 或换回，均把外散度留给核，费用由 (4) 至多
\[
          C a^{-1}\sqrt{aD_Q}\int_0^{2a}
                           \|\partial g(r)\|_2\,dr\le C D_Q .
\]
将方向项的冻结 $Y(p_a)$ 改回 $Y$，并让切向导数打在输出参数上，亦仅付 $C D_Q$，理由见下式。以上各带误差只计局部 $L^1$，不用任何对数矩。

最后留下 R8-F (56) 型原函数 $f_a$，符号取使 (2) 成立的方向。上面的核界与 (4) 给
\[
 \|f_a\|_2+\|\partial_p f_a\|_2\le C\sqrt{aD_Q},\qquad
       \|Df_a\|_2\le C\sqrt{D_Q/a},\qquad \|f_a\|_\infty=o_s(1).
\]
导数打参数的 $L^1$ 费用用前式与 $\|Dp_a\|_2$。最后的上界将径向导数在层内积分成差，切向导数转给核后减去任一常值，用 $g$ 的一致连续性，所有 $a\le s$ 一致。令 $P=\sum_a\zeta(r/a)f_a$，其中 $\zeta$ 支于 $[0,1]$，近零为一。对切向导数的交叉项有界于 $C(\min(a,b)/\max(a,b))^{1/2}D_Q$，径导数只有限重叠。得到 (3) 以及 (2)。

## 3　两球比较

用 R4-L §2 的两角球 $B,B'$ 和正分位差 $\Delta$，原底柱仍记为 $Q$，中心时间段 $J=(t,t+\ell)$。记
\[
    A_Q=\int_Q\left(1+\int_0^{r_*} e^2\,dr\right)\,dx,\qquad
    F_Q=D_Q+\int_Q(1+|\operatorname{div}Y|)\,dx .
\]
双 Lipschitz 流盒的体积因子计入统一常数。若 $\Delta<n^{-2}$ 或 $A_Q\ge \ell s\Delta$，直接保留这个界。否则取
\[
        \lambda=c_0\Delta^2\ell s^2/A_Q .
\]
按 [R5-D §1.1](R5-D.md) 的居中阈值 $\tau$ 及真实未来深度 $R$，低值侧每层有固定比例的零集，高值侧在中半时间带的固定比例层有固定比例 $R\ge\lambda$。因此
\[
     c_0s/n^2\le\lambda\le Cs,\qquad 0\le R\le C s\quad\text{于 }Q.       \tag{6}
\]
上界用沿角盘的 Lipschitz 界，亦排除了人工截深。

令 $g_R=R^{-1}\int_0^R P(u,x)\,du$，$Z=\log(R/\lambda)-g_R/2$。取 $\chi$ 为标准柱截断，$|D\chi|\le C/s$，$|Y\chi|\le C/\ell$。取固定光滑平方窗 $\gamma_0$，在 $[-1/4,1/4]$ 为一，支于 $[-1/2,1/2]$。令
\[
       \gamma(Z)=\gamma_0(Z/\log n),\quad
       \phi=\chi^2\gamma(Z),\quad
       \mathcal A^2=\int_Q\phi |DR|^2/R .
\]
由 (3)、(6)，大 $n$ 时 $\lambda/2\le R\le\lambda$ 上 $\gamma=1$，且窗与导数的支撑均在 $R\ge c s/n^3$ 上。于是 $d\lesssim R$。用 R13-P (24)–(25) 及 (3)，得到
\[
   \sqrt d\|D\phi\|_2\le C\left(
       \sqrt{|Q|/s}+\mathcal A+\sqrt{(1+m)D_Q}\right).           \tag{7}
\]
这里 (24) 中的可积控制函数取本柱 $\int_0^\infty |\partial P|^2dr$，$R$ 为零处窗直接延为零，其原函数延为低端常值。

将 (2) 用在 R13-P (23) 的测试，配合 (7) 以 Young 吸收 $\sqrt{D_Q}\mathcal A$。原函数振幅至多 $C\log n$，故方向分部支付 $C\log n(s^2+F_Q)$。截断误差 $\int\sqrt R\gamma |D\chi| \sqrt{\int(|\partial g|^2+|\partial P|^2)dr}$ 若直接用 (3) 会多出 $\sqrt{\log n}$。下节用原函数各带的局部平方和消掉这一因子。

### 3.1　原函数能量无需乘带数

(3) 的能量上界可改成 $C D_Q$。为看出这一点，用前述核界估算 $f_a$ 时，将 $\sqrt{aD_Q}$ 改成
\[
               b_a=\int_0^{2a}\|\partial g(r)\|_{L^2(Q^+)}\,dr .
\]
具体地，负一阶核作用于 $[a,2a]$ 平均层给 $Ca\dashint_a^{2a}\|\partial g\|_2$，零阶核作用于薄层积分给 $C b_a$。一次切向导数的界为 $C b_a/a$，参数导数也只乘 $C/a$。而
\[
          \sum_{a=d,2d,\dots,s} b_a^2/a\le C D_Q
\]
由分径向带 Cauchy 后与几何数列卷积得出。再用 §2 末尾的几何交叉估计，即得所述改进。因此角截断只付 $C\sqrt{F_Q|Q|/s}$，这里 $R\le Cs$。综上
\[
     \mathcal A^2\le C\left\{(s^2+F_Q)\log n+
                                      \sqrt{\ell s F_Q}\right\}.        \tag{8}
\]
如 $\chi$ 非光滑，可用 Lipschitz 测试的直接分部，$Y\chi$ 按几乎处处链式法则读取。方向散度在本稿取 (17) 的 $L^1$。

逐层对截在 $\sqrt{\lambda/2}$ 和 $\sqrt\lambda$ 之间的 $\sqrt R$ 作角 Poincaré。由 (6) 前的比例界，左侧 $\mathcal A^2\ge c\ell\lambda$。这里的梯度在原底计算，流盒仅在 Poincaré 时应用。代回 $\lambda$，记 $a=A_Q/(\ell s)$，$b=F_Q/(\ell s)$，得到
\[
 \Delta\le C\left\{ n^{-2}+a+
          \sqrt{a (s/\ell+b)\log n}+a^{1/2} b^{1/4} \right\}.      \tag{9}
\]
本式已包括先行舍弃的两种情形。对任意 $w_n\ge \log n$，两次 Young 得
\[
    \Delta\le C\left\{ n^{-2}+w_n^{-2}+\sqrt s+w_n a+b\right\}. \tag{10}
\]
尤其 $a^{1/2} b^{1/4}\lesssim w_n a+b+w_n^{-2}$。原始长波通量给出的正是这一项。

### 3.2　集成角控制量

置 $w_n=w(n)$ 如 (1)。$w_n A_Q$ 中 $e<s^{-1/4}$ 及常数的贡献除以 $\ell s$ 后是 $O(w_n s^{1/2})$。其余 $w_n\lesssim w(\log(2+e))$。对 $t$ 积分，$Q^+$ 扩大 $O(s)$ 仍只计 $O(\ell)$ 长的时间。由 R4-L §2 的移时比较得
\[
 |L^u(B)-L^{u'}(B')|\le
  C\left\{s^{1/4}+\frac1{n\log^{2\gamma}(2+n)}
                   +\frac{\nu(B_{C s})}{s}\right\},                \tag{11}
\]
其中 $u,u'$ 是任意固定的内分位比例，$\nu$ 为稍大时间带上
$1+|\operatorname{div}Y|+\int_0^{r_*}(|\partial g|^2+e^2 w(\log(2+e)))dr$
按流标号的角投影；$B_{C s}$ 是同中心固定放大球。这里 (11) 的第二项可以用作角链余项，毋须正幂小量。

## 4　角链上二重对数的求和

沿用 R4-L §3，归一弧的第 $j$ 代像格尺度记 $s_H$，概率为 $\sigma(H)$。为容纳 (11) 的固定放大倍数，把原格再按固定小比例细分，在格内和父子间用固定有限个球连接，尺度仍可比 $s_H$，放大后留在弧外并有界重叠。沿链的测度项和 $s^{1/4}$ 项按 R4-L (4)–(5) 直接求期望。对新项，按该稿
\[
    \sigma(H)\le C(j+1)2^{-j},\qquad \sum_{H\text{ 同代}}s_H^2\le C .
\]
所以第 $j$ 代 $s_H>2^{-j/4}$ 的概率至多 $C(j+1)2^{-j/2}$。其余格在缩回半径 $\rho$ 后有 $n\ge c(1+|\log\rho|+j)$。故 (11) 的第二项沿链的期望和为 $o_{\rho\to0}(1)$，由 $2\gamma>1$ 及控制收敛。这些估计对弧一致。固定 $\rho$ 时几乎每链的测度项也趋零，终点落在高值开支内。两球高端极限、低值 Lebesgue 点和穿越支矛盾均按 R4-L §§2–3，得 §1 结论。

## 5　基本估计的边界

在 (2) 全程只在半径 $Cs$ 内取资料。普通非紧支 Calderón–Zygmund 投影若逐盒逐尺度取绝对值，会让离弧极近的一份源在多代球中重复出现。本稿用冻结算子的基本解构成紧支核，故只需在自己的角管内付 $O(\log n)$ 个带。真空给出的二次源仍只按 $L^1$ 支付。尚未消掉 (8) 的长波平方根，(10) 中令 $w_n=1$ 也没有可和余项。故本稿未证明一般横截的双无权发散，也未把一般出口变成满足 (17) 及所用回返条件的图，更未处理原题泛型量词。

## 6　加强。把长波代价限于一个通量，中间带代价限于一个二次源

上述式子可分得更细。令
\[
      B_Q=\int_{Q^+}\int_0^{Cs}|\mathcal T|^2,\qquad
      M_Q=\int_{Q^+}\int_0^{Cs}\sum_{ij}|E_{ij}|,
\]
其中 $\mathcal T$ 为 (47)，$E_{ij}$ 为 (48)，角标号仍按流盒。$B_Q+M_Q\lesssim D_Q$。在 §3 未直接舍弃的情形有
\[
    \ell\lambda\ \lesssim\ s^2+F_Q+(\log n) M_Q
                                      +\sqrt{\ell s B_Q}.        \tag{12}
\]
这里可以换用 R13-P §5.1 的 $U^\alpha$ 来计算 $B_Q$，因两种通量给相反符号的同一个迹，且散度均由度量平方能量控制。$B_Q$ 只用于最粗一层，方向取符号无关。

### 6.1　逐带求和

(2) 可加强为
\[
 |\langle\mathcal K-Y\cdot D f,\phi\rangle|
    \le C\big(D_Q+(1+m)M_Q+\sqrt{B_Q|Q|/s}
                              +\sqrt{dD_Q}\,\|D\phi\|_2\big).     \tag{13}
\]
粗层直接按 (5) 以实际通量估计两个平方根项。精细端保持不动。中间带先对 $S_a-S_{2a}$ 完整应用 (54)，把 $E_T$ 的贡献保留为 $\int h_a(S_a-S_{2a}) E_T\,dr$，不用换其参数。固定 $r$ 时 $h_a(r)$ 关于 $a$ 单调且介于零一之间，故求和分部只需总系数有界的各 $S_a$，从局部 $L^1$ 到 $L^1(Q)$ 一致有界。此项总费用为 $C D_Q$。

其余两项再换参数。用 §3.1 的 $b_a$，在 (4) 可把 $\sqrt{aD_Q}$ 改成 $C b_a$，$\sqrt{D_Q/a}$ 改成 $C b_a/a$。事实上到平均层的径向代价就是 $\int_0^{2a}\|\partial g\|_2$，切向代价为 $Ca\dashint_a^{2a}\|\partial g\|_2$。用 $b_{2a}$ 同时界住相邻尺度。于是平均正深值与切向散度积分两项中，换参数、冻结、复原一阶射流系数以及移动方向项的费用至多 $C b_{2a}^2/a$，将外导数始终放到核上即可。约束右端的费用由 $[a,2a]$ 重叠有界可和，$U^r$ 的费用亦至多 $C b_a^2/a$。余下只有 $E_{ij}$ 每带付 $C M_Q$，即得 (13)。在负一阶与零阶项上所作的改动只在误差估计中，$f,P$ 可用原选择。

### 6.2　缩回定宽对数窗

局部原函数带的最大尺度为 $s$，所以 §3.1 还给出
\[
     \left\|\sup_{r\ge0}|P(r,\cdot)|\right\|_{L^2(Q)}
                  \le C\sum_a b_a\le C\sqrt{sD_Q}.               \tag{14}
\]
取 $\gamma$ 为固定光滑平方窗，在 $[-3,3]$ 为一、$[-4,4]$ 外为零。$Z$ 照旧，因 $P=o(\log n)$，窗内仍有 $R\ge cs/n^3$。在 $|g_R|\le1$ 的窗内 $R\le C\lambda$，在其余部分用 $R\le Cs$ 和 (14)，故
\[
       \int_Q R\gamma^2\le C(\lambda|Q|+s^2D_Q).
\]
这使截断误差至多 $C\sqrt{D_Q\ell\lambda}+C D_Q$，也使 (7) 改为
$\sqrt d\|D\phi\|_2\le C(\sqrt{\ell\lambda}+\mathcal A+\sqrt{D_Q})$。
代入 (13) 及 R13-P (23)，方向分部只用定宽窗，得
\[
 \mathcal A^2\lesssim s^2+F_Q+(1+m)M_Q+\sqrt{\ell s B_Q}
                                  +\sqrt{D_Q\ell\lambda}.
\]
若 $D_Q\ge c\ell s$，(12) 由 $\lambda\le Cs$ 直接成立。否则 (14) 保证丢去 $|g_R|>1$ 后仍有中半带固定比例的时间层在高值侧有固定比例 $R\ge\lambda$。对
$\sqrt\lambda\,p(R/\lambda)\theta(g_R)$ 用 R5-D §1.3 的同一截断和 Poincaré，得到 $\ell\lambda\lesssim\mathcal A^2+D_Q$。吸收末项即得 (12)。

## 7　分开的充分条件

取 $W_n,V_n$ 为 $(1+n)^\beta\log^\eta(2+n)$ 型非减权，指数非负，可各自不同，归一使 $\ge1$。要求
\[
                   \sum_{n\ge2}\frac1{W_n^2 V_n}<\infty .        \tag{15}
\]
下标为实数时按同一公式求值。§1 中 (1) 可整体改为三项局部可积
\[
  e^2 W_{\log(2+e)},\qquad
  |\mathcal T|^2 V_{|\log r|},\qquad
  \sum_{ij}|E_{ij}|\left(1+
          \frac{\log(2+|\log r|)}{W_{|\log r|}}\right).           \tag{16}
\]
其中 $B_Q$ 的通量替换亦可。确实 (12) 除以 $\ell s$ 后同样记 $a=A_Q/(\ell s)$、$b=F_Q/(\ell s)$，另记 $b'=B_Q/(\ell s)$、$m'=M_Q/(\ell s)$。代回 $\lambda$ 并用 Young 得
\[
 \Delta\lesssim n^{-2}+\sqrt s+ W_n a+b+
            \frac{\log n}{W_n}m'+ V_n b'+(W_n^2 V_n)^{-1}.
\]
此处最后两项来自 $a^{1/2}(b')^{1/4}$。$r<Cs$ 时 $V_n\lesssim V_{|\log r|}$，而 $\log n/W_n$ 要么有界，要么最终非减，故可按 (16) 的后两项支付。$a$ 项按 §3.2，用 (15) 替换 §4 的收敛级数。得到同一排除结论。

例如时钟完全无权时，只需该通量的平方有径向对数幂 $p>1$（或一次乘二重对数幂 $>1$），(48) 源取二重对数一次。若用普通幂 $\beta>0,p\ge0$，则只需 $2\beta+p>1$，源不加权，且 $p$ 仅施于所选的一支通量。两者都不是一般双无权结论。这里中间带也可以直接用 (48) 实际贡献作更局部检查；没有证明其在一般真空图中必然可免。

### 7.1　可只检验原始迹的一个分数阶条件

(16) 的第二项还可换成任意有同一正 $r$ 迹至测度的通量 $V^\alpha$ 的加权平方可积，只需 $\operatorname{div}V\in L^1_{\rm loc}$ 至顶。在 (13) 的粗项中测试 $S_s^*\phi$，(5) 对 $V$ 仍成立，把第一项改成扩大柱下 $0<r<2s$ 的散度绝对积分，并加入迹差的全变差。这两项在 (12) 皆只须加到 $F_Q$ 外面，按角投影直接支付。中间带与精细端依然用真空，故不改变其他要求。此处 (12) 截断项用 R13-P (23) 的证明，在 $\sqrt R|D\chi|$ 前只需 $\partial g,\partial P$ 的柱平方能量，方向散度留在方向分部项内。

例如在较大底内盘，若 $\mathcal K$ 至局部有限签名测度等于一个可延拓为 $k$ 的分布，令 $q=(1+|\xi|^2)^{1/2}$，且
\[
           \int_{\mathbb R^3}|\widehat k(\xi)|^2\,
                            q^{-1}V_{\log q}\,d\xi<\infty ,
\]
即可。取通量分量的 Fourier 变换为 $e^{-rq}\widehat k$ 及 $-i\xi q^{-1}e^{-rq}\widehat k$。散度的变换是 $-q^{-1}e^{-rq}\widehat k$，正 $r$ 迹为 $k$。由 Plancherel 和换元 $u=rq$，
$\int_0^1 e^{-2rq}V_{|\log r|}\,dr\lesssim q^{-1}V_{\log q}$。
这给所需控制。该条件不要求原始迹是测度，亦未证明它在任意真空弱出口自动成立。
