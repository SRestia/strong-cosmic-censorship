# R5 负责人　一般横截去掉方向原函数的有界条件

取 [主攻 R13-P §§5、7](../OP56-025-GPT标准轮-20261227/R13-P.md) 的一般类时横截直顶图。记号及两球比较见 [R4-L §§1–4](R4-L.md)，特别是本稿的 $s$ 是角球半径，$r$ 是到真出口的正深度。所用符号 $\mathcal K$ 为正 $r$ 通量迹。该空间的真空只在光滑的物理侧使用。

## 1. 命题和范围

**定理 2。** 假设
\[
      \mathcal K=Y\cdot D f+\mathcal W,\qquad f\in H^{1/2}_{\rm loc},
            \qquad \mathcal W\text{ 为局部有限签名测度}.            \tag{1}
\]
再取一个 $W^{1,2}$ 延拓，使径向均值 $g_r=o(|\log r|)$ 在小深处局部一致，如 R13-P (20)。在 R13-P (17) 的双 Lipschitz 顶流盒中，R4-L 的两角球估计 (1) 及高开支排除定理 1 仍成立，球和分位数按流标号计算。尤其直顶 $\alpha=0$ 的全回返图若有有界一致陡峭的未来时间且径向导数平方可积，顶面积沿生成线非增。因此在此类图的严格增加情形，[R13-P (35)](../OP56-025-GPT标准轮-20261227/R13-P.md) 可取 $\beta=0$。

不必给 $f$ 加有界条件，也不必给 $T_r$ 加任何对数权。由 [R8-F 定理 8](../OP56-025-GPT标准轮-20261227/R8-F.md) 可在其 (48) 的屏幕二次源有单对数矩时使用，或在 (55) 之和为测度时使用。一般真空平方能量是否足够，尚不能从 (1) 直接推出。

## 2. 截断与一维时间分割

取上述 $f$ 的 $W^{1,2}$ 延拓 $F_*$。记
\[
 g_R(v,y)=R^{-1}\int_0^R F_*(u,v,y)\,du,\quad
 F=1+|\operatorname{div}Y|+\int_0^{r_*}(|\partial g|^2+|\partial F_*|^2)\,dr .
\]
底上用流盒 $\Xi$ 的 $(v,z)$ 读函数值及估计，$R$ 依然是原图中类时竖向深度。坐标变换只在底上作测试，$Y$ 对应 $\partial_v$，体积因子上下有界。将 $f\circ\Xi$ 在大一点的内盒乘截断延为全空间 $H^{1/2}$，仍记 $f$。加入非负密度
\[
 P(v,z)=\int_\mathbb R\frac{|f(v,z)-f(u,z)|^2}{|v-u|^2}\,du+
      \int_{\mathbb R^2}\frac{|f(v,z)-f(v,w)|^2}{|z-w|^3}\,dw . \tag{2}
\]
$P$ 局部可积，直接由分方向的 Fourier 半阶范数，或差商等价式。将 $F+P$ 与 $|\mathcal W|$ 的总和记为底上的正测度 $\mathcal N$，按流盒回拉，体积的有界因子无关。再记 $A=1+\int e^2dr$，$\nu$ 为 $A\,dv\,dz+\mathcal N$ 的固定时间带角投影。

固定 R4-L §2 的 $B,B'\subset B_s$、$J=(t,t+\ell)$、$\ell=\sqrt s$，考虑移时分位差 $\Delta>0$。取同样的 $\tau$ 和 $\lambda=c_0\Delta^2\ell s^2/A_J$。时间块的几乎每一层，低侧有占比有统一下界的 $R=0$，高侧有占比有统一下界的 $h\ge\tau+\Delta/2$。由于类时横截的 $R$ 统一 Lipschitz，
\[
             R(v,z)\le C s\quad (z\in B_{2s},\,v\in J).           \tag{3}
\]
由高侧与径向 Cauchy，除至多 $4c_0\ell s^2$ 的体积外，高侧 $R\ge\lambda$。因此 $\lambda\le Cs$，可取 $s$ 充分小使 (3) 不碰深端截断。

令 $a(v)=\dashint_{B_{2s}} f(v,z)\,dz$。取很小的固定 $\epsilon>0$。按时间分割为 $N$ 个区间 $J_i$，每段
\[
   \int_{J_i}\dashint_{B_{2s}}P(v,z)\,dz\,dv\le\epsilon^2,\qquad
         Ns^2\le C_\epsilon(s^2+\mathcal N(J\times B_{2s})).       \tag{4}
\]
用绝对连续累积质量等分即可。置 $a_i=\dashint_{J_i}a$。任意子区间 $K\subset J_i$ 都有
\[
 \dashint_K |a-a_K|^2\le \tfrac12\iint_{K^2}
                \frac{|a(v)-a(u)|^2}{|v-u|^2}\,du\,dv
 \le C\epsilon^2 .
\]
由一维 John–Nirenberg 不等式，统一有
\[
 \dashint_{J_i}\exp(|a-a_i|)\le C,\qquad
                   |\{v\in J_i:|a-a_i|>1\}|\le C\epsilon^2|J_i|. \tag{5}
\]
短于 $s$ 的段总长度至多 $Ns$，若这些段已占时间的一小固定比例，则 $\ell\lambda\le C Ns^2$ 已得。其余各段上取时间截断，支在段内，在去掉两端各一小固定比例的中段为一，导数 $\lesssim1/|J_i|\le1/s$。记乘上 $B_s\Subset B_{2s}$ 角截断之后为 $\chi_i$。

最后，由端点差商及 (3)，
\[
 \int_{J\times B_{2s}\cap\{R>0\}}|g_R-a(v)|^2
       \le C s\,\mathcal N(J\times B_{2s}).                       \tag{6}
\]
这里左端的域意为 $(J\times B_{2s})\cap\{R>0\}$。确实 $|g_R-f|^2\le R\int_0^R|\partial_r F_*|^2dr$，而每层 $\int_{B_{2s}} |f-a|^2\le Cs\int_{B_{2s}}P$。如果 (6) 右端已大到一个固定小常数乘 $\ell s^2$，则亦已得 $\ell\lambda\le C\mathcal N(J\times B_{2s})$。



## 3. 移动对数窗的角截断代价

以下仅对 $|J_i|\ge s$ 的段求和。写 $Q=J\times B_{2s}$，$Q_i=J_i\times B_{2s}$，取
\[
 u_i=\log(R/\lambda)-(g_R-a_i)/2,\qquad
 \gamma_i=\gamma(u_i),
\]
其中 $\gamma$ 为一光滑函数之平方，在 $[-4,4]$ 等于一、在 $[-5,5]$ 外为零。对固定的球和阈值，因径向均值次对数增长，这些窗离 $R=0$ 有正距。在 R13-P (23) 使用移动窗，原函数振荡统一有界，$Y\chi_i$ 只作用于时间截断。由分部和 (1) 得
\[
 \sum_i\int\chi_i^2\gamma_i\frac{|DR|^2}{R}
 \le C(Ns^2+\mathcal N(Q))+
        C\sum_i\int_{Q_i}\sqrt{F R}\,\gamma_i |D\chi_i|.        \tag{7}
\]
积分在 $\{R>0\}$，零集项按零记。对应测度的配对只取上界，如 R4-L §5。$\chi_i^2\gamma_i$ 的 $W^{1,2}$ 及有界逼近均可局限在 $R>0$，原函数取低端值跨零。此处用的只是 (23) 证明中的 (24)、(25) 与局部分部，不需要其频率计数。

不能把最后一项粗略估成 $\sqrt{\ell s\mathcal N(Q)}$。在 $|g_R-a(v)|\le1$ 的窗内，
$R\le C\lambda\exp(|a(v)-a_i|/2)$，故由 (5) 在这些窗上 $R$ 的积分和至多 $C\ell s^2\lambda$。其余窗用 (3)、(6)，得到
\[
 \sum_i\int_{Q_i}R\,\gamma_i^2
       \le C\ell s^2\lambda+C s^2\mathcal N(Q).
\]
因此 (7) 的最后一项至多 $C\sqrt{\ell\lambda\,\mathcal N(Q)}+C\mathcal N(Q)$。

为得到反向估计，取光滑 $p$，在 $[0,1/2]$ 为零，在 $[1,\infty)$ 为一，及光滑 $\zeta$，在 $[-2,2]$ 为一，支在 $[-3,3]$。置
\[
       w_i=\sqrt{\lambda}\,p(R/\lambda)\zeta(g_R-a_i).
\]
$p'$ 项只在 $\gamma_i=1$ 处出现，$\zeta'$ 项因 $R\ge\lambda/2$ 用 (24) 即得
\[
         |\nabla_z w_i|^2\le C\gamma_i |DR|^2/R+C F.            \tag{8}
\]
在 $B_s$ 每层有固定比例的零集。除 §2 已结束的两种情形，选择 $\epsilon,c_0$ 和各处丢弃的小比例足够小，由 (5)、(6) 及高侧的径向能量估计，在全部中段的 $B_s$ 中至少有 $c\ell s^2$ 的体积使 $w_i=\sqrt\lambda$。于是逐层 Poincaré 和 (8) 给出
\[
 \ell\lambda\le C\mathcal N(Q)
               +C\sum_i\int\chi_i^2\gamma_i |DR|^2/R
 \le C(s^2+\mathcal N(Q))+C\sqrt{\ell\lambda\,\mathcal N(Q)}.
\]
吸收末项，代回 $\lambda$，即得
$\ell s\Delta\le C(A_J+s^2+\mathcal N(Q))$。R4-L §§2–3 的时间平移积分及截弧链证明逐字适用。证毕。

## 4. 目前未用到的加强及实际断点

只需 (1) 的方向项有如上延拓，以及非负窗上 $-\mathcal W$ 可由固定正测度从上控制。最后一条对一般分布等价于测度条件，不能借机把双侧分布界擅自弱化。R8-F 的规范原函数确有本稿的次对数性质。随 $s\to0$，(5) 期望费统一，角向偏差由半阶差商在真实角管内控制。与直接加宽整个窗至 $O(|\log s|)$ 相比，(7) 中 $\sqrt R$ 的失控已被消除。尚需处理 (55) 的方向依赖零阶项，或证明不必将所有的 (55) 按绝对值付给 $\mathcal N$。


## 5. 屏幕源和时间能量之间的一条混合端点

用 [R5-D §2](R5-D.md) 的有符号底面源
\[
    P_0(x)=\int_0^{r_*}\eta_r*E(r,\cdot)(x)\,dr
\]
替换纯径向估计。这里 $E$ 为 R8-F (48) 的真空二次源，$P_0$ 与本稿 (2) 的差商密度 $P$ 不同。将 R8-F (55) 各带改作用于 $P_0$，按该稿证明全部差的绝对 $L^1$ 范数之和有限。

**定理 3。** 保持定理 2 的几何和时间条件，改用 R8-F 的原始分解，不假定 $\mathcal W$ 为测度。任意 $0\le\beta<1$，若
\[
    \int e^2\log^\beta(2+e)<\infty,\qquad
    \int |P_0|\log^{1-\beta}(2+|P_0|)<\infty,                   \tag{9}
\]
则有相同的穿越支排除和直顶全回返面积非增。第二条件也可用
$\int |E(r,x)|(1+|\log r|)^{1-\beta}\,dr\,dx<\infty$
替代。本节没有对 $P_0$ 取正包络后再作深度平均。

**低频上界。** 写 $T_j=\Delta_j\mathcal M_0(p(x),D)$，先卷积后取输出参数，内盘低频固定。存在 $H\in L^1_{\rm loc}$，对所有整数 $m\ge1$ 有
\[
           |\sum_{j\le m}T_j P_0|\le (1+m)^\beta H .             \tag{10}
\]
为核对此项，在固定稍大内盘截断输入，把 $P_0$ 分为 $P_k$，按 $2^{k-1}<|P_0|\le2^k$，$k\ge1$，低值并入 $k=1$，记 $b_k=\|P_k\|_1$。$m\le k$ 的归一上确界在 $L^1$ 中至多
$C\sum_{j\le k}(1+j)^{-\beta} b_k\le C_\beta k^{1-\beta} b_k$
（每带有一致 $L^1$ 主核）。对 $m>k$，未归一的截断极大算子有弱 $(1,1)$ 和强 $(2,2)$，输出在固定内盘上的 $L^1$ 范数至多 $C(2^{-k}+k b_k)$。确实分布函数从 $0$ 至 $2^{-k}$ 用盘的体积，至 $2^k$ 用弱型，以上用平方范数及 $\|P_k\|_2^2\le2^k b_k$。再除以 $k^\beta$，逐 $k$ 求和即得 (10)。

上述极大界适用于光滑零阶齐次符号及紧集中任取的光滑输出参数。可将参数截断并在参数盒作周期 Fourier 展开，每个参数频率的普通符号及有限阶球面导数均有任意幂衰减。标量截断为普通 Calderón–Zygmund 最大截断加 Hardy–Littlewood 极大函数控制的误差，常数部分仅需后一项。等价地，先取每个参数频率对应的光滑核极大算子，按绝对值相加。强型直接求和，弱型分配一组和为一、仅多项式衰减的阈值再求并即可。参数不需求导。若采用 (9) 后的径向替代，直接将 (55) 每带绝对值除以 $(1+j)^\beta$ 求和，$r$ 处付 $\sum_{j\le C+|\log_2r|}(1+j)^{-\beta}$ 即足够。

**一般测试的高频。** 对 $n=1+\lceil|\log_2s|\rceil$，将 §3 的测试相加成 $\phi=\sum_i\chi_i^2\gamma_i$。若 $\Delta<s^{1/4}$ 直接舍弃，时间积分仅损 $O(s^{1/4})$。否则 $A_J$ 有全局上界，故 $\lambda\gtrsim s^3$。R13-P (20) 的任意指数矩和 $|J_i|s^2\gtrsim s^3$ 给 $|a_i|\le C n$。由 $g_R=o(|\log R|)$，测试支撑上 $R\ge 2^{-C n}$，故 $\|\phi\|_\infty\le C$，$\|\phi\|_{W^{1,2}}\le 2^{C_1 n}$，这也由 R13-P (24) 及 (25) 直接给出。时间块内部所有窗相加只测一次。

据 R13-P §5.1 (21) 的分频证明，取 $m=C_2 n$ 充分大，记 $Q^+$ 为 $J\times B_{2s}$ 在各底变量外扩 $s$ 后的管。可取固定 $H_1\in L^1$ 使
\[
            |\langle\mathcal W,\phi\rangle|
                   \le C n^\beta\int_{Q^+} H_1 + Cs^2 .           \tag{11}
\]
说明局部化细节。低带的 (55) 用 (10)，可和误差取全绝对值和。对 (54) 中 $E_T$ 的部分和，$r>2^{-m}$ 用尺度 $r$ 的快速衰减主核先卷积 $|E_T(r)|$ 再积分深度，另加固定低频。$r\le2^{-m}$ 时用固定尺度 $2^{-m}$ 核，测试支撑之外距 $s$ 以上的尾部费用 $O(s^2)$，内区由 $Q^+$ 的原积分支付。高带原始迹的 $H^{-1/2}$ 部分由 $C2^{-m/2}\|\phi\|_{W^{1,2}}$ 支付，$L^1$ 高通差使用同一尺度 $2^{-m}$ 的核。方向原函数高带对 $Y$ 的平滑误差为固定可积绝对值和，余下亦只需 $C2^{-m/2}\|\phi\|_{W^{1,2}}$。这些都是固定内盘估计。双 Lipschitz 流盒只改变扩大常数。这里不需每个 Whitney 格的中心是同一好集的点。

**回到两球。** §2 仍按 (2) 及 $F$ 作分割，不再往 $\mathcal N$ 内加入测度 $|\mathcal W|$，在 (7) 改用 (11)。于是取适当固定可积 $G$，
\[
         \ell\lambda\le C\big(s^2+n^\beta\int_{Q^+}G\big).
\]
代回 $\lambda$ 后在乘积处先分配权再作 Young，得
\[
         \ell s\Delta\le C(n^\beta A_J+s^2+\int_{Q^+}G).
\]
$n^\beta A_J$ 在 $e\ge s^{-1/4}$ 处由 (9) 的第一项控制，其余贡献 $\lesssim n^\beta s^{-1/2}\ell s^2=O(s^{2-1/4})$。移时积分时 $Q^+$ 只多 $2s$ 时间，故角投影取稍大的固定时间段即可，首尾只用有余量的内带。两球差的余项为 $O(s^{1/4})$。R4-L (4) 的 $1/2$ 可换任意固定正幂，故仍得穿越支排除。证毕。
