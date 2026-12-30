# 联络与曲率能量的三线性估计

2026-12-30，C 组负责人。目标是把 [C五半端点](C五半端点.md) 再推过一个严格正的幂次。本篇只在内柱内做频率分析，不用 KRS 半波分解或额外相位正则性。应用另见 [C超过五半](C超过五半.md)。

## 1　定量局部估计

固定 $a=10^{-7},\ \varepsilon=a/1000$。以下记 $X\lesssim Y$ 允许常数依赖固定内柱、截断、指标、指数。取 $p>10^4/\varepsilon$ 固定。设一族光滑真空度量 $g$ 在固定四维柱上满足，以 $M\to\infty$ 为参数，$G$ 表 Christoffel 数组，$R$ 表全曲率，范数取坐标分量，
\[
\begin{split}
   &\|g-\eta\|_\infty\lesssim M^{-.20},\qquad
     \|G\|_2\lesssim M^{-1+\varepsilon},\qquad
     \|G\|_\infty\lesssim M^{.35},\\
   &\|\partial G\|_2+\|R\|_{L^\infty_tL^2_x}\lesssim M^\varepsilon,\qquad
         \|R\|_p\lesssim M^{1+\varepsilon}.
\end{split}                                                       \tag{1}
\]
这里时间、空间比例和所有柱尺寸固定。设 $Q$ 是 Bel–Robinson 张量。对内紧支光滑 $\phi$，有
\[
 \left|\int \partial_\alpha\phi\ Q^\alpha{}_{\beta\gamma\delta}
                         \,dV_g\right|\lesssim_\phi M^{-a/2}.       \tag{2}
\]
常数只用有限个截断导数界。以下证明重点是两项高频曲率几乎反向、相乘得到较低频时的非共线部分。它不由单纯的频率和约束排除。

把 $\phi$ 连同曲率和联络置于固定内截断下，使用四维时空 Fourier 分解。下文可把 $g-\eta$ 用稍大固定截断延为紧支扰动。由真空无散，(2) 左边的积分是有限个
\[
           \int A_\mu J^\mu\,dz,\qquad
       A_\mu=\chi G^\rho_{\mu\sigma},\qquad
       J^\mu=\sqrt{|\det g|}\,Q^\mu{}_{bcd}
\]
型表达式，$z=(t,x)$。把测试函数放在 $\chi$ 上。流可用紧支截断曲率 $F=\chi_1 R$，$\chi_1$ 在 $\chi$ 的邻域为一。曲率取首对为二形式，后指标视为分量。所需流是双线性 Maxwell 能流的线性组合，其系数为度量的光滑代数函数。事实上在首对作星号，二形式恒等式 $F_{\mu l}H_\nu{}^l+{*F}_{\mu l}{*H}_\nu{}^l$ 即极化的 Maxwell 应力的两倍。其余指标展开即可。对标量二形式分量 $F$ 有
\[
           \|dF\|_2+\|g^{\alpha\beta}\partial_\alpha F_{\beta\cdot}\|_2
                    \lesssim M^{.35+\varepsilon},                 \tag{3}
\]
由两条 Bianchi 和截断。把其任一因子换成常系数零阶 Fourier 乘子所作用的 $F$，仍有相应界，代价是乘子有限阶常数，见下文。

为明确乘积代价，置 $q=2p/(p-2)$，则 $1/2+1/p+1/q=1$。$F$ 的 $L^q$ 界至多 $CM^{2\varepsilon}$，$A$ 的 $L^q$ 界至多 $CM^{-1+2\varepsilon}$，均由插值。最终测试中可以把流的代数系数替换为平直常数，误差 $\lesssim M^{-.20+4\varepsilon}$，但在用散度方程前应保留真度量或先恢复之。

## 2　Fourier 估计约定

频率 $k=(\sigma,\xi)$，作用于 $e^{i(\sigma t+\xi\cdot x)}$。用固定光滑 dyadic 分割 $|k|\asymp\lambda$，$\lambda$ 为二幂，取支在 $[\lambda/2,2\lambda]$。记零锥附近的**传播方向**
\[
                  n(k)=-\operatorname{sgn}(\sigma)\xi/|\xi|,
                    \qquad L_n=(1,n).
\]
相反的频率具有相同传播方向。在 $||\sigma|-|\xi||\le |k|/10$ 内此符号光滑齐次。所有角乘子在此锥邻域内使用，必要时用固定宽截断。用到的几条估计记在这里。

* 一只角帽宽 $\beta<1/10$，用固定函数在尺度 $\beta$ 的光滑分割，重叠有界。仅带**固定宽**零锥邻域截断时，帽乘子在每个 $1<r<\infty$ 的 $L^r$ 上有一致界。将相对帽心的两个横向频率除以 $\beta$，另两个方向不变，便归于普通 Mikhlin 估计。符号乘 $n-n_{\rm 中心}$ 时得到 $O(\beta)$。有限或无限的一段径向光滑截断均保持这些界。$L^2$ 取帽平方和由 Plancherel 得。若输入还有**窄**零锥截断，不能径直套这个 $L^p$ 界，故下面只在 $L^2$ 用窄截断或先将其去掉。
* 若 $S$ 为光滑的零阶乘子，径向可截在任意频率以上，$g$ 是 Lipschitz，则
\[
                 \|[S,g]\partial F\|_2
                       \lesssim C_S\|\partial g\|_\infty\|F\|_2.  \tag{4}
\]
这是 Calderón 一阶交换子估计。为明确本处所需一致性，也可直接作 Littlewood–Paley 分解。系数频率低于 $F_\nu$ 一个大常数倍的项，对 $S$ 取 $\nu$ 环带核的一阶矩 $O(C_S/\nu)$，用输出环带正交平方和。系数频率 $\mu\gg\nu$ 时用 $\|g_\mu\|_\infty\le C\mu^{-1}\|\partial g\|_\infty$，按 $\nu/\mu$ 求和。相当频率时写 $g_\nu\partial F_{\sim\nu}=\partial(g_\nu F_{\sim\nu})-(\partial g_\nu)F_{\sim\nu}$，第一项按输出尺度与 $\nu$ 之比求和，第二项用标准高高到低的 $BMO\times L^2\to L^2$ 伴随抛物积估计（与 $L^2$ 测试对偶后是低频测试乘 $\partial g$ 高频的普通抛物积，Carleson 嵌入）。$g\,\partial S F$ 同理。故 $C_S$ 可由十阶以内缩放导数控制。特别 (3) 对 $SF$ 增加的只是 $C_S$ 因子。
* 对受限于 $|k_1|\asymp\lambda$ 和 $|k_2|\ge\Lambda$ 的光滑符号 $m(k_1/\lambda,k_2/|k_2|)$，可在两个固定环带上光滑延拓并作 Fourier 级数，在第二变量再限制于单位球面，从而分解成两个单变量乘子的绝对可和级数。若需每项有一阶核矩、Mikhlin 估计及 (4)，可用总共 40 阶以内导数界。确实两个四维 Fourier 指标共八维，各用至多十阶，系数以 40 次衰减即可。第二乘子再乘 $|k_2|\gtrsim\Lambda$ 的光滑截断。对只出现在一个 dyadic 环带、含三个频率的乘积也可如此分解，此时取环带上的普通卷积核，不需 (4)。下文所有有限阶损失远小于 $M^{1000a}$，具体给出余量。

## 3　联络的频率范围和极化

对 $A$ 的 $|k|\le CM^{.60}$ 部分，由空间 Bernstein 及 $L^2_t$，
\[
           \|A_{\rm lo}\|_{L^1_t L^\infty_x(\text{固定时段})}
                        \lesssim M^{.90} M^{-1+\varepsilon}.
\]
在原流上用 (1) 的时片界。$|k|\gtrsim M^{1+a}$ 的部分在 $L^2$ 为 $O(M^{-1-a+\varepsilon})$，直接 Hölder 亦有余量。只需处理
\[
                      M^{.60}\lesssim\lambda\lesssim M^{1+a}.
\]
以下逐个 $\lambda$ 做，$O(\log M)$ 的倍数在结论内可吸收。把 $A_\lambda$ 作四维欧氏频率正交分解 $dU+B$，$k\cdot_E B=0$。$\|U\|_q\lesssim\lambda^{-1}M^{-1+2\varepsilon}$。梯度项对真流分部，由 (3) 和 $\partial g=O(G)$，至多
\[
              C\lambda^{-1} M^{-1+2\varepsilon}
                      M^{.35+\varepsilon}M^{1+\varepsilon}.
\]

下面消去 $B$ 离零锥的部分。由曲率结构式及真空 Bianchi，$A$ 以 $\mu$ 为一形式指标，有
\[
 \partial_\nu(\eta^{\nu\rho}(dA)_{\rho\mu})
   =\partial^2[O(g-\eta)G]
       +\partial[O(G^2)+O(G)]
       +O(GR)+O(R)+O(G^2)+O(G).                                  \tag{5}
\]
这是估计记号，各项含固定截断，$O(g-\eta)$ 可取逆度量差。具体从 $dA=\chi R^\sharp+O(G^2)+d\chi\wedge G$ 出发，$g^{\nu\rho}\partial_\nu R^\sharp_{\rho\mu}=O(GR)$；主差项再把 $dA$ 中的导数移到乘积外，产生 $O(\partial g\,G)$。所以 (5) 左边投到 $\lambda$ 除以 $\lambda^2$ 后，其 $L^2$ 至多
\[
 C\left(M^{-.20}M^{-1+\varepsilon}
  +\lambda^{-1} M^{.35}M^{-1+\varepsilon}
  +\lambda^{-2}(M^{1+\varepsilon}M^{-1+2\varepsilon}+M^\varepsilon)\right)
                       \lesssim M^{-1-.18}.                     \tag{6}
\]
这里特用 $GR$ 的 $L^q$ 乘 $L^p$ 界。

在 Fourier 侧，(5) 的主符号作用于 $B$ 为
$-k^2_\eta B+k(k\cdot_\eta B)$，两项欧氏正交。令
\[
             \beta=M^{-a},\qquad \rho=\beta^{3000}.
\]
由 (6)，在 $||\sigma|-|\xi||>\rho |k|$ 的部分可丢，$L^2$ 代价 $\lesssim \rho^{-1}M^{-1-.18}$。在所余部分，$k\cdot_E B=0$ 和 $k\cdot_\eta B$ 的界使 $B$ 可换成纯空间、空间正交于 $\xi$ 的部分，误差 $O(M^{-1-.18})$ 于 $L^2$。取光滑截断，在 $\rho$ 内为一、$2\rho$ 外为零。以下仍记作 $B$，满足
\[
 B_0=0,\quad \xi\cdot \widehat B=0,\quad
  ||\sigma|-|\xi||\le 2\rho|k|,\qquad \|B\|_2\lesssim M^{-1+\varepsilon}.      \tag{7}
\]
若要用 $L^q$，可直接用 $L^2$ 到 $L^q$ 的四维环带 Bernstein，代价 $\lambda^{4/p}< CM^\varepsilon$，无须窄角乘子定理。对角帽平方和亦然。

## 4　曲率分解

以下凡不求散度均以平直常数 Maxwell 型作代数配对，换回误差按第 1 节。对 $F$ 取频率 $\lesssim\lambda\beta^4$ 的低通，它在 $L^2$ 中至多
\[
                   C(\lambda\beta^4+1)M^{-1+\varepsilon}
                        +CM^{.35}M^{-1+\varepsilon}
                       \lesssim M^{-3a+\varepsilon}              \tag{8}
\]
由 $F=\partial(\chi_1 G)+O(G^2)+O(G)$（曲率可先取一指标升起的形式，或将 $g$ 放进导数再处理 $G^2$）。低通项用 $B$ 的 $L^q$ 和另一项 $L^p$ 即可。记剩余高通为 $F^h$。在 $|k|\gtrsim\lambda\beta^4$ 部分有
\[
 \big\||D|^{-1}dF^h\big\|_2+
 \big\||D|^{-1}\partial^\alpha_\eta F^h_{\alpha\cdot}\big\|_2
                                     \lesssim M^{-.18}.          \tag{9}
\]
由 (3)，变系数差项写成 $\partial[O(g-\eta)F]+O(GF)$，第一项付 $M^{-.20+\varepsilon}$，其余付 $(\lambda\beta^4)^{-1}M^{.35+\varepsilon}$。这里 $|D|$ 是时空欧氏频率。

取 $P_n$ 为二形式数组上投到
\[
    \mathcal N_n=\{L_n^\flat\wedge v^\flat:\ v^0=0,\ v'\perp n\}
\]
的欧氏正交投影，$\flat$ 用 $\eta$。在零锥附近有
\[
 \|(1-P_n(D))F^h\|_2\lesssim M^{-.18}
\]
其中 $P_n(D)$ 隐含固定宽邻域截断，$n=n(k)$。事实上 $k\wedge F,k^\sharp\lrcorner F$ 同时为零在非零零频率处的核恰为 $\mathcal N_n$。在单位频率紧集，零锥外离锥距离乘 $|F|$ 受两符号模的和控制，直接用楔与内乘的反对易关系。将 $k$ 径向修正为同方向零频率，误差亦受两符号模控制。再用紧性作核正交补上的线性估计即得。特别，删去离锥超过 $\rho$ 的频率，其 $L^2$ 代价至多 $C\rho^{-1}M^{-.18}$。对 (7) 的 $B$ 配对时这些 $L^2$ 误差都足够小。

若两因子同属 $\mathcal N_n$，平直双线性 Maxwell 应力为 $L_n^\flat\otimes L_n^\flat$ 的倍数。因此所用流的方向为 $L_n$。下文既用到这个代数事实，也用到对两因子方向分别扰动 $O(\beta)$ 时其误差为 $O(\beta)$ 的双线性算子界。

## 5　中频和近共线配对

定 $\Lambda=\lambda\beta^{-1000}$，将 $F^h=F^{\rm mid}+F^{\rm hi}$，用在 $\Lambda$ 尺度的光滑分割。先处理两项都是 mid 的情况。两项可暂限于相对宽度 $2\rho$ 的窄零锥，按 (9) 误差为 $O(\rho^{-1}M^{-.18})$ 于 $L^2$。删第二项时若另一窄锥因子需要 $L^p$，可付 $O(\rho^{-10})$ 的 Mikhlin 损失，仍有充分余量。

此时若三频率之和为零，三方向都在 $C\beta$ 内。确实两频率的 Minkowski 内积模至多 $C\rho\Lambda^2$，因第三个频率是两者和的负数。除以两长度乘积后，$1-n_i\cdot n_j\lesssim \rho\beta^{-2008}\ll\beta^2$。对 $B$ 按 $\beta$ 帽分解为 $B_\ell$，另两因子可插入相同中心、固定大倍数的 $\beta$ 帽。在插好帽以后，把两项上的窄锥截断退回固定宽截断并作 $P_n$ 投影，代价同上，甚至粗用帽数 $C\beta^{-2}$ 亦可。这样做是在整个带帽三线性积分中加回小误差，并未断言所有新添频率也必须共线。

现在按第 2 节的角帽估计，把每个 $P_n$ 换成帽心的 $P_{n_\ell}$，$B_\ell$ 的空间极化也换成垂直于 $n_\ell$。每项误差有一个 $\beta$ 因子。主项由第 4 节末的代数事实为零。误差求和用 $B_\ell$ 的 $L^q$ 平方和、第一曲率帽的 $L^2$ 平方和、第二曲率帽的 $L^p$ 上确界：
\[
                   C\beta M^{-1+2\varepsilon}
                                  M^\varepsilon M^{1+\varepsilon}.
                                                                    \tag{10}
\]
这里第二项的角帽 $L^p$ 估计只在固定宽零锥上用。对第一项，即使把误差置在该项，除以 $\beta$ 后仍由 Plancherel 有有界重叠的平方和估计。

若有至少一项为 hi，双线性展开成 $J(F^{\rm hi},F^h)$、$J(F^h,F^{\rm hi})$ 减 $J(F^{\rm hi},F^{\rm hi})$。对每项把 hi 放在第二频率 $k_2$，第一频率 $k_1$ 是 $B$，第三频率记 $k_3$。此时 $|k_2|\gtrsim\Lambda$，所以 $|k_3|\gtrsim\Lambda$ 且 $|n_2-n_3|\lesssim\beta^{1000}$，只需两曲率频率都在固定零锥邻域。对 $F^{\rm hi}$ 以帽心 $n_\ell$ 为轴分成 $|n_2-n_\ell|\le C\beta$ 的近部及其补，用光滑分割。对近部，$k_3$ 可插入略大同心帽，应用 (9) 和 (10)，不用把两曲率截成窄锥。以上消掉了全部近共线部分。

## 6　高高到低、远角

还须处理第一因子 $B$ 在环带 $\lambda$，第二因子在 $|k_2|\gtrsim\Lambda$，第三因子也是高通，第二传播方向与第一帽心分开 $\ge C\beta$ 的部分。可固定帽 $\ell$ 并对各 $B_{\ell,i}$ 分别处理，允许 $O(\beta^{-2})$ 的总求和损失。把远角截断并入 $F_2$，$F_3$ 取 $F^h$ 或 $F^{\rm hi}$。两者均可加固定零锥截断。以 $J^\alpha(F_2,F_3)$ 记第 1 节的任一双线性流。

在 $B_\ell$ 和 $F_2$ 的支集上
\[
            |\sigma_1+\xi_1\cdot n_2|\gtrsim\lambda\beta^2 .
\]
取符号
\[
             m(k_1,k_2)=\frac{\lambda (L_{n_2})^i}
                                   {\sigma_1+\xi_1\cdot n_2}.        \tag{11}
\]
它只用在上述支集上，可将倒数在分母绝对值小于 $c\lambda\beta^2$ 后光滑截断，用固定宽零锥截断和加宽环带延拓。其 40 阶以内缩放导数至多 $C\beta^{-82}$。在三线性积分中作替换
\[
 J^i(F_2,F_3)
       \quad\rightsquigarrow\quad
      m(k_1,k_2)\,\lambda^{-1}(k_1)_\alpha J^\alpha(F_2,F_3).       \tag{12}
\]
这是 Fourier 符号等式加小误差。若两曲率分量同在 $\mathcal N_{n_2}$，由第 4 节的代数式，(12) 在平直常系数配对中精确成立。无需曲率两个频率的模相同。

下面核对误差。先用 (9) 加上 $P_{n_2}$、$P_{n_3}$，$L^2$ 误差 $O(M^{-.18})$，乘 (11) 的系数代价由第 2 节至多 $C\beta^{-100}$，其它因子分别用 $L^q,L^p$。在 $k_2$ 的任一环带 $|k_2|\asymp\nu\gtrsim\Lambda$，第三因子可插入略宽的 $\nu$ 带；以 $k_3=-k_1-k_2$ 将 $P_{n_3}$ 换成 $P_{n_2}$ 时，误差符号的 40 阶以内导数（按 $k_1/\lambda,k_2/\nu$）均为 $O(\lambda/\nu)$。这是光滑齐次函数在互为相反数处取值相同的直接 Taylor 公式。用第 2 节的环带级数分离，三因子分别放 $L^q,L^2,L^p$，按 $\nu$ 求几何级数，得
\[
                   C\beta^{-100} \beta^{1000} M^{4\varepsilon} .
\]
这些估计也涵盖 (12) 左边的误差。

余下 (12) 右边的**未投影**流，可由第 2 节第 3 点将 $m$ 分离为作用在 $B_{\ell,i}$ 及 $F_2$ 的两个乘子 $P,S$，总加权系数至多 $C\beta^{-100}$（含 (4) 所需常数）。故略去 Fourier 变换的常数因子后所需为
\[
          \lambda^{-1}\int \partial_\alpha(P B_{\ell,i})
                                 J^\alpha(SF_2,F_3).
\]
恢复成真度量的双线性 Maxwell 流，误差至多 $C\beta^{-100}M^{-.20+4\varepsilon}$。现在分部。由 (3)、(4)，散度每项是大小至多 $CM^{.35+\varepsilon}$ 的 $L^2$ 因子乘大小至多 $CM^{1+\varepsilon}$ 的 $L^p$ 因子，另付乘子常数。事实上两二形式的闭、余闭误差及系数的一阶导数正是分部后全部项，$F_2,F_3$ 自带的截断通过 (4) 另付至多 $C\beta^{-10}$。故分部项总大小至多
\[
          C\beta^{-110}\lambda^{-1}
                          M^{-1+2\varepsilon}M^{.35+\varepsilon}M^{1+\varepsilon}.
\]
所有 Fourier 运算在 $\mathbb R^4$，可先取光滑双向频率截断及大空间截断，再按上述范数极限。乘子后的二形式即使不具曲率的全部代数对称性，所用仍是首反对称对的双线性 Maxwell 应力，其散度估计只需该对的两条方程。

加总各 $\ell$ 的 $\beta^{-2}$ 和各 $\lambda$ 的对数，代入 $\lambda\gtrsim M^{.60}$ 及 $a,\varepsilon$ 的取值，以上各误差均满足 (2)。主要限制来自 (10) 和高频尾部。此即局部估计。$\square$

**核查界线。** 本篇用小的欧氏坐标联络、时间片的曲率 $L^2$、曲率的高次矩和度量的定量接近。将原弱图变到这组指标，以及利用 (2) 排除顶点，都不是本篇假设本身的内容。
