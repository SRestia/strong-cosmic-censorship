# R9 A　将末仿射剪切的势下界分回同一条点锥母线

UTC 2026-12-27 19:14–19:44，子席轮内交接。按[原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md)全拓扑、真空全阶小 o 的 X、双时向 Baire、连续非退化且联络局部平方可积的开延拓，外侧无方程。以下从 [R8-D §§7、9–10](R8-D.md) 的整开盘共同过去分支推进。R8-D (43) 在此分支给真实形算子下界。本稿在同一批光线上配对多次受测剪切，保持每次投影的势界。没有把这个分支当成全题。

## 1　固定容量的剪切子测度

设内图底盘的每根竖线都以同一个 P 为严格过去，P 有一点的有限点时距。取 R8-D §9 的极大类时测地线 $c(-u)$、点锥初始天球 $\xi$、源单位频率仿射参数 $\lambda$、未首割且仍留在 P 的整开段 $(0,L)$，以 $D$ 表示该点锥屏幕面积因子，$\chi$ 表示仿射形算子，$\widehat\chi$ 为无迹部分。每根线仅在指定稍大内盘 $U'$ 的首达正则部分 $\mathcal A$ 读数，$z$ 为竖标坐标。记
\[
 d_*(u,\xi)=\sup_{\mathcal A}D,\qquad
 a=a_r=\frac1r\int_{r/2}^r\!\!\int d_*\,d\xi\,du\le Cr^2 .
\]
以下假设顶的 $\frac12\mathcal L_{A^{\rm sp}}M$ 在内盘不为零，张量和配对按 R8-D (24)(25)。小正常数可依此固定的非零分布测试。

**引理 1。** 存在固定 $m,C,c>0$。对所有充分小 r，可取长至少 $r/8$ 的一批 $u\in(r/2,r)$。各该 u 有 $\int d_*\,d\xi\le Ca$，并有非负测度
\[
   d\beta=h|\widehat\chi|D\,d\lambda\,d\xi,\qquad 0\le h\le1,
   \qquad \|\beta\|=m,\quad
   \sup_{x\in\mathbb R^3}\int |x-z|^{-2}d\beta\le C .                 \tag{1}
\]
其读数均在 $\mathcal A$，且令 $\tau=L-\lambda$，有
\[
 0<\tau<\lambda,\qquad
 \tau<\exp(-c/a^2),\qquad
 |\widehat\chi|>\exp(c/a^2),\qquad
 |\widehat\chi|>\frac c a|\operatorname{tr}\chi| .                  \tag{2}
\]
断言按每个 u 分别成立，不用先在不同发出时间上联选。

**证明。** R8-D (43) 给出长至少 $r/4$ 的 u 和固定 $\eta,\nu>0$。要求 $\int d_*\,d\xi\le Ca$ 至多删除 $r/C$。可忽略发出方向零测的 $L=\infty$，见[主攻 R15-F 续 (46)](../OP56-025-GPT标准轮-20261227/R15-F-续.md)。去掉 $\tau\ge\lambda$ 的代价逐 u 为 $O(\exp(-2c/a^2))$，因为在 $\lambda\le\tau<\exp(-c/a^2)$ 上可照 R8-D (42) 证明的发出端二进小段求和。故以 (2) 限制剪切所得测度 $\gamma$ 仍满足
\[
  \gamma\{ I_1\zeta(z)<1\}\ge\nu/2,\qquad
   I_1\zeta(x)=\int|x-y|^{-2}d\zeta(y),\quad
                         \zeta\ge0,\quad\|\zeta\|\le\eta .
\]
每张固定真图在内盘上有有限形变测度，故 $\gamma$ 有限。下面把该全称量词变成**一份**实际子测度。记 $K_N(x,z)=\min(N,|x-z|^{-2})$，在 $0\le h\le1$ 的 $L^\infty(d\gamma)$ 弱星紧集上，对任意 $\zeta$，
\[
 \sup_h\int h(q)\left(1-\int K_N(x,z(q))\,d\zeta(x)\right)d\gamma(q)
                                                \ge\nu/2.
\]
由双线性极大极小定理交换 $\inf_\zeta\sup_h$，也可仅对任意有限个 x 及其质量 $\eta$ 的点测度的凸包交换，再用紧性。故有 $h_N$ 使
\[
 \int h_Nd\gamma-\eta\int K_N(x,z)h_Nd\gamma\ge\nu/2
                                   \quad(\text{每个 }x).
\]
同一不等式对更小 N 仍成立，由嵌套紧性及单调收敛可取得完整核。将所得 $h$ 乘常数使质量 $m=\nu/2$，即得 (1)，可取势界 $m/\eta$。∎

## 2　同一角标的多点读数。不要求全盘共同的剩余仿射窗

以下对引理 1 的每一 u 固定。令 $0<\varepsilon<1/4$，允许依 r 变化。在每根线的 $L/2<\lambda<L$ 上，按 D 单峰性的两侧和
\[
     d_i/(1+\varepsilon)<D\le d_i,\qquad
                     d_i=d_*(1+\varepsilon)^{-j},\quad j\ge0
\]
分成各连通区间 $I_i$，只用 $D\le d_*$ 的部分。$i$ 含单调侧的编号，平台分给一边。各区间可有出图段。把 (1) 向 $\xi$ 和 $i$ 分解，写
\[
       w_i(\xi)=\int_{I_i}h|\widehat\chi|D\,d\lambda,\qquad
       E_i(\xi)=\int_{I_i}\tau|\chi|^2D\,d\lambda,\qquad
                          s=-\log\tau .
\]
这里 h 在未读数处为零。由 R8-D (39) 和几何级数，
\[
 \int\sum_i E_i\,d\xi\le Ca,\qquad
 \int\sum_i d_i\,d\xi\le Ca/\varepsilon,\qquad
 \int\sum_i\sqrt{E_id_i}\,d\xi\le Ca/\sqrt\varepsilon .             \tag{3}
\]
逐标号有
\[
         \left\|\frac{d\beta_{\xi,i}}{ds}\right\|_2^2
                 \le E_i d_i,\qquad
 d\beta_{\xi,i}=\mathbf1_{I_i}h|\widehat\chi|D\,d\lambda .           \tag{4}
\]

**定理 2。** 对每个整数 $n\ge2$，可在同一 u 的真光线标号上选取 n 个有序读数的联合测度，质量至少 $m/2$。每个边缘的三维势至多 $2n C$。几乎每组都在同一 $(\xi,i)$，每处有 (2)，并且任意相邻二读数 $q_j,q_{j+1}$ 满足
\[
 \log\frac{\tau_j}{\tau_{j+1}}\ge
       \frac{c_1\varepsilon}{n^2 a^2},\qquad
 \int_{[\lambda_j,\lambda_{j+1}]\cap\mathcal A}|\widehat\chi|\,d\lambda
          \ge \frac{c_1\varepsilon}{n a}.                        \tag{5}
\]
积分可再只限于满足 (2) 的位置。两读数之间的**整段**上 D 的最大最小比至多 $1+\varepsilon$，并有
\[
        \int_{\lambda_1}^{\lambda_n}
          \min(\lambda-\lambda_1,\lambda_n-\lambda)|\chi|^2
                                                       d\lambda
                         \le C\varepsilon .                       \tag{6}
\]
若 $\varepsilon/(n^2a^2)\to\infty$，且 $n\ge4$，则在第二个至倒数第二个读数的整段上还可将 (6) 的权换成 $\tau$，相应地每点 $\tau|\operatorname{tr}\chi|\le C\varepsilon$。这些读数可在 $n$ 和两个真锥面积量已定后再选。

**证明。** 仅保留
\[
  w_i\ge c_2\left(\frac{\varepsilon}{a}d_i+
                      \frac{\sqrt\varepsilon}{a}\sqrt{E_i d_i}\right),
                          \qquad w_i>0.                           \tag{7}
\]
由 (3)，固定 $c_2>0$ 足小，总删除质量至多 $m/2$。每个保留标号按 $\beta_{\xi,i}/w_i$ 作 $2n$ 个等量分位区间，取其中奇数号区间各一读数，各区间用自身概率分布，给定 $(\xi,i)$ 后取独立积。外层测度取 $w_i\,d\xi$ 并对 i 求和。分位数可由有理切口取，(4) 排除原子，各边缘均受 $2n\beta$ 支配。在任一相邻对之间至少有 $w_i/(2n)$ 的质量，用 (4) 的 Cauchy 和 $D\le d_i$，代入 (7)，分别给 (5) 两式。

令 $\theta=\operatorname{tr}\chi$。真空给 $\theta'=-|\chi|^2$，单调带上 $\int|\theta|\le\log(1+\varepsilon)$。以 (6) 的帐篷权直接分部即得。中间整段内每个点左右均有至少 $\tau/2$ 的本带余量，由 (5) 第一式用于两端保护读数得到。用 $\theta$ 单调和积分界给出 $\tau|\theta|\le C\varepsilon$，再以 $\tau$ 分部即得其余结论。∎

例如取 $\varepsilon=a^{1/3}$、$n=\lfloor a^{-1/3}\rfloor$，则同一条线上有趋于无穷多个读数，每对间剩余仿射长度比至少 $\exp(c/a)$，真实无迹形变积分至少 $ca^{-1/3}$，同时 (6) 趋零。若希望每个单独投影有固定势界，可固定 n，或将上述所有 n 个边缘按等权混合，此时仍受 $2\beta$ 支配。窗口可以随角标改变，尚未由此得到不同角标公用的仿射区间。

## 3　任一被保留读数向过去的真潮汐短段

这里取 $a/\varepsilon\to0$，也可固定 $\varepsilon\in(0,1/4)$。写
\[
   H=|\widehat\chi|,\quad e=-g(k,\partial_t),\quad S=H/e,\quad
                 \ell=K a/H                                      \tag{8}
\]
于所测点 q，$k$ 为源单位频率仿射切向。S 是相对于图竖向定标的**无迹**形算子模。$K$ 为固定大常数。在每根仿射线的平行正交屏幕架上，令 $\mathcal R_{AB}=R(k,E_A,k,E_B)$，曲率号取使 Sachs 方程为 $\chi'+\chi^2=-\mathcal R$。它在真空中即 Weyl 潮汐矩阵，且无迹。以下所有矩阵积分均在同一平行屏幕架中进行。

**定理 3。** 引理 1 的子测度可先保留至少 $3m/4$ 的质量，使几乎每个保留读数 q 都同时有
\[
 \begin{split}
 & S\ge c_3>0,\qquad
 \tau\le \ell/8,\qquad
 [\lambda-\ell,\lambda]\subset I_i,\\
 &\exists\,\lambda_0\in[\lambda-\ell,\lambda-\ell/2],\qquad
          H(\lambda_0)\le H(\lambda)/4,\qquad
 \left|\int_{\lambda_0}^{\lambda}
          \frac{D(v)}{D(\lambda)}\,\mathcal R(v)\,dv\right|
                                      \ge H(\lambda)/2 .          \tag{9}
 \end{split}
\]
定理 2 可用于这份新测度，常数稍调即可。这里的 $\ell$ 随所测剪切反比缩短，并无整图统一曲率上界假设。

**证明。** 对每张实际首达图有 $e D\,d\lambda\,d\xi=J\,dz$，$J$ 为原图四维体积密度，一致有界，见主攻 R15-F 续 §13。因此 $S<c_3$ 的质量至多 $C c_3$。$\tau H>K a/8$ 的质量由 (3) 至多 $C/K$。以下只计余下的点。

记 $I_i$ 左端为 $l_i$，长度为 $b_i$。若 $\lambda-l_i<\ell$，在 $I_i$ 的前半段 $\tau\ge b_i/2$，用 (4) 或 Cauchy 付 $C\sqrt{E_i d_i}$。后半段 $H\le2Ka/b_i$，付 $2Ka d_i$。对标号求和至多
$C(a/\sqrt\varepsilon+K a^2/\varepsilon)=o(1)$。端点等号可一并计费。

余下若 (9) 的小 H 点不存在，按 $b\le\ell<2b$ 的二进 b 分组。该读数的后视段 $[\lambda-\ell,\lambda-\ell/2]$ 在 $\tau'\in[b/2,3b]$ 内，长度至少 $b/2$，其上 $H(v)\ge Ka/(8b)$。故**只要该组有一个这种坏点**，该线该带上就有
\[
      \int_{I_i\cap\{b/2\le\tau'\le3b\}}\tau'|\chi|^2D\,dv
                                            \ge c K^2a^2d_i .
\]
另一方面该组全部受测点都落在 $\tau\le b/4$ 且 $H\le Ka/b$，总质量不超过 $Ka d_i/4$。故坏组全部质量之和至多 $C\int\sum_i E_i\,d\xi/(Ka)\le C/K$，因左侧积分的区间关于 b 有界重叠。先选 $c_3$ 小、K 大，再取小 r 即够。

最后在二维屏上 $(\chi^2)^{\rm TF}=(\operatorname{tr}\chi)\widehat\chi$，所以
\[
               (D\widehat\chi)'=-D\mathcal R .
\]
两端 $D$ 比至多 $1+\varepsilon$，代入小 H 点即给 (9)。这一步读出的是有符号矩阵积分的模。∎

## 4　每个读数在原延拓图内的二择

把 $U'$ 放在稍大内图，保留固定余量。$Y=C|\partial g|$，$\mathscr W$ 表 Weyl 张量在图原坐标的欧氏分量模。沿线
\[
       |(1/e)'|\le Y,\qquad |\mathcal R|\le C e^2\mathscr W .       \tag{10}
\]
前式对 $-g(k,\partial_t)$ 用测地线方程。后式可把平行屏幕正交架在每点加 k 的倍数使之正交于 $\partial_t$，曲率收缩不变，所用代表一致有界。令 $e=e(q)$。沿 (9) 的短段向过去走，至 $e(v)$ 第一次离开 $(e/2,2e)$ 或至 $\lambda_0$ 为止。全程图时及坐标长度至多 $C e\ell= C K a/S\le C' a$，故小 r 时未出稍大图，亦仍在 P 未割。这里使用 $\partial_t,dt$ 均一致类时及大图内壁余量。若发生频率变倍，则
\[
     \int_{\rm 短段}Y^2\,dv\ge\frac{c}{e^2\ell},\qquad
     \int_{\rm 短段}Y\,dt\ge c .                                   \tag{11}
\]
前式用 (10) 和 Cauchy，后式用 $dt(k)\asymp e(v)$。若未变倍，则整段至 $\lambda_0$ 的图时长度与 $Ka/S$ 可比，按该点单位频率重置仿射参数有
\[
 \left|\int_{\lambda_0}^\lambda
  \frac{D(v)}{D(\lambda)}
       R(k/e,E_A,k/e,E_B)(v)\ e\,dv\right|\ge S/2,\qquad
 \int_{\rm 短段}\mathscr W\,dt\ge c S,\qquad
            \sup_{\rm 短段}\mathscr W\ge c S^2/a .                 \tag{12}
\]
式中 e 始终是该读数上的常数。于是同一份有势界的剪切测度在**每点**都要求 (11) 或 (12) 配合，短段就在真内图。没有将某一族线的高频率下界挪给另一族。

### 4.1　同点的源频率或原图 Weyl 绝对积分

取引理 1 的 $c$ 略小，记 $T=\exp(c/a^2)$，故所有保留读数均有 $H>T$。定义
\[
  \mathcal E_u=\int_{\rm 大图\ 首达}
                    Y^2D\,d\lambda\,d\xi,\qquad
  \mathcal W_u=\int_{\rm 大图\ 首达}
                   \mathscr W D\,d\lambda\,d\xi .
\]
实际保留开段在大图内仍按竖线首达读，因割前无时序且图中竖线类时。由 [R15-F 续 (46)](../OP56-025-GPT标准轮-20261227/R15-F-续.md) 同一换元，
\[
    \int_{r/2}^r (\mathcal E_u+\mathcal W_u)\,du
             =\int_{\mathcal T_r^+}(Y^2+\mathscr W)\,dV_g .         \tag{13}
\]
大图内所用实际首达层记 $\mathcal T_r^+$。可只用相应上界，不需外侧场方程。第一项积分一定为 $o(1)$，第二项没有此先验。

**推论 4。** 对每个 $0<\delta<1$，引理 1 与定理 3 的保留子测度 $\beta'$ 有
\[
 \begin{split}
 &\beta'\{\,e^2\le H^{1-\delta},\ \text{发生 (11) 的变倍}\,\}
                          \le C_\delta a^2 T^{-\delta}\mathcal E_u,\\
 &\beta'\{\,e^2\le H^{1-\delta},\ \text{没有变倍}\,\}
                          \le C_\delta a T^{-\delta}\mathcal W_u. \tag{14}
 \end{split}
\]
特别对所有充分小 r，长至少 $r/16$ 的 u **逐个**具有下列两项之一。

1. 在 $e^2>H^{1-\delta}$ 的实际读数上仍可取具有 (1) 势上界和固定正质量的子测度，且定理 2、3 均适用。这时同一批末段剪切、同一组多点的源单位频率都至少指数级大。
2. $\mathcal W_u\ge c_\delta T^\delta/a$，并有固定正质量、满足 (1) 势界的读数取 $e^2\le H^{1-\delta}$，在每一点出现 (12) 的真实潮汐。相应图时长度至多 $Ca/H^{(1+\delta)/2}$，峰值至少 $cH^{1+\delta}/a$。定理 2、3 亦适用。

因而若第二项出现在可比 r 的正份额，原图真 Weyl 的四维一次积分在该层至少 $c_\delta r T^\delta/a$。若有 $\int_{\mathcal T_r^+}\mathscr W\,dV_g=o(rT^\delta/a)$ 的尺度列，则该列长可比 r 的一批 u 上必有第一项。没有假定此额外界。

**证明。** 固定 $(\xi,i)$，这一次按 $M\le H<2M$ 作二进分组。该组全部保留读数的 $\tau\le Ka/(8M)$，故其质量至多 $C Ka d_i$。有一个读数满足 (14) 第一行集合条件，即由 (11) 得
\[
  \int_{I_i\cap\{\tau'\le 2Ka/M\}\cap\rm 大图}
              Y^2 D\,dv\ \ge\ c d_i M^\delta/(Ka).
\]
第二行则由 (9)(10) 得相应 $\mathscr W D$ 的积分至少 $c d_i M^\delta$。分别乘 $C (Ka)^2 M^{-\delta}$、$C Ka M^{-\delta}$ 支付整组，求和时仅需 $\sum_{M>T/2} M^{-\delta}\le C_\delta T^{-\delta}$。各短段可高度重叠，不曾把它们假设成互不相交。对 i、$\xi$ 求和即得 (14)。由 (13)，再舍去长至多 $r/16$ 的 u 即可使 $\mathcal E_u\le C/r$，故第一行代价一致趋零。余量按频率与是否变倍分开，至少一支保有固定正质量。∎

## 5　临界容量的加强。斜率在去帽后强半阶收敛

以下重新证明并加强 [R8-D §7](R8-D.md) 所需的半阶步骤。它可单独用于别的前沿。不在正深图下面使用真空方程，所用 $BV$ 仅是逐图条件。

**引理 5。** 在 $\mathbb R^3$ 设 $p_j=\nabla v_j$、$b_j$ 有共同紧支，均一致有界，$p_j\in BV$，$p_j\to0$ 强 $L^2$。设
\[
 b_j=A_j p_j+c_j,\quad \operatorname{div}b_j=\sigma_j,\quad
       \|\sigma_j\|_{\mathcal M}\longrightarrow0,
\]
其中 $A_j$ 一致有界、一致正定，减同一个常阵后强收敛于 $H^{1/2}$，$c_j\to0$ 强 $H^{1/2}$。令 $\mu_j$ 为支配 $|\sigma_j|$ 的正有限测度，质量趋零。取光滑非增 $\beta_0$，在 $[0,1]$ 为一、在 $[2,\infty)$ 为零，值域 $[0,1]$。置
\[
             w_j=\beta_0(I_1\mu_j).
\]
则
\[
 \boxed{\quad
   \|1-w_j\|_{H^{1/2}}+\|w_j p_j\|_{H^{1/2}}\longrightarrow0,\qquad
   \iint w_j(x)^2\frac{|p_j(x)-p_j(y)|^2}{|x-y|^4}dx\,dy\to0 .
 \quad}                                                           \tag{15}
\]
另允许 $p_j$ 是 $BV$ 函数和某一 $H^{1/2}$ 函数之和，这两项均有界但各项范数可依 j。

**证明。** 省 j。$1-w$ 的半阶齐次界是 [主攻 R14-G (65)](../OP56-025-GPT标准轮-20261227/R14-G.md) 的单调正势截断，整空间平方项可直接用 $I_1$ 的弱 $(1,3/2)$ 界和 $1-w\le\min(1,I_1\mu)$。令
\[
  K_l(h)=c_0(|h|^2+l^2)^{-1},\qquad
  T_l=-\nabla K_l*\operatorname{div},\quad
  E_l=\iint \frac{w(x)^2 |p(x)-p(y)|^2}{(|x-y|+l)^4}dx\,dy .
\]
$c_0>0$ 使 $K_l$ 的 Fourier 乘子为 $|\xi|^{-1}e^{-l|\xi|}$。记 $M=\|\mu\|$。有一致估计
\[
 \left|\int w^2 p\cdot T_l b\right|
                     \le C\big(M+\sqrt{M E_l}\big).              \tag{16}
\]
给出细节以明确这里没有把输出 p 当成无权半阶函数。由 $T_l b=-D K_l*\sigma$，固定输入 y，在 $d\le |x-y|<2d$ 的二进壳 $d\ge l$ 及中心球作分解。只计有 $w(x)>0$ 见证的壳或球。在其上把 p 换为 $B_{3d}(y)$ 平均，误差全部合计至多
\[
 C\sum_{d\ge l}\int w(x)^2
       \frac{\mu(B_{2d}(x))}{d^2}
       \fint_{B_{5d}(x)} |p(x)-p(q)|\,dq\,\frac{dx}{d}
                         \le C\sqrt{M E_l}.                      \tag{17}
\]
第一步只是 Fubini。第二步用 Jensen 和 Cauchy。确实令 $m_d(x)=d^{-2}\mu(B_{2d}(x))$，则
\[
 \sum_d d^{-1}\int w^2m_d^2
 \le C\int d\mu(y)\sum_{d:\ B_{2d}(y)\cap\{w>0\}\ne\varnothing}
                            d^{-2}\mu(B_{4d}(y))\le CM .
\]
末步对最小有效 d 取见证 $x_*$。全部较大尺度之和以 $C I_1\mu(x_*)$ 控制。另一个因子的平方至多 $C E_l$，因 $d\ge l$。平均项在每壳用奇核减常，减去
$\beta_0(\int_{|z-y|>4d}|z-y|^{-2}d\mu(z))^2$。近场平均给 $C\mu(B_{4d}(y))/d^2$，远场按一阶核差给
$C\sum_{k\ge2}2^{-k}\mu(B_{2^{k+1}d}(y))/(2^kd)^2$，有效壳上同一见证点求和有界。中心球只用核一范数。故平均项至多 $CM$，即 (16)。

现在利用 $T_l$ 核为**对称矩阵的偶核**，模至多 $C(|h|+l)^{-4}$。将 $T_l$ 从 b 移到 p 时，两个积分的差由
\[
 C\iint\frac{|w(x)^2-w(y)^2|(|p(x)-p(y)|+|b(x)-b(y)|)}
                       {(|x-y|+l)^4}dx\,dy
        \le C\sqrt M\big(\sqrt{E_l}+B\big)                        \tag{18}
\]
控制，其中 $B$ 为 $A,c$ 的齐次半阶范数之和。第一步对 x、y 交换平均，常值 p、b 即使方向不同也抵消。第二步用 $|w^2(x)-w^2(y)|\le(w(x)+w(y))|\Delta w|$ 及 $\Delta b=A(x)\Delta p+\Delta A\,p(y)+\Delta c$。由于 p 是梯度，
\[
 T_l p=|D|e^{-l|D|}p=-\partial_l P_l*p
\]
其中 $P_l$ 为 Poisson 核。其积分为零，故
\[
 \int w^2 b\cdot T_l p
   =\tfrac12\iint \partial_l P_l(x-y)
              (w^2(x)b(x)-w^2(y)b(y))\cdot(p(x)-p(y))\,dx\,dy .   \tag{19}
\]
$\partial_l P_l(h)=c(|h|^2-3l^2)/(|h|^2+l^2)^3$。先对固定 j 证 $E=\lim_{l\downarrow0}E_l$ 有限。$|h|\le 4l$ 上的 $E_l$ 贡献至多一常数 $C_j$，由有界 BV 部分的 $\|\Delta_h p^{BV}\|_2^2\le C_j|h|$ 和半阶部分的范数可知。式 (19) 在此球的绝对值亦有界，拆出 $\Delta w^2$ 用 (18) 的同一 Cauchy，只需球内的 $\Delta p$。球外核正且与 $|h|^{-4}$ 可比，拆出 $w(x)^2 A(x)\Delta p$，余项至多 $C(B+\sqrt M)\sqrt{E_l}$。由椭圆性、(16)(18) 得 $E_l\le C_j+C_j\sqrt{E_l}$。所以 E 有限。这一步不需要关于 j 的 BV 界。

于是 (19) 的极限可直接按绝对可积控制，核心负号部分消失。再以 (16)(18) 估计，得
\[
 c E\le C(M+\sqrt M B)+
       C\sqrt E\left(\sqrt M+\|c\|_{\dot H^{1/2}}+
       \left(\iint\frac{|\Delta A|^2 |p(y)|^2}{|x-y|^4}dx\,dy\right)^{1/2}\right).
\]
末项恢复 j 后趋零，因 $A_j$ 强半阶且 $p_j$ 一致有界、依测度趋零。故 $E\to0$。用 $|\Delta(wp)|\le w(x)|\Delta p|+\|p\|_\infty|\Delta w|$ 即得 (15)。∎

**用于真图。** 取 R8-D (24) 的 $f_j,f$，在所用稍大盘 $|\operatorname{div} X_j|\to0$。仍按该稿 §7.1 的椭圆式得 $D f_j\to Df$ 强 $L^2$、$Df\in H^{1/2}$。用固定内支 $\psi$ 局部化，取
\[
   v_j=\psi(f_j-f),\quad b_j=\psi(X_j-X),\quad
            A_j=J_j(\hat g_j^{ik})_{i,k=1}^3 .
\]
把 $A_j$ 在支集外平滑过渡至单位阵。$c_j=b_j-A_j\nabla v_j$ 仅含 $\psi$ 乘图度量差与有界半阶 $Df$ 的积，和 $A_j(f_j-f)\nabla\psi$，均强半阶趋零，由图度量一致、强半阶收敛及有界半阶乘积法则。$\operatorname{div} b_j$ 的额外项总量趋零。引理 5 的最后一条允许扣掉 $\nabla(\psi f)$。因而在任意更小内盘可得
\[
    w_j Df_j\to Df,\qquad
    w_j P(\hat g_j,Df_j)\to P(\hat g,Df)
                                  \quad\text{强 }H^{1/2},         \tag{20}
\]
其中 P 为参数紧集上的光滑函数。后式可在 $w_j\ge1/2$ 用前式直接组合，一般情形则展开差商。具体地，将 $P(\hat g_j,Df_j)-P(\hat g,Df)$ 写成参数差乘光滑有界系数，带 w 的参数差强半阶趋零。系数差商乘参数差时，$w_j(x)|\Delta Df_j|$ 由 (15) 及固定 $\Delta Df$ 控制，其余同理。这里 $w_j$ 允许是实际势的未平滑截断。

## 6　可使选出的全部测度在临界势的尾部一致趋零

**定理 6。** 引理 1 的 (1) 可同时加强为
\[
 \boxed{\quad
     \lim_{\rho\downarrow0}\ \sup_{r,u,x}
       \int_{|z-x|\le\rho}|z-x|^{-2}\,d\beta=0 .
 \quad}                                                           \tag{21}
\]
这里取所有充分小 r 及相应保留 u，允许重选共同正常数和子测度。定理 2 的 n 个边缘的等权混合也有 (21)，n 固定时每个单独边缘同样成立。特别这些竖标推前测度在局部 $H^{-1/2}$ 预紧。若只从 (43) 作极大极小交换，直接得到的是有界性，未包含 (21)。

### 6.1　小支撑测试的统一上界

沿用引理 5 应用中 $w=w_j$，只取实际的 $\mu_j=|\operatorname{div} b_j|$。令 $\mathcal B_j^{ac}$ 表 R8-D (24) 对 Lebesgue 测度的密度。固定内支张量测试 $P_0$。对任意 $0\le v\le1$、$v\in H^{1/2}_{\rm loc}$，有
\[
 \int v w_j^2 P_0:\mathcal B_j^{ac}
          =\sum_{\ell=1}^{L_0}
               \big\langle \partial_{i_\ell} B_{j,\ell},\,
                                     v A_{j,\ell}\big\rangle
                  +O(|\sigma_j^{\rm graph}|(U')) .              \tag{22}
\]
这里 $\sigma_j^{\rm graph}=\operatorname{div} X_j$ 表原图膨胀。全部 A、B 取统一内支、一致有界且各自强半阶收敛。常数不含 v 的半阶范数。确实 $w^2D p=w D(wp)-wp D w$，$p=D f_j$。$D\hat g_j$ 项直接用 $w^2P(\hat g_j,p)$，由 (20) 即可。对第一恒等式可先平滑 p 再固定 j 取极限。设 $p_l=\eta_l*p$，则
$w p_l-\eta_l*(wp)\to0$ 强半阶。其平方模的平方根为 $o(\sqrt l)$，来自 w 的平移连续模和 p 有界；$|h|\le l$ 的二次模增量至多
$C\|\Delta_h w\|_2+o(\sqrt l)|h|/l$，由核差及 w 自身的差给出。大 h 用原二次模，两段代回半阶差商。乘上固定有界半阶 v、截断和 w 后仍可在强半阶下过极限。左边 $D p$ 的绝对连续部分在一范数下取极限，奇异部分的误差至多 $C |D^s p|(U')\le C|\sigma_j^{\rm graph}|(U')$，因为半凹首达的奇异 Hessian 一侧定号。该式无需给 v 在割支上指定取值。取 $v=1$ 时右边极限即 R8-D (25) 对 $P_0$ 的配对。

在下式把单项的指标 j、$\ell$ 省略。$\partial_i=|D|\mathcal R_i$，其中 $\mathcal R_i$ 为符号 $i\xi_i/|\xi|$ 的 Riesz 变换。用半阶能量的双线性核，对 $v=\max_{1\le k\le k_0}v_k$，$0\le v_k\le1$，有
\[
 \begin{split}
 |\langle\partial_i B,v A\rangle|
 \ \lesssim\
     &\iint\frac{v(x)|\Delta_{xy}A|\,|\Delta_{xy}\mathcal R_i B|}
                       {|x-y|^4}dx\,dy\\
     &+\|A\|_\infty\sum_{k=1}^{k_0}
          \iint\frac{|\Delta_{xy}v_k|\,|\Delta_{xy}\mathcal R_i B|}
                       {|x-y|^4}dx\,dy .                           \tag{23}
 \end{split}
\]
第一项在 $\|v\|_2$ 小时可统一取小，由 A、B 的强半阶收敛，两差商之积在一范数收敛。对任一固定 k，若 $\|v_k\|_{H^{1/2}}\le C_k$，则第二行中该项在 $\|v_k\|_2$ 小时也可统一取小。先选距离 $\rho_k$，在 $|x-y|<\rho_k$ 用 $\mathcal R_i B$ 的半阶尾和 $C_k$，在补集用 $C\rho_k^{-1/2}\|v_k\|_2$ 和全半阶界。应用于连续变化的真图时，这里的统一先指对所有足够小 r、$|\sigma_u^{\rm graph}|(U')\le r$ 的图。每个 k 可有各自的门槛 $r_k>0$，因沿这些图的任一趋零序列均有 (20)。以下另处理 $r\ge r_k$，避免无限多门槛的交集问题。

### 6.2　测试所有临界近场

设 $P_s$ 是 $\mathbb R^3$ 的 Poisson 核，
\[
 L_d=\int_0^d P_s\,ds
       =c\,\frac{d^2}{|x|^2(|x|^2+d^2)},\qquad
       |D|L_d=\delta_0-P_d.
\]
任选正测度 $\zeta_k$，$\|\zeta_k\|\le2^k$，置
\[
            v_k=\min(1,2^{k+1}L_{d_k}*\zeta_k),\qquad k\ge1.
\]
那么
\[
       \|v_k\|_1\le C 4^k d_k,\qquad
       \|v_k\|_{\dot H^{1/2}}^2\le C 4^k .                       \tag{24}
\]
后式用 $|D|L_d$ 的测度界和 R14-G (65) 的单调 Lipschitz 截断，先平滑 $\zeta_k$，再 Fatou 即可。若 $\sum_{k=1}^{k_0}L_{d_k}*\zeta_k\ge1$，则 $\max_{k\le k_0} v_k=1$。

选固定 $P_0$ 使 (22) 在 $v=1$ 时的极限为 $m_0>0$，缩放使其范数至多一。给定小 $\eta_0>0$，可取 $d_k\downarrow0$，使任意有限 $k_0$ 和任意上述 $\zeta_k$ 对应的 $v=\max_{k\le k_0}v_k$ 都有
\[
          \left|\int v w^2 P_0:\mathcal B_u^{ac}\right|
                          \le \eta_0                                      \tag{25}
\]
对所有足够小 r、$|\sigma_u^{\rm graph}|(U')\le r$ 的图成立。

具体地，先把 (22) 的 $O(r)$ 误差和 (23) 第一项对于足小的 $\sum 4^k d_k$ 控到所需小量，固定 r 总上限。对第二项依次给每个 k 分配一个总和足小的 $c\eta_0 2^{-k}$，取递减 $r_k\downarrow0$ 和充分小的 $d_k$，使 $r<r_k$ 时该项满足分配值。对固定 r，先只令 $v_{\rm early}=\max_{k\le k_0,\,r<r_k} v_k$，上面已得所需界的一半。若尚有余项，令 $k_*$ 为第一个使 $r\ge r_{k_*}$ 的指标，则 $u\ge r_{k_*}/2$。这些首达图在内盘上的 $\mathcal B_u^{ac}$ 有
\[
            |\mathcal B_u^{ac}|
         \le C_{k_*}\big(1+|z-z_{\rm vertex}|^{-1}\big)
                                     +C|\sigma_u^{\rm graph,ac}| .          \tag{26}
\]
无顶点靠近时去掉倒数项。原因是该批点源在物理紧集，首达图也留在物理紧集，后者由最晚点源即 $c(-r_{k_*}/2)$ 的严格命中余量及固定底壁给出。除源顶点邻域外，沿任一实际割前线退后一个统一内图短段，以该短段初点的局部光锥作上支撑，得 Hessian 的统一上界。源顶点附近用光滑度量在因果凸小盒的锥尖上界 $C_{k_*}/|z-z_{\rm vertex}|$，按点源紧性可统一选盒。负特征值用空间逆块一致椭圆及 $\operatorname{div}X_u$ 密度控制，后者系数 C 与 $k_*$ 无关，固定紧块上的图内度量导数可并入首项。于是 (26) 成立。$\int(v-v_{\rm early})$ 至多 $C\sum_{k\ge k_*}4^k d_k$，倒数项在三维一致局部平方可积。每步再减小 $d_k$，使每个这样的尾和小到按 (26) 及 $O(r)$ 支付剩下一半。可先选定所有 $r_k$、各 $C_k$，再令第 k 项小于前 k 个尾和门槛的最小值乘 $2^{-k}$。这就得 (25)。

### 6.3　交换量词与高频紧性

由 (22)(25)，所有合格图都有
\[
 \int_{\{\sum_{k=1}^{k_0} L_{d_k}*\zeta_k<1\}}
                            |\mathcal B_u^{ac}|\,dz\ge m_0/2 .
\]
此处只在 $P_0$ 支承的盘中计量，$\eta_0$ 已固定足小。换回仿射剪切，按 R8-D (40)–(43) 的固定小常数删量，去掉 (2) 不满足的点后，在长至少 $r/8$ 的 u 仍有固定正下界，且不依赖 $k_0,\zeta_k$。其中 $\int d_*\,d\xi\le Ca$ 的筛选可与引理 1 同做。用 §1 极大极小证明，改以所有有限个 $k,x$ 对应的核 $2^k L_{d_k}(x-z)$ 为对手，允许凸组合。其组合至多用上述有限多份 $\zeta_k$ 的质量，因此有同一子测度、质量固定且
\[
          \sup_x\int L_{d_k}(x-z)\,d\beta\le C 2^{-k}
                                   \qquad(k=1,2,\ldots).
\]
由 $L_{d_k}(x-z)\gtrsim|x-z|^{-2}$ 在 $|x-z|\le d_k$ 成立即得 (21)，大距离由有限质量支付。最后 $\int (L_{d_k}*\beta)\,d\beta\le C2^{-k}$，通过 Fourier 意义的 $(1-e^{-d_k|\xi|})/|\xi|$ 得统一高频小尾。低频由支承有界、质量有界得预紧。∎

此加强不意味着投影的三维绝对连续性。但它排除了受测剪切的整份有效子质量在任意越来越细的尺度上仍必须付固定半阶负范数。例如在底盘内有一个固定紧集 E，其 $\mathcal H^2$ 有限，则 $\beta(N_\delta(E))\to0$ 一致成立。可先用直径小于 $\rho$ 的开球覆盖并抽有限子覆盖，使半径平方和有统一上界，再取 $\delta$ 使邻域仍在覆盖内，最后用 (21)。还可让紧集随 r 变化，条件是存在最大半径趋零而半径平方和有界的直接球覆盖。此点与单独的 (1) 不同。

## 7　同一角标上至少常数倍 $a^{-2}$ 个互不相交的真潮汐短段

现在可以在定理 2 中同时指定**连续读数的短段相对位置**，比仅有 $\tau$ 分离强。沿用定理 3 的测度。仍可在其中任选子测度，只需有固定正质量。令 $\varepsilon\in(0,1/4)$，$a/\varepsilon\to0$，(7) 的小常数依所留质量重选。以 $\ell_j=Ka/H_j$ 记第 j 个短段长度。给定任意 $n\ge2$ 满足 $n\le c_4\varepsilon/a^2$，设
\[
                         B=\frac{c_5\varepsilon}{n a^2}.
\]
可取固定 $c_5>0$、再取 $c_4$ 充分小，使 $B\ge10$。

**定理 7。** 定理 2 的联合测度还可要求
\[
      \ell_{j+1}\le \tau_j e^{-B},\qquad
      H_{j+1}/H_j\ge8 e^B,\qquad
      \tau_{j+1}/\tau_j\le e^{-B}/8 .                              \tag{27}
\]
质量仍有固定正下界，单边缘改由 $4n\beta$ 控制。故每个 (9) 的实际潮汐积分所用仿射段全在同一根线的同一面积带中，互不相交。可固定 $\varepsilon$ 并取 $n=\lfloor c_4\varepsilon/a^2\rfloor$，也可取 $n$ 有界并使 B 达到 $c/a^2$。所有读数 $H_j$ 是同一源归一，按 $H_j$ 和 $H_{j+1}$ 的比可消去这一归一。

**证明。** 仍用 (7) 后的奇数分位段。给定前一个读数 $\lambda_j$，在其后的全部受测位置中，$\ell'>\tau_j e^{-B}$ 者的质量至多
\[
 d_i\int_0^{\tau_j}
     \min\left(\frac{Ka e^B}{\tau_j},\frac{Ka}{8t}\right)dt
                              \le CKa d_i(1+B).
\]
这里第二项正来自 (9) 的 $\tau'H'\le Ka/8$，无需知道 $\tau_j H_j$ 的下限。按 (7)，选 $c_5,c_4$ 足小使上式不超过 $w_i/(4n)$。因此下一份质量 $w_i/(2n)$ 的分位段，给定前一读数后仍可删去这些坏读数，按剩余质量归一选下一个。每个条件分布受 $4n\beta_{\xi,i}/w_i$ 支配，故逐步选择无需累乘损失。由 (9) 立得 (27) 后两式及不相交。各中间偶数分位段未动，(5)(6) 保持。∎

### 7.1　低源频率整条实链都在同一次小图访问里

在 (14) 的低频部分 $e^2\le H^{1-\delta}$，还可删除势子测度中趋零的质量，使**从每个留下读数向未来，至其所在 $I_i$ 的整个右端为止**，始终没有离开大图且
\[
         \sup_{v\in I_i,\,v\ge\lambda}
             |e(v)/e(\lambda)-1|\le C T^{-\delta/4}.              \tag{28}
\]
向过去至 $\lambda-\ell$ 也可这样。这里仍取 $\mathcal E_u\le C/r$ 的各 u。的确在此前后时段内，若相对变化第一次达到 $T^{-\delta/4}$，则至此为止的图时长至多 $C e\ell\le C a$，不会先离图。由 (10) 和 Cauchy 至少付出
\[
             c T^{-\delta/2}\ell^{-1}e^{-2}
                               \ge c T^{-\delta/2}H^\delta/a
\]
的 $Y^2$ 仿射积分。用 (14) 同一证明，坏质量不超过 $C_\delta a^2 T^{-\delta/2}\mathcal E_u=o(1)$。本论证只追到与读数同一面积带内的末端，不将其当成整线首割点。

故推论 4 第二支的联合测度可按此加选。几乎每组读数的全部短段已在同一次访问中，平行架可同取，真实频率从最早短段到最晚短段相对误差趋零。尤其
\[
   S_{j+1}\ge 4 e^B S_j,\qquad
   S_1\ge T^{(1+\delta)/2},
\]
而实际图时段长度与 $a/S_j$ 可比。它们的总包络在第一读数周围的坐标半径 $Ca/S_1$ 内。可固定 $\varepsilon$，取 $\asymp a^{-2}$ 个**同一次访问、同一平行架、无频率放大**的真潮汐积分，各有 (12) 的有号下界，尺度至少几何分离。不是把不同光线各给出的若干峰相加。

### 7.2　所有源频率时，留在同图的增长或退出费用

在定理 7 的任一相邻对上，由 (27)，
\[
         \frac{e_{j+1}}{e_j}\ge e^{B/2}
          \quad\text{或}\quad
         \frac{S_{j+1}}{S_j}\ge8 e^{B/2}.                          \tag{29}
\]
若前者成立且两点间整段仍在大图，按测地线方程有
$\int Y\,dt\ge c B$。若两点间出大图，只计出图前的这一小段仍有
\[
                 \int_{\rm 出图前} Y\,dt\ge c\log(1/a).           \tag{30}
\]
确实初点有固定内余量，真实段出图至少需固定正的坐标长度，而 $e_j \tau_j\le Ka/(8S_j)\le C a$，故出图前某处的 e 至少是 $c'e_j/a$。这些费用在不同相邻段上互不重叠。若后一项成立，则下一次 (11) 或 (12) 的实际坐标长度至多 $Ca e^{-B/2}$，相应 (11) 至少需 $c e^{B/2}/a$ 的图时 $Y^2$ 积分，或 (12) 需 $\sup\mathscr W\ge c e^{B}/a$。这是对每条保留链的逐段陈述，尚不是四体积的平方费用。

## 8　低频一支的同次访问。绝大多数尺度上，真沿线潮汐不能持续到邻近的普通体平均

本节给出低源频率一支的又一实际必要条件。不对 $\partial \Gamma$ 作任何积分上界假设。这里“低”仅指 $e^2\le H^{1-\delta}$，不表示图时频率绝对小。沿任意取得推论 4 第二支的 $(r,u)$，保留 §7.1 的固定正质量及 (21)，r 趋零。固定 $\varepsilon$，取 $n=\lfloor c_6/a^2\rfloor$，$c_6>0$ 足小。

**定理 8。** 定理 7 和 §7.1 的一组读数可另配一个同带同线、更晚的实际读数 $q_*$。仍有固定正的联合质量。记 $x_*$ 为 $q_*$ 竖标，$q_j$ 的物理尺度取为
\[
                  d_j=e_j\ell_j=Ka/S_j .
\]
于是 $d_{j+1}\le d_j/4$，第 j 个完整潮汐段在四维欧氏球 $B_{C d_j}(q_*)$。下面任取固定 $C_0$ 足大。在所取联合测度乘 j 的均匀概率测度下，依测度有
\[
 \begin{split}
 &\frac1{a^2 d_j^2}
   \int_{B_{C_0 d_j}(q_*)\cap M}|\partial g|^2\,dV_g
                                         \longrightarrow0,\\
 &\frac1{a^2}\fint_{B_{C_0 d_j}(x_*)}
     |D f_u-(D f_u)_{B_{C_0 d_j}(x_*)}|^2\,dx
                                         \longrightarrow0.       \tag{31}
 \end{split}
\]
$M$ 表图下真实物理域，$(\,\cdot\,)_B$ 为球平均。换言之，可舍去趋零的联合质量，再在每组读数中舍去 $o(n)$ 个指标，使 (31) 一致成立。同时每个未舍指标保留 (12) 的有号真潮汐。特别
\[
 \frac{d_j^2}a \sup_{B_{C_0d_j}(q_*)\cap M}\mathscr W \ge c_7,\quad
 \frac{d_j^3}a \sup_{B_{C_0d_j}(q_*)\cap M}|\partial\operatorname{Weyl}|
                                                  \longrightarrow\infty . \tag{32}
\]
后一个导数取原光滑坐标的分量导数。更具体地，使同一个平行屏幕读数下降一半所需的**坐标平移**长度为 $o(d_j)$，沿平移后的曲线使用平移前的同一组坐标分量和权。这不是对任一特定相邻真测地线的结论。

**证明第一步，保留末点的统一边缘。** 在每个 $(\xi,i)$ 的归一分位中，只用前半做 §7 的 n 次读数，按 $4n$ 分位组取前 $2n$ 份中的奇数份。每次选择删量照 (27) 的证明至多一半，调整 $c_5,c_6$ 即可。在最后四分之一另取 $q_*$，用这段区间内的概率，不再要求它和 $q_n$ 的尺度分离。故 $q_*$ 的竖标推前 $\nu$ 受 $4 z_\#\beta$ 支配，**无 n 倍**。记 $B_{C d_j}(q_*)$ 时包括先向过去走的 $\ell_j$ 部分及由第 j 读数至 $q_*$ 的全部后段。它们的仿射总长至多 $\ell_j+\tau_j$，由 (28) 给出该空间位置界及尺度分离。由 (12) 有 $d_j^2\sup\mathscr W\gtrsim a$。

**第二步，能量和。** 对联合测度记为 $\Pi$。所有 $d_j$ 至多为 $C a\to0$。每组读数有几何级数界
\[
 \sum_j d_j^{-2}\mathbf1_{\{|q-q_*|<C_0 d_j\}}
     \le C' |x-x_*|^{-2}\mathbf1_{\{|x-x_*|<C' a\}},
\]
其中 x 为 q 的竖标。由 (21) 和体一阶能量有限，
\[
 \int d\Pi\sum_j d_j^{-2}
     \int_{B_{C_0d_j}(q_*)\cap M}|\partial g|^2\,dV_g=o(1).          \tag{33}
\]
即使只用 (1)，因为四维球都限制在越来越薄的顶领圈，同样可得 (33)。除以 $na^2\asymp1$ 给 (31) 首行。

对第二行，记 $p=Df_u$，$w$ 取引理 5 的帽。对局部化后的 $P=wp$，按 (20) 沿所取任意序列强半阶收敛。令 $e_P(x)=\int |P(x)-P(y)|^2|x-y|^{-4}dy$。在三维半径 d 球 B 上
\[
       \fint_B |P-P_B|^2 \le C d^{-2}\int_B e_P(x)\,dx .
\]
这是球内双差商直接估计。因此 (33) 的同一算法用 (21) 及统一 $\|e_P\|_1$，给出该振幅均方在 j 上的和为 $o(1)$，这里和仍对 $\Pi$ 积分。余下 $p-P$ 需核查，因为普通的 $L^2$ 收敛不能直接按 n 个球相加。由 (1) 和 $\|\mu_j\|\to0$，在 $q_*$ 边缘测度下 $\int I_1\mu_j(x_*)d\nu=o(1)$，这里 $\mu_j$ 指引理 5 的该图膨胀控制测度，指标不随读数变化。可先舍去 $I_1\mu_j(x_*)>1/8$ 的组，质量 $o(1)$。其余在 $B_R(x_*)$ 中，
\[
       \fint_{B_R(x_*)}|p-P|^2
            \le C\fint_{B_R(x_*)} (1-w)
            \le C R^{-2}\mu_j(B_{2R}(x_*)).
\]
远于 $2R$ 的势至多为 $4 I_1\mu_j(x_*)\le1/2$，近场的平均给右边。取 $R=C_0d_j$ 在 j 上相加，按几何级数至多 $C I_1\mu_j(x_*)$。故在保留组中的积分亦为 $o(1)$。再除 $na^2$ 给 (31) 次行。两次 Markov 即得文中的一致版本。

**第三步，同尺度体积测试和真实短段。** 令 $\rho=d_j$。对支在 $B_{C_0\rho}(q_*)\cap M$ 的任意光滑内支坐标测试张量 $\varphi$，各分量满足 $|\varphi|+\rho|\partial\varphi|\le C_1$，有
\[
   \left|\int \operatorname{Weyl}:\varphi\,d^4q\right|
     \le C_{C_1}\left(\rho\|\partial g\|_{2,B_{C_0\rho}(q_*)\cap M}
                          +\|\partial g\|_{2,B_{C_0\rho}(q_*)\cap M}^2\right)
                      =o(a\rho^2) .                             \tag{34}
\]
真空中 Weyl 即 Riemann，取全下指标，坐标线性主部为度量二阶导数的常系数组合，作一次分部即得。这里的 $d^4q$ 是坐标 Lebesgue 体积，球和范数与 $dV_g$ 一致可比。常数可以依赖固定 $C_1$。

在 (12) 左边用一个单位屏张量读出该积分的模并固定符号。将 $k/e_j$、屏代表及 $D(v)/D(\lambda_j)$ 的坐标乘积记作 $F(v)$，上界一致。屏代表可在各点加 k 的倍数使之与 $\partial_t$ 正交，积分不变。所有原物理点上
\[
  \mathcal P(0):=
  \int_{\lambda_0}^{\lambda_j}
     F(v):\operatorname{Weyl}(q(v))\,e_j\,dv\ge c\,a/\rho ,
              \qquad \int_{\lambda_0}^{\lambda_j} e_j\,dv\le\rho .
\]
令 $\mathcal P(b)$ 在 Weyl 的自变量中将 $q(v)$ 换为 $q(v)+b$，保持其他因子不变。任取固定小 $\epsilon>0$，在坐标向过去的位移 $-\epsilon\rho\,\partial_t$ 周围半径 $c'\epsilon\rho$ 的四维球上取光滑单位质量非负核，$c'$ 依统一顶斜率足小。整个平移管仍在物理内侧，且在 (34) 大球中，直线平移路径也在内侧。$\mathcal P(b)$ 对该核的均值是 (34) 的测试，乘 $\rho^3$ 后的测试张量满足其中的界，$C_1$ 可依 $\epsilon$。故均值为 $o_\epsilon(a/\rho)$。至少有一个位移 b 使 $\mathcal P(b)\le\mathcal P(0)/2$。先令尺度趋零再让 $\epsilon\downarrow0$，或取慢对角列，得到所述 $o(\rho)$ 平移。以原图平均值定理作用于这条平移，得到 (32) 第二式。∎

**实际窄束上的解释。** 对任一取值同号的四维读数族，若其加权推前到图内的张量密度 $\mathcal J$ 满足 $\rho^3\|\mathcal J\|_\infty+\rho^4\|\partial\mathcal J\|_\infty\le C$，且支承在上述物理内球，那么该族以此密度取的积分不可能仍有 $c a/\rho$ 的同号下界，直接用 (34)。这给真束需要违反的一项定量条件。仅有天球初标附近的开集不能保证相同尺度的这项界。

### 8.1　真首达图本身也不能保持同尺度的有号形变

这里用三维图的实际读数，毋需平移四维曲线。保留定理 8 的同一支和相同删量方式。记 $z_j$ 为第 j 个强剪切点的竖标，$\rho=d_j$，$B_R=B_R(x_*)$，$w$ 为该图的帽。任给固定的 $C_0$ 足大，有
\[
 \begin{split}
 &\fint_{B_{C_0\rho}}(1-w)\,dx=o(a^2),\\
 &\sup_{\substack{\varphi\in C_c^1(B_{C_0\rho})\\
                    |\varphi|+\rho |D\varphi|\le1}}
     \left|\int w^2\varphi:\mathcal B_u^{ac}\,dx\right|
                                                  =o(a\rho^2).      \tag{35}
 \end{split}
\]
因而有单位常矩阵 $P_j$，使
\[
  P_j:\mathcal B_u^{ac}(z_j)\ge c a/\rho,\qquad
  P_j:\mathcal B_u^{ac}(z_j')\le c a/(2\rho)
              \quad\text{在某个正则真实读数 }|z_j'-z_j|=o(\rho) .
                                                                    \tag{36}
\]
两点均是同一发出事件的首达。后一处未要求在 (2) 内。特别若从 $z_j$ 起的同一正则支含某个固定倍数 $\rho$ 的三维球，则在该球内
\[
                 \rho^2\sup |D_z\mathcal B_u^{ac}|/a\to\infty .
\]
若该正则半径为 $o(\rho)$，则本结论不要求接着从割缝另一边付导数。

**证明。** 第一式已在定理 8 第二步证明。对 (22) 用物理底坐标中固定的局部化帽，令被测球在其恒为一的盘内，暂把光滑测试 $\varphi$ 留在配对外层。全部半阶 A、B 函数的能量密度 $e_A,e_B$ 仍有统一一范数界。重复 (33) 的近势估计，且另对 $|\sigma_u^{\rm graph}|$ 用 (1) 及总量趋零，得绝大多数所留指标有
\[
 \rho^{-2}\left[\sum_\ell\int_{B_{2C_0\rho}}
              (e_{A_\ell}+e_{B_\ell})dx+
                |\sigma_u^{\rm graph}|(B_{2C_0\rho})\right]=o(a^2).
                                                                    \tag{37}
\]
每一配对在 $x=x_*+\rho y$ 的单位尺度下，$B_\ell$ 减较大球上的平均再乘固定截断，其完整半阶范数为 $o(a)$。因原齐次半阶能量在此缩放中除以 $\rho^2$，低频由球内双差商及平均消去。$\varphi A_\ell$ 在同一尺度的完整半阶范数有界。因此对偶配对换回原尺度至多 $\rho^2 o(a)$。式 (22) 的奇异部误差这一次只用 $B_{2C_0\rho}$ 的量，因为平滑 p 时可先固定该球再取平滑尺度趋零。得 (35)。

由 (8) 及屏张量与图张量模可比，$|\mathcal B_u^{ac}(z_j)|\gtrsim S_j=Ka/\rho$。按该张量取单位测试方向 $P_j$。若在某固定 $\epsilon\rho$ 球内所有正则读数均有该分量至少 $ca/(2\rho)$，则取光滑非负定形帽，缩到此球并按固定 $\epsilon$ 乘常数使满足 (35) 的约束。正则点满测，(35) 第一式使其积分至少 $c_\epsilon a\rho^2$，矛盾。慢对角取 $\epsilon\downarrow0$ 即得 (36)。若球内全正则，末条由沿直弦的平均值定理。∎

## 9　临界频率比没有幂损失。一次估计整条末段上的联络

上面按 $e^2\le H^{1-\delta}$ 分支。这里用同一条线的固定仿射末端，允许实际比 $e^2/H=e/S$ **发散到任意预选的多项式阈值，只要满足下方的能量条件**。这一估计不对不同频率带分别向同一个端点收取代价。

在定理 3 的每个保留读数 q，沿所在 $I_i$ 的以下整段
\[
                 J_q=I_i\cap[\lambda-\ell,\ L)
\]
从 q 向两侧分别追踪至第一次变倍或出图为止。按 §4 及 $\tau\le\ell/8$，不可能先出图。若 $I_i$ 有开端，则只读开段内的上确界。记
\[
   Z(q)=\min\left(1,\int_{\rm 两侧追踪部分}Y\,dt\right).
\]
Y 的固定常数取到足够大，故变倍时 $Z\ge c>0$。若 $Z=o(1)$，整个 $J_q$ 都在同一图内且 $e(v)/e(q)=1+O(Z)$，**平行运输的归一方向和标架**在坐标中的相对变化也受 $C Z$ 控制，由 $\int|\Gamma|\,dt\lesssim Z$ 和 Grönwall 得到。标架取在 q 有界的初始正交架，不能任取已有无界坐标分量的标架来断言绝对变化小。

**定理 9。** 对任意定理 3 的保留测度 $\beta'$，有
\[
 \boxed{\qquad
        \int \frac{H}{e^2} Z^2\,d\beta'
                           \le C a^2\mathcal E_u .
 \qquad}                                                          \tag{38}
\]
此外任意 $G>0$ 都有
\[
 \beta'\{e^2/H\le G,\ \text{在 }J_q\text{ 无变倍}\}
                             \le C a G\,\mathcal W_u .             \tag{39}
\]
均不用 $H>T$ 的截断，常数无频带数和 G 依赖。

**证明。** 固定 $(\xi,i)$，令 $F(s)=Y(\gamma(L-s))$，只在 $\lambda'\in I_i$ 且在大图中读取，其余置零。对 $b\le\ell<2b$ 的二进 b，全部受测读数 $\tau\le b/4$，总 $\beta'_{\xi,i}$ 质量至多 $C Ka d_i$。每点的
\[
          Z/e(q)\le C\int_0^{3b} F(s)\,ds,\qquad H\le Ka/b .
\]
故该组对 (38) 左边的贡献至多 $C (Ka)^2 d_i b^{-1}(\int_0^{3b}F)^2$。二进 Hardy 不等式给
\[
       \sum_b b^{-1}\left(\int_0^{3b}F\right)^2\le C\int F^2.
\]
具体将 $(0,3b)$ 分成半径 $3b\,2^{-k}$ 的二进环，左边取平方根后是 $\ell^2$ 序列与 $C2^{-k/2}$ 的卷积范数。于是乘回 $d_i\asymp D$，在不交 $I_i$ 和全部初标上相加即证 (38)。

对 (39)，固定 $M\le H<2M$ 的二进 M。若该组有一个符合条件的 q，由 (9)(10) 得
\[
    M\le C\int_{I_i\cap\rm 大图}
           \mathbf1_{\{e(v)^2\le8 G M\}} e(v)^2\mathscr W(v)\,dv .
\]
这里保留的是受积点的 $e(v)^2$，没有先用 $G M$ 抹去它。以整组质量上界 $CKa d_i$ 乘右侧再除 M，交换 M 求和，因
$\sum_{M\ge e(v)^2/(8G)} e(v)^2/M\le C G$，同一份 $\mathscr W$ 可以支付所有重叠段。证毕。∎

**实际阈值。** 置 $b_r=r+\int_{\mathcal T_r^+}Y^2\,dV_g=o(1)$。在引理 1 的 u 中可先删去最多 $r/16$ 长度，使 $\mathcal E_u\le C b_r/r$。在余下各 u 上，设
\[
             G_r=\frac r{a^2\sqrt{b_r}},\qquad
             \upsilon_r=b_r^{1/8}.
\]
由 (38) 得
\[
       \beta'\{ e^2/H\le G_r,\ Z>\upsilon_r\}
                          \le C b_r^{1/4}=o(1).                   \tag{40}
\]
故如果 $e^2/H\le G_r$ 的保留子质量有固定正下界，定理 7、8 及 (35)(36) 全都成立于此支，(28) 的误差改成 $O(\upsilon_r)$。可用
\[
         S_1\ge \sqrt{T/G_r},\qquad
         \sqrt{T/G_r}\ge\exp(c'/a^2)
\]
代替 §7.1 的下界，因为 $b_r\ge r$、$G_r\le a^{-2}$。而且同一次访问内全段相对方向和平行架均有上述控制。相反，在余下分支可同时选到同批读数
\[
               e>G_r S,\qquad e>\sqrt{G_r T}.
\]
由于 $a\le Cr^2$，前式中 $r^3G_r\to\infty$。此支仍保留定理 7 及 (29)(30)。式 (39) 还同时细分每一个 G 子窗的真 Weyl 代价，特别在幂次低频时保留 (14) 的指数下界。若希望把 (40) 的阈值继续增大，可用任一 $G'_r$ 满足 $a^2 G'_r b_r/r\to0$，并取更慢趋零的 $\upsilon_r$。要使 $S_1$ 仍指数大，另查 $\log^+G'_r$ 与 $\log T$ 的关系即可。

## 10　真协变 Weyl 导数与偏离读数中心的一阶势

沿 (40) 的低比值链，取定理 8 的删量方式。若在任何保留指标子列上有固定 L 使
\[
     \frac{\rho^3}{a}\sup_{B_{C_0\rho}(q_*)\cap M}
             |\nabla\operatorname{Weyl}|\le L ,
                 \qquad \rho=d_j ,                               \tag{41}
\]
则下文 (45) 的一阶势在同一条真短段上须从 $o(1)$ 变到固定正量，且保持正量至少 $c_L\rho$ 的图时。这里是 Levi-Civita 协变导数的张量，模仍按原图坐标欧氏分量取。只用了真空内侧。

**证明。** 先用第 j 读数 $q_j$ 本身作中心，别于 (33) 中的 $q_*$。$\Pi$ 乘 j 的等权概率在这些四维事件上的推前记为 $\omega$，其三维竖标再推前受固定常数倍 $\beta$ 支配。因为 §8 的前半分位选择给每个 j 边缘至多 $8n$ 倍相应分位段的原测度，这些段在每个标号上不交。标号相同才需分位比较。因而
\[
 \int\left(\int |y-q|^{-3}d\omega(q)\right)^2 d^4y
              \le C\iint |q-q'|^{-2}d\omega(q)d\omega(q')
              \le C' .                                         \tag{42}
\]
首式是四维 Riesz 核的卷积，也可在 q、$q'$ 邻域和外环分解直接求积，次式由竖标距离不大于四维距离及 (1)。所用球都在趋薄的顶内领圈，故 $\|\Gamma\|_2=o(1)$ 于这些球的并。Cauchy、(42) 和 Markov 允许再舍去趋零的组及每组 $o(n)$ 个指标，使
\[
        \int_{B_{C_0\rho}(q_j)\cap M}
               \frac{|\Gamma(y)|}{|y-q_j|^3} d^4y=o(1).           \tag{43}
\]
这一步只要求中心处在真实读数上，无需把 (12) 的整条曲线推前后假定它有容量界。

设 (41) 成立，令 $W$ 为全下指标 Weyl，$A=a/\rho^2$。作为欧氏坐标数组置
\[
                         F=\frac W{\sqrt{A^2+|W|^2}} .
\]
因此在所用大球内
\[
             |F|\le1,\qquad
             |\partial F|\le C L/\rho+C|\Gamma| .                \tag{44}
\]
这是因为归一映射的导数至多 $C/(A+|W|)$，协变导数与普通导数之差至多 $C|\Gamma||W|$。按 (12)，该潮汐段中某点有 $|F|\ge c>0$。而且 (40) 知 $\int |\Gamma|dt=o(1)$，用 (44) 沿该段向两侧走小于 $c_L\rho$ 的图时，能保持 $|F|\ge c/2$。因短段总图时与 $\rho$ 可比，至少有 $c_L'\rho$ 长度可用。

每个有 $|F(q)|\ge c/2$ 的短段点 q 必须满足
\[
     \int_{B_{\rho}(q)\cap M}
                \frac{|\Gamma(y)|}{|y-q|^3}\,d^4y\ge c_L''>0 .     \tag{45}
\]
确实取 $0<s<1/4$ 足小、$s L\ll c$，在向过去的位移 $-s\rho\,\partial_t$ 附近取半径 $c' s\rho$ 的小球。整个径向锥都在物理内侧且在 (41) 大球内。若 (45) 失败，由 (44) 沿直线积分再作极坐标，$|F(q+b)-F(q)|$ 在小球中的平均至多 $C Ls$ 加 $C$ 倍 (45) 左边。这同样适用于半径缩半的小球，故在其中固定体积比例上 $|F|\ge c/4$。以小球的非负固定形状帽乘 F 测 W，帽在半球上等于一。式 (34) 仍给 $o_L(a\rho^2)$，因为仅多出 (44) 中的 $|\Gamma|$，与 $|\partial g|$ 配对后由 (31) 控制。另一方面 $W:F\ge A |F|^2$ 逐点成立，积分至少 $c_L A\rho^4$，矛盾。这给 (45)。同一证明结合 (43) 给 $|F(q_j)|=o(1)$。不能仅把 (43) 的中心平移就声称沿整段都成立。∎

## 11　交接

主读 (9)、(27)、(38)–(40)、(31)–(36)。独立的椭圆结论见引理 5 与 (20)，更强的临界势尾见 (21)。在 (40) 的低比值支，已取得同一角标上的几何分离多段，且量化了真实首达图上形变与四维潮汐积分都须在极小邻域中改变的条件。仍未证明从光滑初标得到同一尺度的真角开度，(43) 只在受测中心小，(45) 的沿线异常尚未排除。大比值分支尚有实际频率和联络增长代价。没有推出一般可测共同过去的全盘真图、一般首点的排除或原 X 泛型结论，也没有反泛型例。
