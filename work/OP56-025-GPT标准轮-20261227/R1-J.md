# OP56-025 第 1 轮 J 席 · 可见边界

准备 00:34:19–00:35:01 UTC，主攻从 2026-12-27 00:35:01 UTC 开始。上级已做本轮十分钟全局准备。实际模型回显未核实。审稿口径为通常数学研究论文标准，目标采用 R1-全局审视的全阶小 o 加权光滑拓扑 X 及剩余泛型。此为研究稿。

**阅读顺序。** 最短的独立结论从 §3.1、§5、§6 读起。另一条超多项式蓝移下的候选链见 §9、§4、§7、§8。仍未取得终局。

## 0. 起点与转向

旧稿代号指 Claude 项目 OP56-025-独立标准轮-20261226 目录。读《交接》《稿_总纲》§§1–3、5，P16，O15，K14稿 和指定旧稿摘录。考虑全部端上任意光滑真空数据。记首达前沿的生成向量为 k，沿初始面法向归一。旧《稿_总纲》引理 2.2 给正测度可见性时有前沿段仿射长度 O(y(T)/T)，其中 y(T) 是有界图卡内初始半径大于 T 的点可因果达到的体积，y(T)→0。旧稿定理 A 可支付短脉冲代价，因为只控制一阶量的逐尺度平方平均。

按 X，若控制 h 的 m 阶和 K 的 m−1 阶，厚度 d≤T 的单侧、定型、非平凡脉冲，其初始法向导数 L² 能量密度 e 至多
$$ e\lesssim \varepsilon^2 T^{-2\sigma-1}(d/T)^{2m-1}. $$
证明是法向积分 m−1 次，用内侧零支集。即使给整球面积 O(T²)，以旧引理 2.2 的保证放大 T/y(T) 计，所能保证的检测量上限也只有 $C\varepsilon^2 T^{2-2\sigma}(d/T)^{2m-1}/y(T)$。这是对该下界方法的限制，不能反用为实际输出上界。特别是取 d∼T 的低频整体脉冲仍值得考虑，普通短脉冲传播对它无效。任意大初值时尚未从可见性推出超多项式蓝移，也没有正下界保证低频真空波穿透外区。

第二思路专攻超多项式蓝移已有来源的情形。尝试只用前沿的 k 仿射标架和实际度量，不构造第二族零超曲面。若奏效，将避免 P16 的 B1、B2 一类条件。首先计算单张前沿上哪些量有精确闭合恒等式。


## 1. 用类空三面上的时空调和函数替代第二光学族

00:43 左右独立从形变公式导出，随即查到其正性部分属于 [Hirsch–Kazaras–Khuri, Proposition 3.2](https://arxiv.org/pdf/2002.01534#page=10) 的情形，相关双函数方案参见 [Hirsch](https://arxiv.org/abs/2210.12237)。下文使用标准结果，真正要试的是把它用于可见边界。

设 $H$ 是光滑类空三面，$T$ 为其未来单位法向，$K=g(\nabla T,\cdot)$ 为二基形。给定 $v\in C^2(H)$，在正则点令
$$
\lambda=|\nabla_H v|,\quad N=\nabla_H v/\lambda,\quad k=\lambda(T-N),\quad l=(T+N)/(2\lambda),\quad
\delta=(2\lambda^2)^{-1},\quad L=l-\delta k=N/\lambda .
$$
于是 $g(k,l)=-1$，$Lv=1$。切片 $S_v$ 的二基形为 $II=g(\nabla N,\cdot)$，令 $K_S=K|_{TS}$，$h=\operatorname{tr}II,\ q=\operatorname{tr}K_S$。写 $B=\lambda(K_S-II),\ C=(K_S+II)/(2\lambda)$，迹分别为 $p,t$，$a$ 由 $\nabla_A k=B_A{}^B e_B+a_A k$ 定义，$\omega=-g(\nabla_L k,l)$。直接得
$$
a=d_S\log\lambda-K_{N\cdot},\quad \omega=L\log\lambda-K_{NN}/\lambda.
$$

### 1.1 精确恒等式

在光滑闭截面上，真空给出
$$
\frac{d}{dv}\int_{S_v}\frac t\delta\,dA =
\int_{S_v}\left(\mathcal K-\frac{|C|^2}{\delta}
-|a+d_S\log\delta|^2+\frac{t}{\delta}(t-\omega-L\log\delta)\right)dA .\tag{1}
$$
这里 $\mathcal K$ 为二维高斯曲率。局部形式右边还要加 $-\operatorname{div}_S(a+\nabla_S\log\delta)$，左边是 $L$ 方向密度导数。证明可直接用三维约束推。令 $b=K_{N\cdot}|_{TS}$，$Q=q+h$。$N$ 的加速度为 $d_S\log\lambda$。Gauss 式、法向变化与动量约束分别给
$$
\begin{aligned}
Nh &=\mathcal K-\tfrac12(R_H+h^2+|II|^2)+\Delta_S\log\lambda-|d_S\log\lambda|^2,\\
Nq &= \operatorname{div}_S b+hK_{NN}-II:K_S-2b\cdot d_S\log\lambda .
\end{aligned}
$$
其中 $R_H=|K_S|^2-q^2+2|b|^2-2K_{NN}q$。用 $t/\delta=\lambda Q$ 和 $L dA=h\,dA/\lambda$ 得局部右边
$$
\mathcal K+\operatorname{div}_S(b+\nabla_S\log\lambda)
-\tfrac12 |K_S+II|^2-|b+d_S\log\lambda|^2
+Q(N\log\lambda+K_{NN}+Q/2).
$$
正即 (1)。平直入射圆锥、$r=v/2-u$、$H$ 为 $u=f(v),\ \delta=-f'$ 时也可直接验算。

若要求 $\omega=t-L\log\delta$，最后一项消失，恰为
$$
\Delta_H v+\nabla_H^2v(N,N)+\lambda(\operatorname{tr}_H K+K_{NN})=0 .
$$
给定光学 $v$，改以 $H$ 为未知，这个式子对类空图是椭圆的。在平直 $-2dv\,du+dx^2$ 上令 $H$ 为 $u=f(v,x)$，则 $\delta=-f_v-|d_xf|^2/2>0$，方程为
$$
(\partial_v+\nabla f\cdot\nabla_x)\log\delta=\Delta_x f,
\quad\text{即}\quad \partial_v(1/\delta)+\operatorname{div}_x(\nabla f/\delta)=0 .
$$
这是 $\int\log\delta$ 的 Euler–Lagrange 方程。缺点是预先给定的 $v$ 若有割迹，不能直接按光滑情形处理。

### 1.2 改用任意类空面

固定光滑紧 $H\simeq S^2\times[0,1]$，边界 $S_-,S_+$，解
$$
\Delta_H v+(\operatorname{tr}_H K)|\nabla_H v|=0,\qquad v|_{S_-}=0,\quad v|_{S_+}=1 .
$$
取标准延拓法，线性有界漂移的最大原理给 $0\le v\le1$，$W^{2,p}$ 椭圆估计及插值吸收梯度后得一致 $C^{1,\alpha}$ 界，再用 Schauder、Leray–Schauder 即得 $C^{2,\alpha}$ 解。两解之差仍有有界漂移，唯一。Hopf 保证边界 $\lambda>0$。每正则内值的截面连通，因为每个次水平、超水平区域都须碰相应的连通边界，由最大原理两者各连通。若有两截面分支，闭曲线可各穿一次，与 $H^1(H;\mathbb Z_2)=0$ 矛盾。

设 $\mathfrak h=\nabla_H^2 v+\lambda K$，迹为零。此时 (1) 最后一项为 $-Q^2/2$。用上述 HKH 命题处理临界点并对正则截面用 Gauss–Bonnet，得到
$$
\frac12\int_H \frac{|\mathfrak h|^2}{\lambda}\,dV
\le 4\pi+\int_{S_-}\lambda(q+h)\,dA-\int_{S_+}\lambda(q+h)\,dA .\tag{2}
$$
左边在 $dA\,dv$ 中的密度为
$$
|C|^2/\delta+|a+d_S\log\delta|^2+Q^2/2.
$$
$H$ 若取极大面 $\operatorname{tr}K=0$，对 $-v$ 也成立，得到另一方向能量。这里不需第二光学族、不需 e4 测地线无透镜、不需前沿没有折痕。代价是水平面已经不一定是首达前沿，需要解决与两端的映射、局部化和低频信号保持。不能由 (2) 单独推断出入口面上剪切传到图卡。正测度的可见集尚未给整球圆柱。


## 2. 极大面族上的精确演化补充

00:46:50–。令 $H_\tau$ 为光滑极大面族，$\partial_\tau=nT$，$n>0$，$K$ 约定同上。真空给 $\Delta n=n|K|^2$，$\operatorname{div}K=0$。每叶解 $\Delta v=0$，记 $Z=\dot v+n\lambda$，$Y=\lambda(T+N)$，$E=\nabla_H^2v+\lambda K$，$F=E_{N\cdot}=d\lambda+K(\nabla v,\cdot)$。则
$$
\Delta Z=\operatorname{div}(nF)+dn\cdot F+n K:E,\qquad
(\nabla^g_{\partial_\tau}Y)^\top=dZ-nF .\tag{3}
$$
这里 $^\top$ 用叶上度量认作余向量。第一个等式是分布等式，第二个几乎处处成立。事实上 $\dot h=2nK$，$\partial_\tau dV=0$，所以 $\Delta\dot v=2\operatorname{div}(nK\nabla v)$。加上 $\Delta(n\lambda)$，余项 $\operatorname{div}(\lambda\,dn+nK\nabla v)$ 代入 $\Delta n=n|K|^2$ 后最高项恰消。第二个等式直接对 $Y$ 和叶上坐标基的内积微分。法向分量由 $Y$ 为零向量场（类光）确定，绝对值不超过切向范数。沿叶切向 $\nabla^g Y$ 的切向部分就是 $E$。

对零边值试验函数 $f$，乘 $nf^2$ 后积分给
$$
\int\bigl(|d(nf)|^2+n^2|K|^2 f^2\bigr)=\int n^2 |df|^2 .
$$
故 $\|nK f\|_2\le\|n\,df\|_2$，$\|dn\,f\|_2\le2\|n\,df\|_2$。设 $Z_b$ 是 $Z$ 边值的调和延拓，取 $f=Z-Z_b$，从 (3) 得
$$
\|d(Z-Z_b)\|_2\le 4\|n\|_\infty\|E\|_2.
$$
因此有从逐叶估计到时空估计的转换，无曲率上界。限制是 (2) 只给 $\int |E|^2/\lambda$，$\lambda$ 上界和 $Z_b$ 代价仍缺。临界点附近不能直接以 $1/\lambda$ 测试。此时想到 Witten 旋量可去标度，负责人告知 D 席已独立攻 Witten 方向，已传话。


## 3. 有边界的 Witten 旋量估计

00:47–。本节建议用于任意类空桥，不再要求极大。D 席先给无边界演化交换，以下按自己的符号补成有边界版本。背景是 Witten 的正质量恒等式和局部手征边界条件，参见 [Spinors on Initial Data Sets](https://epub.uni-regensburg.de/53013/3/Thesis.pdf)。未作新颖性认定。

令 $H$ 为紧连通光滑类空自旋三面，$N$ 现为 $\partial H$ 的外法向。$h$ 为向外平均曲率，$q=\operatorname{tr}_{\partial H} K$，$b=K_{N\cdot}|_{T\partial H}$。取手征二分量旋量，$\sigma_i$ 为 Hermitian Pauli 矩阵，$\{\sigma_i,\sigma_j\}=2\delta_{ij}$。取时空 Clifford 约定 $\{c(X),c(Y)\}=-2g(X,Y)$，$\sigma_i=-c(T)c(e_i)$，即
$$
D_i=\nabla_i^g=\nabla_i^H+\tfrac12 K_{ij}\sigma_j,\quad
L=\sum_i \sigma_i D_i,\quad P_\pm=(1\pm\sigma_N)/2 .
$$

### 3.1 任意内部类空桥的同一能量界

**命题。** 设 $d=h-q\ge0$ 全边界且某处严格。给任意光滑 $\varphi=P_+\varphi$，支集含于 $d>0$，方程
$$ L\psi=0,\qquad P_+\psi|_{\partial H}=\varphi $$
有唯一光滑解，且
$$
\int_H |D\psi|_T^2+\tfrac14\int_{\partial H}d |P_-\psi|^2
\le \int_{\partial H}
\left[-\frac{h+q}{2}|\varphi|^2+\frac4d|\mathcal B\varphi|^2\right],
\quad \mathcal B=-\sigma_N\sigma_A\nabla_A^{\partial H}+\tfrac12\sigma(b).\tag{4}
$$
在 $\varphi$ 支集外最后一项取零。范数采用由 $T$ 诱导的正定内积。

证明。真空约束给 $L^*L=D^*D$，分部积分得
$$
\int_H |D\psi|^2-|L\psi|^2
=\operatorname{Re}\int_{\partial H}
\langle\psi,(\mathcal B-\tfrac h2-\tfrac q2\sigma_N)\psi\rangle .
$$
事实上边界算子为 $D_N-\sigma_N L$，代入 $\nabla_A^H=\nabla_A^{\partial H}-\sigma_N\sigma(II_A)/2$ 即得。$\mathcal B$ 自伴且交换两个手征子丛。带入边值，用 $2ab\le d a^2/4+4b^2/d$ 得 (4)。$P_+$ 是椭圆局部边界条件，因非零切向频率的法方程衰减子空间是 $i\sigma_N\sigma(\xi/|\xi|)$ 的一个本征空间，而此矩阵与 $\sigma_N$ 反对易，投影到 $P_+$ 同构。齐次核由 (4) 满足 $D\psi=0$，并在严格处为零，故恒零。形式伴随是将 $K$ 换成 $-K$ 并取负，边界条件换 $P_-$，同一估计给零核。标准椭圆 Fredholm 理论给存在和光滑性。证毕。

于是若入口截面有 $-(h+q)\lesssim g^2,\ d\gtrsim1$，$\|\mathcal B\varphi\|_2\lesssim g\|\varphi\|_2$，则
$$\int_H|D\psi|_T^2\lesssim g^2\|\varphi\|_2^2.$$
对保持边界一阶数据的所有 $H$ 同时成立。只在支集外要求 $d\ge0$，正对应未来内向零扩张非正。特别允许无光学结构的内部，完全没有割迹、小分支或透镜次数。边界几何本身是实质限制。

### 3.2 时空估计

设 $H_\tau$ 法向速度 $V=nT$，逐叶如上，变形在边界邻域为零，$\varphi$ 固定。则
$$
\|D_V\psi\|_{L^2(H_\tau)}\le\|nD\psi\|_{L^2(H_\tau)} .\tag{5}
$$
证明。椭圆可逆性给光滑参数依赖。令 $\widetilde D=\nabla^H-K\sigma/2$，$Z=D_V\psi$。在 $\nabla_V e_i=n_i T$ 的标架下，$[V,e_i]=-nK_i{}^j e_j$，$\nabla_V\sigma_i=n_j\sigma_j\sigma_i-n_i$。用 $\sum_i \sigma_i R^{spin}(T,e_i)=0$（真空的 Clifford 收缩），
$$
LZ=n_iD_i\psi+nK_{ij}\sigma_iD_j\psi=-\widetilde D^*(nD\psi)
$$
最后用 $D^*D\psi=0$。若 Clifford 或演化符号反取，整体负号不影响估计。$P_+Z=0$。解 $L^*\chi=Z,\ P_-\chi=0$，对偶边界恒等式给 $\|\widetilde D\chi\|_2\le\|Z\|_2$。分部积分 $\langle Z,L^*\chi\rangle$，右边 $n$ 在边界附近为零，得 (5)。

### 3.3 待解决的传播

若能在两端之间扫成一族 $H_\tau$，且标架和体积可控，则 $\psi$ 给时空协变一阶量，(4)(5) 的常数不涉及内部曲率导数。令 $\epsilon$ 为复双线性不变辛形式，$u=\epsilon(\psi,D\psi)$。真空手征曲率为纯一侧自对偶，故在另一侧投影 $\pi$ 上有
$$
\pi(du)=\pi\epsilon(D\psi\wedge D\psi).\tag{6}
$$
这是展开外微分的恒等式。右边 $L^1$ 代价为二次。若有同一侧有界闭二形式作测试，则可直接用 Stokes 传递相应边界振幅。$\psi$ 的近似方向是横穿前沿的 $l$，从 $\bar\psi^2$ 构造的二形式在恰要测试的 $l$ 生成的入口拉回为零，不能直接用。需要共轭方向的测试。下面继续寻找构造。


## 4. 零剪切极限的补偿紧性

00:55–00:58 推出以下办法。目的是绕过 B1–B6，直接在四维区域取一阶弱极限。关键是 **来自两个相反方向的旋量联络系数不能在同一实相位上共同留下目标乘积的缺陷**。以下给出证明。适用范围仍有强假设，见 §4.5。未查到同一结论，独立推导，未他席复核。

### 4.1 陈述

固定四维坐标盒 $U$，$\tau$ 为第一坐标。$g_j$ 光滑真空 Lorentz 度量，$\tau$ 叶类空极大，$T_j$ 为未来单位法向。$o_j$ 为逐叶 Witten 旋量，$L_j o_j=0$。设

1. $g_j$ 在紧集上局部一致收敛到连续非退化 $g$，极限的 $\tau$ 叶仍严格类空。旋量按连续选取的适配正交标架表达，$o_j$ 在紧集上一致收敛且极限处处非零。这里只需要由下述二标架构成的焊接形式和 $|o_j|_{T_j}$ 一致收敛。
2. $e_j\downarrow0$，在每个紧子盒中 $\|D^j o_j\|_{L^2}\le C e_j$，$\|D^j T_j\|_{L^2}\le C$。此处 $D^j$ 是完整时空联络，正定范数取 $T_j$，等价于适配标架下欧氏范数。$T_j$ 的时间导数即由 lapse 对数的空间梯度给出。在 lapse 一致有正下界时，极大面的方程和局部截断已给这一项的 $L^2$ 界。

令 $\iota_j$ 为 $T_j$ 内积下垂直于 $o_j$ 且 $\epsilon(o_j,\iota_j)=1$ 的唯一旋量。以下随下标 $j$ 的量常略该标。写
$$
Do=a\,o+c\,\iota,\qquad D\iota=b\,o-a\,\iota,\qquad
\alpha=a/e_j,\quad \gamma=c/e_j,\quad \beta=b.
$$
三个一形式 $\alpha,\gamma,\beta$ 在 $L^2_{\rm loc}$ 有界。取弱收敛子列，极限加下标 $\infty$。

**命题 4.1。** 在分布意义下有
$$
\gamma_j\wedge\bar\beta_j\longrightarrow\gamma_\infty\wedge\bar\beta_\infty,\qquad
\gamma_j\wedge\beta_j\longrightarrow\gamma_\infty\wedge\beta_\infty.\tag{7}
$$
因而 $\gamma_\infty$ 的外导数只有未加撇旋量对应的手征分量。精确定义为，对任一加撇基二形式 $\bar\Sigma_\infty$，
$$
d(\gamma_\infty\wedge\bar\Sigma_\infty)+\gamma_\infty\wedge d\bar\Sigma_\infty=0.\tag{8}
$$
这里的 $\bar\Sigma$ 是用二标架的加撇旋量平方张成的三维手征基，不区分习惯中自对偶正负号的叫法。$d\bar\Sigma_\infty\in L^2_{\rm loc}$，(8) 有定义。无须 $\alpha,\gamma,\beta$ 的 $L^{2+\varepsilon}$ 界或平方等度可积。

### 4.2 乘子估计

极大面上 $L o=0$ 等同于内蕴 Dirac 方程。令 $u=|o|_T^2$。由 Lichnerowicz 公式和真空约束，
$$
\Delta_H u=2|\nabla^H o|^2+\tfrac12|K|^2u .
$$
在叶上小坐标球中对零边值 $f$，分别乘 $(u-\inf u) f^2$ 与 $f^2$，先得
$\int |du|^2 f^2\le 4(\operatorname{osc}u)^2\int|df|^2$，再得
$$
\int f^2\bigl(|\nabla^H o|^2+|K|^2\bigr)\le C\operatorname{osc}u\int |df|^2 .\tag{9}
$$
由二标架的代数定义，未归一的 $a,b,c$ 的空间分量同样适用。任一未归一联络一形式 $A\in\{a,b,c\}$ 或其共轭的空间系数可以与任一局部有界于 $L^2$ 的序列相乘，积在 $H^{-1}_{loc}$ 预紧。时间系数另作处理。

*精确版。* 若 $X\in\{\alpha,\gamma,\beta\}$，则 $A\wedge X$ 的空间系数都可按 (9) 处理。对于时间–空间系数中的 $A_\tau X_i$，当 $X=\beta$ 或 $A=a,c$ 时，分别用 $\beta_i$ 或 $e_j X_i$ 作乘子，再配有界的 $A_\tau$ 或 $A_\tau/e_j$。当 $A=b,\ X=\alpha,\gamma$ 时，尚须处理 $b_\tau X_i$，下一段补上。

极大叶的 lapse $n$ 局部一致有界且离零，$\Delta n=n |K|^2$。同上第一步给 $\int |dn|^2 f^2\le4(\operatorname{osc}n)^2\int|df|^2$。由 $\iota$ 的定义，$b_\tau$ 是 $a_\tau,c_\tau$ 及共轭与 $D_{\partial_\tau}T$ 的有界系数线性组合。后者只含 $K,d\log n$，有 (9) 的小乘子性。$a_\tau,c_\tau$ 配 $X_i$ 按上一段处理。因此这里所用的全部二次积均有小乘子界。上述结论同样允许乘任意一致有界标量系数。

说明预紧性。小盒半径 $r$ 上，任一此类积 $Q_j$ 的配对满足
$|\int fQ_j|\le \eta(r)\|df\|_2\|Z_j\|_{L^2(\operatorname{supp}f)}$，其中 $Z_j$ 有统一局部 $L^2$ 界，$\eta(r)\to0$。对 $r$ 网格有界重叠分片，得
$$ |\int fQ_j|\le C\eta(r)(\|df\|_2+r^{-1}\|f\|_2). $$
先固定小 $r$ 再用 Rellich，得到 $H^{-1}_{loc}$ 预紧。这也说明单纯 $L^1$ 不能直接替代 (9)。

### 4.3 主符号

标准旋量事实见 [旋量曲率分解，式 (2.21)](https://www.damtp.cam.ac.uk/user/md327/moritz_thesis.pdf#page=25)；本文直接用真空时 $F_{ABCD}=\Psi_{(ABCD)}$。$F_{AB}$ 是把时空自旋曲率用 $\epsilon$ 降指标得的二形式。即它只有未加撇的手征分量，将这一分量认作对称二旋量后，四个指标全对称。

把这些等式写成用基二形式 $\Sigma,\bar\Sigma$ 作楔积的等式。$d\Sigma,d\bar\Sigma$ 由一阶标架公式给出，只是 $a,b,c$ 或其共轭与基二形式的楔积，前者是未加撇联络，后者是加撇联络。于是对主部的一形式 $X$，可用 $d(X\wedge\Sigma)$ 替换 $dX\wedge\Sigma$，误差在 §4.2 允许的预紧类中。曲率本身除 $dA$ 外的乘积也都在该类中。特别，$F(o,o)$ 的主部为 $dc$，$F(o,\iota)$ 为 $-da$，$F(\iota,\iota)$ 为 $-db$，符号对结论无影响。

考虑冻结系数后实非零频率 $\xi$ 的主符号，振幅仍写 $\alpha,\beta,\gamma$，共轭变量按实系统复化。由**未归一的**全对称性，$a,c$ 是强零项，只剩
$$
\xi\wedge\beta\ \text{对应的未加撇二旋量必为}\ z\,o_A o_B .\tag{10}
$$
对 $\bar\beta$ 同理。由**归一后仅比较前两列**的对称性，$\xi\wedge\gamma,\xi\wedge\alpha$ 都是未加撇型，其二旋量 $G,A$ 满足
$$
G(\iota,\iota)=\pm A(o,\iota).\tag{11}
$$
还具备代数约束
$$
\sigma(\alpha_H)o+\sigma(\gamma_H)\iota=0 \tag{12}
$$
及共轭，这是逐叶 Witten 方程。空间指标用叶上度量升起。

有三种情况。

* $\xi$ 沿 $o\bar o$ 对应的类光余向量。对实类光 $\xi$，纯未加撇型的 $\xi\wedge w$ 所能取的二旋量只有 $z\,o_Ao_B$，且 $w$ 属于 $\xi,m$ 的复线性张成，$m=o\bar\iota$ 取度量对偶。这是因 $\xi\wedge(\xi\wedge w)=0$，自对偶性再给内乘零。故 (11) 强制 $\xi\wedge\gamma=0$。在 $\sigma(\xi_H)$ 对角的适配基下，$\sigma(m_H)o=0$（直接用 Pauli 矩阵），从 (12) 的 $\iota$ 分量得到 $\gamma=0$。
* $\xi$ 不沿该类光余向量且 $\xi_H\ne0$。由 (10)，$\beta,\bar\beta$ 均平行于 $\xi$。选第三空间方向为 $o\bar o$ 的空间方向。因 $\iota$ 是 $o$ 的单位法向共轭乘标量，$D_i\iota$ 除 $D_io$ 项之外由 $K_{ij}$ 线性决定。更明确地，$d_i\log u=2\operatorname{Re} a_i-K_{i3}$，而 $\langle o,\iota\rangle_T=0$ 求导给 $u b_i$ 等于 $K_{ij}\langle o,\sigma_j\iota\rangle_T$ 加 $O(c_i)$（内积第二变量线性）。后二 Pauli 分量及共轭对 $K_{i1},K_{i2}$ 可逆。所以三列 $K_{iA}$ 在符号上均与 $\xi_H$ 平行，第三列用了空间梯度旋度为零。$K$ 对称且无迹，迫使 $K=0$，故 $\beta=\bar\beta=0$。
* $\xi_H=0$。实时间频率非零且非类光，所有纯手征的 $\xi\wedge w$ 都为零。故 $\beta,\bar\beta,\gamma$ 都平行于 $\xi$，楔积仍为零。

### 4.4 取极限

为清楚起见说明符号判据的使用。把未知的实部虚部、$d_H\log u$、$K$ 合在一个有界 $L^2$ 向量中。上述约束均为 $\partial_\mu(A_j^\mu U_j)$ 预紧于 $H^{-1}_{loc}$ 或 $B_j U_j$ 预紧于 $L^2_{loc}$，系数局部一致收敛到连续系数。对任一在上述联合复符号核上消失的实二次型，其弱极限没有二次缺陷。证明是先减弱极限，乘小盒截断，再冻结系数。常系数在单位频球上由紧性有 $|Q(z,\bar z)|\le\varepsilon |z|^2+C_\varepsilon(|\xi_\mu A^\mu z|^2+|Bz|^2)$，对所有盒心可统一取常数。Plancherel、高低频分开，低频由弱零性趋零，高频用 $H^{-1}$ 预紧和 $L^2$ 预紧。冻结误差由系数振幅控制，平方分片求和后先令盒径小再令 $\varepsilon$ 小。各情形中消失的是两个子空间之一，或两个因子都平行频率，故 (7) 的各实虚分量适用此判据。

最后 $d\gamma_j\wedge\bar\Sigma_j$ 只剩 $O(e_j)$ 的 $L^1$ 项，而 $\gamma_j\wedge d\bar\Sigma_j$ 用 (7) 和 $a_j,c_j$ 强零取极限，即得 (8)。

### 4.5 这一步并非解题

没有从正测度可见性给出适合的极大面族、标架紧性、入口的非消失归一或 (4) 所需的其余边界。若标架仍然振荡、lapse 塌缩或旋量有零点，§4.2 不适用。结论是极限的**一阶**闭合方程，尚须在极限上提取低频信号。首达前沿上的折痕数量、对偶零测地线逐线能量与几何光学传播均未被假设，但新条件也很实质。


## 5. 主结果之一，独立于折痕结构的单前沿控制

构思 01:00–01:06 UTC。这里不需 §4 的极大面、一致连续性等条件。只用 §3.1。对单张前沿已有很大作用，下文不把它宣传为跨前沿传输了信号。

### 5.1 几何与结论

令 $S$ 为 MGHD 内光滑紧、双侧、无边、非因果相连的类空二面，位于某张 Cauchy 面上并分开内外两侧。可以有若干分量。指定未来内向零法 $k$，外向 $l$，$g(k,l)=-1$。用 $s$ 表示 $k$ 的仿射参数，$s=0$ 于 $S$。设
$$
\theta_k<0\quad\text{在 }S,\qquad
\theta_l=\operatorname{tr}_{S}\nabla l,\quad dA_s=J(s,x)dA_0,\quad J(0,x)=1.
$$
从 $S$ 向内的零法生成前沿，取每条线的首割前段 $0\le s<s_*(x)$，要求这些段在光滑点联合单射、非时序，任意因果相连两点只能在同一条生成元上。对光滑初始截面的首达边界，这是割前的通常性质。其余端的远处可由原 AF 初始面的大球截断；内侧紧时无需截断。先在时空定向情形陈述，非定向时可在定向二重覆叠的相应提升片上做，需要保留全部初始边界分量，再投回所用片。三维定向叶有自旋结构。

在 $S$ 上选取旋量二标架 $o,\iota$，其未来类光流分别为 $l,k$，沿 $k$ 平行运输。局部选取即可。固定归一后 $\epsilon(o,\iota)$ 是非零常数。切片 $S_s$ 的空间导数用其诱导度量取范数，写
$$
D_X o=A_X o+C_X\iota,\qquad D_X\iota=B_X o-A_X\iota,\qquad X\in TS_s.
$$
则 $|B|$ 与 $k$ 的零二基形范数相差通用因子，因为对 $\iota\bar\iota=k$ 求导后在 $k^\perp/\langle k\rangle$ 中正得 $B$。$A$ 是复数联络，实虚部分分别描述零标架的缩放与屏幕转动。$o$ 在 $s>0$ 上一般不再垂直于仿射切片，这一点要保留。

取初始投影数据 $\varphi=\phi o$，沿线令系数 $\phi(s,x)=\phi(0,x)$。在 $S$ 取标准 $T_0=(k+l)/\sqrt2$，$N_0=(l-k)/\sqrt2$ 的法标架，$\mathcal B_0$ 按 §3.1 定义，$K_{N_0A}=g(\nabla_A T_0,N_0)$。定义
$$
E_S(\phi)=\int_S\bigg[(-\theta_l)_+|\phi|^2+\frac{|\mathcal B_0(\phi o)|_{T_0}^2}{-\theta_k}\bigg]dA_0 .
$$

**命题 5.1。** 存在可测旋量系数 $q$，沿几乎每条线属于 $H^1_{\rm loc}$，满足
$$
\begin{aligned}
&\int_S (-\theta_k)|q(0,x)|^2\,dA_0\\
&\quad +\int_{S}\int_0^{s_*(x)}
\left(|\partial_s q|^2+|d_{S_s}\phi+A\phi+Bq|^2\right)J\,ds\,dA_0
\le C E_S(\phi) .\tag{9a}
\end{aligned}
$$
$C$ 是通用常数。可以在一开始就将 $q$ 解释为带相反相位的系数，故无需平凡化整个球面。本文只证明并使用严格 $\theta_k<0$ 的版本。

### 5.2 近零类空图

先固定 $S$ 上正光滑 $f$，使 $0\le s\le f(x)$ 的紧段严格位于割前。用零超曲面的小光滑变动给此紧段邻域上的光学函数 $r$，沿前沿 $r=0$，$k=-\nabla r$；取仿射坐标 $s$ 和随线不变的 $x$，可使 $\partial_r=l$ 于 $S$。做法是从 $S$ 沿 $l$ 发出短零超曲面，叶参数 $r$ 初始导数为一，各叶取共轭内向零法指数映射，紧段无共轭点且单射，缩小邻域即可。于是
$$
g=-2dr(ds+\Phi dr)+\gamma_{AB}(dx^A-\beta^A dr)(dx^B-\beta^B dr),
\quad \Phi|_{S}=\beta|_{S}=0.
$$
取 $H_\varepsilon^0$ 为 $r=-\varepsilon s$，$0\le s\le f(x)$。它的定义函数微分平方 $-2\varepsilon+O(\varepsilon^2)$，故光滑类空。对充分小 $\varepsilon$ 它也是全局 acausal。若否，取因果连接曲线列，由整体双曲性和紧端点得极限因果段。其端点若不同，只能同属一个割前生成段，且整个极限曲线在所取管邻域中。端点相同时由强因果性也如此。于是序列最终在管内，与 $r+\varepsilon s$ 在管内严格时间矛盾。

选择原初始面足够远的 AF 端大球邻域，与前述紧集互不因果相连，这由整体双曲性和 Cauchy 性给出。在 $S$ 内侧保留必要大球作第二边界。由 [Bernal–Sánchez，紧 acausal 类空带边流形延拓定理](https://arxiv.org/abs/gr-qc/0512095)，$H_\varepsilon^0$ 与大球的窄闭环带同在一张光滑类空 Cauchy 面上。沿固定完整类时场在原初始面投影可见，在 $S$ 内侧取大球截断得到紧三面 $H_\varepsilon$。各远球的 $h-q>0$ 来自经典 AF 衰减，给齐次 $P_+$ 边值。若内侧有不连通分量，逐个处理。

在 $S$，外法向指向减小 $s$，有
$$
T_\varepsilon=\frac{k+\varepsilon l}{\sqrt{2\varepsilon}},\quad
N_\varepsilon=\frac{-k+\varepsilon l}{\sqrt{2\varepsilon}},\quad
h+q_H=\sqrt{2\varepsilon}\,\theta_l,\quad
h-q_H=-\sqrt{2/\varepsilon}\,\theta_k.
$$
$q_H=\operatorname{tr}_S K$，与 (9a) 的 $q$ 无关。$P_+$ 直线为 $o$，$P_-$ 为 $\iota$。$|o|_{T_\varepsilon}^2=(2\varepsilon)^{-1/2}$，$|\iota|_{T_\varepsilon}^2=(\varepsilon/2)^{1/2}$。法标架相对 $T_0,N_0$ 只差常数快度，所以 $b$ 不变，边界 Dirac 项的平方范数按 $\varepsilon^{-1/2}$ 放大。由 (4) 得
$$
\int_{H_\varepsilon}|D\psi_\varepsilon|_{T_\varepsilon}^2+
\int_S(-\theta_k)|q_\varepsilon(0)|^2\le C E_S(\phi),
$$
其中 $P_-\psi_\varepsilon|_S=q_\varepsilon(0)\iota$。此处不需要把曲率或导数界延到所有 $\varepsilon$ 以外的区域。

### 5.3 取极限与穷尽

在固定管中从 $s=0$ 各叶上的光滑初始适配标架沿 $k=\partial_s$ 平行延长二标架。令 $\psi_\varepsilon=p_\varepsilon o+q_\varepsilon\iota$。图上沿 $s$ 的切向量投到垂直于截面的方向，得
$X_\varepsilon=(1-\varepsilon\Phi)k-\varepsilon l_s$，其中 $l_s$ 是光滑叶上与 $k$ 配对为 $-1$ 的外向零法。其平方为 $2\varepsilon+O(\varepsilon^2)$，体积密度为 $\sqrt{2\varepsilon}(J+O(\varepsilon))$。$k$ 仍是管内的 $\partial_s$。从平行 $o$ 换到叶适配的 $o_s$ 只差加上光滑有界倍数的 $\iota$，不改变 $p$ 分量。以 $[\,]_p,[\,]_q$ 记两个系数，有
$$
\int\left(
\varepsilon^{-1}|[D_{X_\varepsilon}\psi_\varepsilon]_p|^2
+|[D_{X_\varepsilon}\psi_\varepsilon]_q|^2
+|[D_{S_s}\psi_\varepsilon]_p|^2
+\varepsilon |[D_{S_s}\psi_\varepsilon]_q|^2
\right)J\,ds\,dA_0\le C E_S(\phi).
$$
作此估计时固定紧段上的有界倍数乘 $\sqrt\varepsilon$ 可吸收，故最终常数通用。$X_\varepsilon$ 换为图上沿固定 $x$ 的 $s$ 导数，只差 $O(\varepsilon)$ 倍截面导数。因而 $p$ 分量的该方向协变导数为 $O(\sqrt\varepsilon)$，$q$ 分量为 $O(1)$。标架沿原 $k$ 平行，图上该方向的联络系数 $O(\varepsilon)$。固定段上 $J>0$，常微分 Gronwall 给 $p_\varepsilon,q_\varepsilon$ 在 $L^2$ 有界。故 $p_\varepsilon\to\phi$ 强，$q_\varepsilon$ 及其 $s$ 导数弱收敛，初值迹也弱收敛。截面项按分布辨认，弱下半连续给固定段上的 (9a)。

割前域开且沿线为初区间，$s_*$ 下半连续。取递增光滑正下近似穷尽，逐紧段对角弱收敛即得 (9a)。这是对单射部分上的体积分，不以割迹零测为由删除任何曲面分部积分项。完全不需要割迹为有限片或估计其面积。

### 5.4 直接推论

取一批线，每条线目标长度 $L(x)\le C_0$，有额外仿射余长 $\ell>0$，目标处 $J\ge j>0$，初始 $-\theta_k\ge d_0>0$。沿线 $J$ 不增，Raychaudhuri 给
$\int_0^{L(x)} |B|^2 ds\le C/\ell$，因为若端点处负扩张绝对值超过 $2/\ell$ 将在余长内共轭。故
$$
\int \sup_{0\le s\le L(x)} |q|^2dA_0 \le C(d_0^{-1}+C_0/j) E_S,\qquad
\iint|d_{S_s}\phi+A\phi|^2\,dA_s ds\le C_{d_0,C_0,j,\ell} E_S .\tag{10a}
$$
只要初始平行标架的相位截断可取 $\phi=1$ 于所选线，后式直接控制 $A$。这给出经过折痕繁多区域的存活线上的标架小量。其强处是任意起伏的穿过区域都无需另选光学族；弱处是没有估计所有因子和射线间的空间导数。若入口 $-\theta_k$ 随 $T$ 趋零，$E_S$ 的分母可能使本估计无效。不能在未核实这一下界时套到 H15。



## 6. 直接适用于经典 X 的无穷远入射估计

01:08–01:11。§5 的一个加强可无外区假设地用于所有大坐标球。若初始面是多端，截取每个端的大球，$\varphi$ 在不考察的端取零。以下 $R$ 为所考察端的大半径，$k=n_\Sigma-\nu$ 在球上初始归一，$\nu$ 为外法，$l=(n_\Sigma+\nu)/2$。令 $r_J=R\sqrt J$ 为每条射线的面积半径，不假定有球对称。$\omega$ 为初始角标，$d\Omega$ 为标准角面积元。

### 6.1 有限预算

固定在此 AF 端按渐近笛卡尔正交标架取常分量的任一单位旋量 $\Psi$，光滑截断至端内，在其余端为零。取 $\phi o=P_+\Psi$，记 $Q_0\iota=P_-\Psi$。则 (9a) 中初值项可改成
$$
\int_{S_R}(-\theta_k)|q(0)-Q_0|^2\,dA_0,
$$
右边改成与 $R$ 无关的常数 $C_D$。此时不对 $-\theta_l$ 取正部，初始球面本身的两项须相消。

证明。在 §3 的边界恒等式中精确完成平方，即
$$
\int_H|D\psi|^2+\frac12\int_{\partial H}d\,|P_-\psi-2\mathcal B\varphi/d|^2
=\int_{\partial H}(-\tfrac12(h+q_H)|\varphi|^2+2|\mathcal B\varphi|^2/d).\tag{12a}
$$
右端在常数快度变化下不变。具体说，$\varphi$ 作为几何旋量不变，$h+q_H$ 按外零法的缩放倍数变，$d$ 按倒数变；$\mathcal B\varphi$ 作为 $P_-$ 几何旋量按此倒数变（其正定范数则按倒数平方根变），故中心 $2\mathcal B\varphi/d$ 不变。可先在 $\Sigma$ 上估计。由 $D_N-\sigma_N L=\mathcal B-h/2-q_H\sigma_N/2$ 可得
$$
\mathcal B\varphi-\tfrac12 d\,P_-\Psi=P_-(D_N-\sigma_N L)\Psi=O(R^{-1-\sigma}).
$$
$d=2/R+o(R^{-1})$，故中心与 $P_-\Psi$ 的平方代价为 $O(R^{1-2\sigma})=o(1)$。把 $\Psi$ 自身代入初始面 Witten 恒等式，不要求它解方程，知 (12a) 右边等于此平方代价加
$\int_{\Sigma_{\le R}}(|D\Psi|^2-|L\Psi|^2)$。后者一致有界，因为 $\int^\infty r^{-2\sigma}\,dr<\infty$。经 §5 的同一极限即得所述估计。取一对线性无关的常旋量时预算可同时取定。

### 6.2 沿大面积部分的平行近似

对 $1\le R_0\le R$，有
$$
\int_{\mathbb S^2}\sup_{\substack{s<s_*(\omega)\\r_J(s,\omega)\ge R_0}}
|q(s,\omega)-Q_0(\omega)|^2\,d\Omega\le C_D/R_0.\tag{13}
$$
证明。初值项给 $O(1/R)$。Raychaudhuri 给 $r_J''\le0$，且 $r_J'(0)=-1+o(1)$，故在 $r_J\ge R_0$ 段上 $\int J^{-1}\,ds\le2R^2/R_0$。用 Cauchy–Schwarz 配 (9a) 的导数项及 $dA_0\simeq R^2 d\Omega$ 得 (13)。特别是对大多数初始角标，在面积半径仍大时，这两枚辅助旋量组成近似平行的二标架。这里的“近似”是系数的一致接近加 (9a) 的投影导数控制，没有控制另一手征的横向导数。

此结论不需要先证明外区趋于 Kerr。限制是坏角标比例 $O(1/R_0)$ 仍可能涵盖全部射入某个可见图卡的初始角标；到 $r_J=O(1)$ 时也没有小量保证。因此 (13) 本身不能把远处的微弱波放大到目标阈值。


## 7. 极限若为 Rosen 平面波，剪切零模可精确传播

01:10:43 起推算，下一次系统时钟回显已到 01:26:17 UTC。其间无主动等待，收到上级一条消息使待发的时钟查询中断，原因未核实。

假定 §4 的极限在固定 $s,V$ 区间和全横向平面上有 Rosen 坐标
$$
g=-2\,ds\,dV+\gamma_{AB}(s)\,dx^A dx^B,\qquad c I\le\gamma\le C I,
$$
先取光滑 $\gamma$。$o$ 方向为 $\partial_V$。令 $m$ 为沿 $s$ 平行的复零屏幕余标架，$m\cdot\bar m=2$，取手征使未加撇二形式由 $ds\wedge m,dV\wedge\bar m$ 和一条纵向组合张成。记 §4 的 $\gamma_\infty$ 一形式为 $u$，避免与屏幕度量混淆。假设在每个紧 $s,V$ 子区间上
$$
\int_{|x|\le R}|u|^2\,dx\,ds\,dV\le C R^2\quad (R\ge1).
$$
对非负光滑紧支权 $\rho$，$\int\rho=1$，取 $R^{-2}\rho(x/R)$ 加权平均屏幕分量，子列弱极限为 $U(s,V)$。

**命题 7.1。** 分布
$$
\bigl(\det\gamma(s)\bigr)^{1/4}m^\sharp\mathbin{\lrcorner}\partial_V U(s,V)
$$
与 $s$ 无关。

证明。由 (8) 得 $(du)_{s\,m^\sharp}=0$，$(du)_{V\,\bar m^\sharp}=0$。空间导数落到截断后为 $O(R^{-1})$，故
$m^\sharp\lrcorner\partial_s U=0$，$\bar m^\sharp\lrcorner\partial_V U=0$。于是 $\partial_V U=Z\,\bar m$，再得 $m^\sharp\lrcorner\partial_s(Z\bar m)=0$。平行性给 $\partial_s\bar m=(\gamma'\gamma^{-1}/2)\bar m$，从而
$$
\partial_s Z+\tfrac14\operatorname{tr}(\gamma^{-1}\gamma')Z=0 .
$$
证毕。等价地，对任何 $\psi\in C^\infty_c$，用 $\psi'(V)$ 测出的归一零模沿 $s$ 保持。故只需入口出现一个非恒定的该分量而图卡中在某个开条带上为零，就矛盾。此结论毋须横向剪切逐线控制，且不需知道屏幕面积对 $s$ 的点态导数界。

没有证明 (i) 由可见性得到 §4 的好坐标；(ii) 极限是上述平面波而非具有横向势的更一般平行零场时空；(iii) 原入口标架与试验旋量在此极限中的零模相认及图卡中该零模为零。三点均属实质性问题。平行零场与一般 pp-wave 的关系可参照 [Hirsch–Zhang](https://arxiv.org/abs/2403.15984)，该文的全局渐近平坦零质量假设在这里并不具备。


### 7.2 从一个共同流坐标系得到 Rosen 极限

这个补充不假定原坐标是光学坐标。设有 $0<V\le V_0$ 上的共同坐标 $(s,V,x)$，$x$ 为二维，某个类光场 $Y=\partial_V$，记
$$
g_{sV}=a,\quad g_{AB}=\gamma_{AB},\quad g_{sA}=b_A,\quad g_{ss}=c,\quad g_{VA}=d_A,\quad g_{VV}=0.
$$
取 $\delta_j=2^{-j}V_0,\ \rho\in[1/2,1]$，在 $V=\delta_j\rho$ 上令
$$
H_j=(a,\gamma,b/\sqrt{\delta_j},c/\delta_j,\sqrt{\delta_j}d).
$$
若在每个紧子柱（$s,x$）有
$$
\sup_j\|H_j\|_{L^2(ds\,dx\,d\rho)}<\infty,\qquad
\sum_j\|\partial_\rho H_j\|_{L^2(ds\,dx\,d\rho)}<\infty,\tag{14}
$$
则对几乎每个 $x_0$，所有抛物重标度
$$
\delta_j^{-1}(s,\rho,z\mapsto s,\delta_j\rho,x_0+\sqrt{\delta_j}z)^*g
$$
在紧集 $L^2$ 中趋于 $2a_*(s,x_0)\,ds\,d\rho+\gamma_*(s,x_0)\,dz^2$，$\rho$ 可取任意正紧区间。如果另有局部一致收敛、非退化以及 $\gamma_*$ 一致正定，改标 $s$ 即为 §7 的 Rosen 形式。它可以仅有 $s$ 方向上的 $H^1$，§7.1 的推导仍成立，用一维 $H^1$ 平行标架、先对 $V$ 作光滑化即可。

证明。记 $\eta_j(x)=\|\partial_\rho H_j\|_{L^2_{s,\rho}}$，则 $\sum\|\eta_j\|_{L^2_x}<\infty$。每分量在 $\rho$ 两端间的 $L^2_s$ 变化不超过 $\eta_j(x)$。取上端值 $h_j(x)$，按 $s$ 的 $L^2$ 值函数理解。前两组分量满足 $\|h_{j+1}-h_j\|\le C\eta_j$，故收敛。第三、四组满足 $h_{j+1}=2^\alpha(h_j+e_j)$，$\alpha=1/2,1$，$\|e_j(x)\|\le C\eta_j(x)$。$L^2$ 有界使 $2^{-\alpha N} h_{j+N}\to0$，反向迭代即得 $\|h_j(x)\|\le C\sum_{l\ge j}2^{-\alpha(l-j)}\eta_l(x)$。末组递推乘 $2^{-1/2}$，正向迭代同样趋零。误差从 $h_j$ 到整个 $\rho$ 区间只加 $\eta_j$。

令 $\mathcal M$ 为 $x$ 的 Hardy–Littlewood 极大算子。$\|(\mathcal M\eta_j^2)^{1/2}\|_{2,\infty}\le C\|\eta_j\|_2$，用 $L^{2,\infty}$ 的等价范数 $\sup_E|E|^{-1/2}\int_E |f|$ 得 $\sum_j(\mathcal M\eta_j^2)^{1/2}<\infty$ 几乎处处。故上面的尾估计在以该 $x_0$ 为中心的任意小球上取平方平均都趋于零。余下 $a_*,\gamma_*$ 用 $L^2_s$ 值 Lebesgue 微分定理。把正紧 $\rho$ 区间分成有限个相邻尺度即得全结论。

(14) 右项只用到 $\mathcal L_Yg$，若 $Y=o\bar o$ 则可望从 (4)(5) 在所有相邻窗上的可和版本取得。关键仍是同一个 $Y$ 能扫过所需区域且坐标不退化。分别在每层选最佳标架并不能得到 (14)。


### 7.3 §4 对非极大叶的扩展

极大性可替换为两条局部条件：

* 平均曲率 $\tau_H=\operatorname{tr}K$ 在 $L^2$ 中预紧，且一致 $L^\infty$ 有界。
* $|d_H\log n|$ 有 §4.2 的小乘子性。例如其 $L^\infty$ 一致有界即够。

事实上令 $J_i=\langle o,\sigma_i o\rangle$，则 $\operatorname{div}J=-\tau_H u$。由 $\sigma\nabla^H o=-\tau_H o/2$、Lichnerowicz 公式及约束得
$$
\Delta u=2|\nabla^H o|^2+\tfrac12|K|^2u-J\cdot d\tau_H
=2|\nabla^H o|^2+\tfrac12|K|^2u-\operatorname{div}(\tau_H J)-\tau_H^2u .
$$
仍以 $(u-\inf u)f^2$ 测试，记 $D=\|df\|_2$，$P=\|f\,du\|_2$，$\epsilon=\operatorname{osc}u$。分部积分给
$P^2\le C\epsilon DP+C\|f\|_2P+C\epsilon \|f\|_2D+C\epsilon\|f\|_2^2$。
由小球 Poincaré 得 $P\le C(\epsilon+r)D$。再用 $f^2$ 测试，得 (9) 右边改为 $C(\epsilon+r)D^2$。式 (9) 之外，原来用极大性的仅是符号里的 $\mathrm{tr} K=0$ 和 lapse 乘子性，分别由两条条件替代。因而无需所有叶恰好极大。


## 8. 两端的旋量识别

### 8.1 弱图卡中的一个检测引理

这里不假定图卡的全部重标联络趋零。令 $\delta_j\downarrow0$，$\sqrt{\delta_j}=o(e_j)$。把 $g_j$ 等距放在弱延拓图卡的 $\delta_j^{-1}\tilde g$ 中，等距映射记 $P_j$。按图卡中相对 $\tilde g$ 有界的正交标架（再乘 $\sqrt{\delta_j}$）取旋量分量，称此正定范数为图卡范数。在固定紧子盒，假定：

* $|(P_j)_*\partial_\rho|+|(P_j)_*\partial_{z^A}|\le C\sqrt{\delta_j}$，此处为原图卡坐标长度。相应两类方向的图卡旋量联络矩阵 $\Gamma'_a$ 满足 $\|\Gamma'_a\|_2\le C$。一个充分条件是 $\delta_j\int |\partial\tilde g|^2\circ P_j\le C$，因连续非退化保证定域 Gram–Schmidt 标架导数受一阶导数控制。
* $|o_j|_{\rm chart}\le C\delta_j^{1/4}$，$|\iota_j|_{\rm chart}\le C\delta_j^{-1/4}$。$\delta_j^{1/4}\iota_j$ 的方向趋向一条可测复直线，按测度即可。严格说所需仅为存在单位秩正交投影 $P$ 使 $(1-P)\delta_j^{1/4}\iota_j\to0$ 于 $L^2$。
* §4 的 $a_j,c_j$ 在这些方向上为 $O(e_j)$ 于 $L^2$。

则对 $\rho,z$ 方向，$\gamma_j=c_j/e_j\to0$ 于分布。故在整个终端开条带满足这些条件时，§7 的零模在那里为零。

证明。把 $o$ 看作图卡中的二分量列，设 $w=\delta_j^{1/4}$，$F=P$ 为秩一投影。在任一所述方向 $X$，$Xo=a_Xo+c_X\iota-\Gamma'_X o$。于是
$$
\|Xo\|_2\le C(e_j/w+w),\qquad
\|(1-F)Xo\|_1\le o(e_j/w)+O(w).
$$
因 $F$ 秩一，$\epsilon(Fo,F Xo)=0$，同理对 $1-F$。故 $\epsilon(o,Xo)$ 除总 $o(e_j)$ 的 $L^1$ 误差外只剩 $\epsilon((1-F)o, Xo)$。以光滑矩阵 $F_\eta$ 在 $L^2$ 中逼近 $F$，代换误差 $O(\eta(e_j+w^2))$。直接用分部或以下恒等式
$$
X\epsilon((1-F_\eta)o,o)
=2\epsilon((1-F_\eta)o,Xo)
-\operatorname{tr}(1-F_\eta)\epsilon(o,Xo)
-\epsilon((XF_\eta)o,o)
$$
把唯一未控的分量搬到另一侧；$\operatorname{tr}F_\eta$ 可取恒为 1。分布导数项与光滑系数项代价 $O_\eta(w^2)$。故 $\epsilon(o,Xo)/e_j$ 弱零。补回 $\epsilon(o,\Gamma'_X o)$ 为 $O(w^2)$。证毕。

仿射型图卡缩放 $P_j(s,\rho,z)=(s,\delta_j\rho,x_0+\sqrt{\delta_j}z)$ 的联络条件在几乎每个 $x_0$ 都容易核对。对 $F(x)=\int |\partial\tilde g|^2(s,V,x)\,ds\,dV$ 用二维极大函数，即得 $\delta_j \int |\partial\tilde g|^2\circ P_j\le C\mathcal M F(x_0)$。难点是得到同一坐标下的缩放、快度和方向条件，不能由 $\Gamma\in L^2$ 单独推出。

### 8.2 入口零模

在已知入口条带，若几何旋量二标架为 $o_0,\iota_0$，$o=p o_0+q\iota_0$，直接有
$$
\epsilon(o,Do)=p^2 c_0+p\,dq-q\,dp-2pq\,a_0-q^2 b_0 .
$$
举一个足用的识别条件。固定 $\rho$ 紧区间，假设在任意固定半径 $R$ 的屏幕圆盘和入口开条带上 $p-1,q$ 及其屏幕导数的平方平均平方根为 $O(e_j)$，常数与 $R$ 无关，$a_{0,A}=o(1)$、$b_{0,A}=O(1)$、$c_{0,A}=O(e_j)$ 一致成立。则归一后屏幕平均与 $c_{0,A}/e_j$ 相同，先 $j\to\infty$ 后 $R\to\infty$。这是因为 $dq/e_j$ 对截断分部代价 $O(1/R)$，其余差项用 Cauchy–Schwarz 为 $o(1)$。这里 $o_0$ 指向外零法时 $c_{0,A}$ 的相应屏幕复收缩就是剪切乘固定非零因子。边界条件 $P_+\psi=\varphi$ 只给出单个截面上的投影数据，在开条带上还需另行证明这些估计。


### 8.3 检测加强，方向条件和 $\iota$ 上界都可去掉

§8.1 进一步简化。凡有 $|o_j|_{\rm chart}\le C\delta_j^{1/4}$ 且 $a_j,b_j,\Gamma'_X$ 在相应方向一致 $L^1$ 有界，直接取 $F_j$ 为图卡内积下投影到 $\iota_j$ 的矩阵。因为 $\epsilon(o_j,\iota_j)=1$，有 $|\iota_j|\ge 1/(Cw)$；
$$
|XF_j|\le C\frac{|(1-F_j)X\iota_j|}{|\iota_j|}
\le C\left(w^2 |b_{j,X}|+|\Gamma'_X|\right),\qquad
|(1-F_j)Xo_j|\le Cw(|a_{j,X}|+|\Gamma'_X|).
$$
故 §8.1 的分部恒等式可直接用 $F_j$，每个误差在分布中均 $O(w^2)$。更一般地，不要求 $|o_j|$ 一致，只要
$$
\int\left[|o_j|_{\rm chart}^2(1+|a_{j,X}|+|\Gamma'_X|)
+|o_j|_{\rm chart}^4|b_{j,X}|\right]=o(e_j) \tag{15}
$$
即可。由此可见图卡检测只需压低一个投影方向的旋量振幅。该式不靠坐标导数在全方向的小量，也不靠标架相位收敛。还缺的是由可见性结合 Witten 输入推出 (15)。


### 8.4 检测再加强，只排除曲率时可容许较大倾斜

零模用的是 $\partial_\rho U$，所以终端只需 $d_{\rho,z}\gamma_\infty=0$，不必 $\gamma_\infty=0$。把 $o$ 在图卡正定内积下向 $\iota$ 正交投影，令 $r=\langle\iota,o\rangle/|\iota|^2,\ o'=o-r\iota$。则
$$
a'=a-rb,\quad b'=b,\quad c'=c-dr+2ra-r^2b,\qquad
|o'|_{\rm chart}=|\iota|_{\rm chart}^{-1}.
$$
公式系数用 $\epsilon(o,\iota)=1$。若对 $X=\partial_\rho,\partial_{z^A}$ 有
$$
\int\!\left[
|\iota|^{-2}(1+|a_X-r b_X|+|\Gamma'_X|)
+|\iota|^{-4}|b_X|+|ra_X|+|r|^2|b_X|\right]=o(e_j),\tag{16}
$$
则 §8.3 对 $o'$ 给 $c'_X/e_j\rightharpoonup0$，而 $dr/e_j$ 的外导数恰为零，故所需终端结论成立。特别地，若 $|\iota|_{\rm chart}\gtrsim\delta_j^{-1/4}$，$\sqrt{\delta_j}=o(e_j)$，$\Gamma'_X$ 仅在 $L^1$ 有界，$b_X,a_X/e_j$ 在 $L^2$ 有界，则只需局部 $\|r\|_4=o(\sqrt{e_j})$。这允许 $|o|_{\rm chart}$ 本身极大。注意 $dr/e_j$ 无须有界，没有把未受控的势作为试验函数。

若独立几何估计给 $\|r_j\|_4\lesssim\sum_{k\ge j}e_k$，且该尾和为 $o(1/j)$，则至少沿某子列有上述小量。事实上若所有充分大 $j$ 都有 $e_j\le C P_j^2$，其中 $P_j=\sum_{k\ge j}e_k>0$，则 $P_{j+1}\ge P_j/2$，故 $1/P_{j+1}-1/P_j\le2C$，与 $P_j=o(1/j)$ 矛盾。这一子列未必与指定入口窗相交，仍不能直接接到 H15。


### 8.5 关键改进，只需依测度小。共同流坐标下自动有递推

01:30:53 以后。设 $\|\Gamma'_X\|_1+\|b_X\|_2+\|a_X/e_j\|_2+\|c_X/e_j\|_2\le C$，$|\iota_j|_{\rm chart}\ge c\delta_j^{-1/4}$。这里可用有界体积子盒。则
$$
|c'_X|\le C|\iota_j|^{-2}\big(|\Gamma'_X|+|b_X|\,|\iota_j|^{-2}\big).\tag{17}
$$
事实上 $o'$ 正交于 $\iota$，所以 $|c'_X|$ 只测 $Xo'$ 沿 $\iota$ 的分量加联络。该分量由正交投影 $F$ 的导数确定，而 $|(1-F)X\iota|\le |b_X|\,|o'|+|\Gamma'_X|\,|\iota|$。这比 §8.3 在该规范下的分部结论更强。

若 $r_j/\sqrt{e_j}\to0$ 于测度，取 $M_j=o(\sqrt{e_j})$ 使 $\{|r_j|\ge M_j\}$ 测度趋零。取复平面上的光滑截断 $F_M$ 于半径 $M$ 内恒等，半径 $2M$ 外为零，实微分一致有界。记 $D F_M$ 是实微分，则
$$
c-d(F_M(r))=(1-D F_M)c+D F_M(c'-2ra+r^2b).
$$
第一项在 $L^1$ 为 $o(e_j)$，第二项至多 $C(\sqrt{\delta_j}+M_j e_j+M_j^2)=o(e_j)$。故 $d_{\rho,z}\gamma_\infty=0$。特别不必排除极小集上任意大的倾斜。

**共同流中的递推命题。** 按 §7.2 取共同流 $Y=\partial_V$。以 $w=(s,x)$ 为横向参数，取任一有限测度参数块，归一为概率空间。假设整个尾段留在同一有界边界图卡中。二标架由同一物理二标架按
$$
o_j=\delta_j^{1/4}o_{\rm phys},\qquad
\iota_j=\delta_j^{-1/4}\iota_{\rm phys},\qquad
Y=o_{\rm phys}\bar o_{\rm phys}
$$
归一；等式为几何旋量在同一图卡平凡化下的分量，度量乘 $\delta_j^{-1}$ 后与 $o_j$ 对应的流为 $\partial_\rho=\delta_j Y$。假设上段的界在 $X=\partial_\rho$ 下对 $dw\,d\rho$ 一致，且 $\sum_j e_j^2<\infty$。若沿某些 $j$ 有
$$
e_j\to0,\qquad \sum_{k=1}^j 2^{-(j-k)}e_k^2\le C e_j^2,\qquad 2^{-j}\le C e_j^2,\tag{18}
$$
则沿这些 $j$，$r_j/\sqrt{e_j}\to0$ 于 $dw\,d\rho$ 测度。若有额外初始几个尺度，重编号无碍。

*证明。* 有精确拼接 $r_{j+1}(1,w)=2^{-1/2}r_j(1/2,w)$。又
$$
|r_j|^2\le C\sqrt{\delta_j}|o_j|_{\rm chart}^2
\le C\big|\partial_\rho(t_{\rm chart}\circ P_j)\big|,
$$
后一式由图卡时间余向量一致类时和流定义得到。各段时间增量绝对值沿同一因果线可和，故 $\sum\|r_j\|_2^2<\infty$。令
$$
H_j(w)=\int_{1/2}^1 (2|a_\rho|+|b_\rho r_j|)\,d\rho,\qquad
F_j(w)=\int_{1/2}^1 (|c_\rho|+|c'_\rho|)\,d\rho .
$$
有 $\mathbb E F_j\le C(e_j+2^{-j/2})$。$H_j$ 的第二项期望形成 $\ell^2$ 序列。第一项期望 $\le C e_j$，由全序列平方可和假设知 $\{\mathbb E H_j\}\in\ell^2$。

给定小 $\eta>0$，除概率趋零的集合，对所有 $1\le l\le j$ 同时有 $\sum_{k=j-l+1}^j H_k\le\eta l$。确实，坏集概率由二进分组与 Markov 不超过
$$
C\eta^{-1}\sum_{p=0}^{\lceil\log_2 j\rceil} 2^{-p}
\sum_{k=\max(1,j-2^p+1)}^j \mathbb E H_k .
$$
每个固定 $p$ 项趋零，按 Cauchy–Schwarz 由 $C2^{-p/2}$ 控制，故和趋零。由 (17) 及 $\partial_\rho r=c_\rho+2ra_\rho-r^2 b_\rho-c'_\rho$ 的 Gronwall 估计，在好集合上
$$
\sup_\rho |r_j|\le C q^j |r_1(1)|+C\sum_{k=1}^j q^{j-k} F_k,\qquad
q=2^{-1/2}\exp(\eta).
$$
取 $\eta$ 使 $q<2^{-3/8}$。(18) 给 $e_{j-l}\le C 2^{l/2}e_j$，同样适用于 $2^{-(j-l)/2}$；和一致有界内插得
$$
\sum_{k=1}^j q^{j-k}\mathbb E F_k
\le C e_j^{3/4}\sum_{l\ge0}(2^{3/8}q)^l=o(\sqrt{e_j}).
$$
初值项同样依测度为 $o(\sqrt{e_j})$。证毕。

这个命题用到的是与 H15 可用层相同方向的**过去**加权和，无需把未来尾和附加给入口。(18) 只对指定层要求。注意 H15 给的是入口射线幅度，上述 $e_j$ 则须控制整段上的联络，二者并未建立。结论首先是横向宏观测度收敛，换到抛物中心需要再用 Fubini 取子列。若只有按测度的例外集，不能直接以此估计它上面的 $\Gamma'_X$，须另有本节开头的积分界。


### 8.6 共同标架中的相反方向振幅

若 §8.5 中再有 $\sum e_j<\infty$ 和 $\sum\|\Gamma'_\rho\|_{L^1(dw\,d\rho)}<\infty$，可以在**不假定** $|\iota_j|\gtrsim\delta_j^{-1/4}$ 的情况下，先得到几乎每条流线上最终的这种下界，常数依赖该线。这里保持其他输入，尤其保留 $\|b_{j,\rho}\|_{L^2(dw\,d\rho)}\le C$。理由如下。

令 $O_j=\delta_j^{1/4}o_j,\ I_j=\delta_j^{1/4}\iota_j$ 为图卡列。每层从 $\rho=1$ 到 $1/2$ 有
$$
\partial_\rho O_j=(a_\rho-\Gamma'_\rho)O_j+c_\rho I_j,\qquad
\partial_\rho I_j=(-a_\rho-\Gamma'_\rho)I_j+b_\rho O_j .
$$
层间 $I$ 不变，$O$ 乘 $q_0=2^{-1/2}$。记 $A_j,B_j,C_j$ 分别为 $|a_\rho|+|\Gamma'_\rho|, |b_\rho|,|c_\rho|$ 的层积分。对几乎每条线，
$$
\sum(A_j+C_j)<\infty,\quad
B_j=O_\varepsilon(e^{\varepsilon j}),\qquad
\sum_{k\ge l\ge1} q_0^{k-l} B_k C_l <\infty.
$$
末式对期望用 Cauchy–Schwarz，其余由可积性与 Markov。固定这种线。以 $U_j,V_j$ 记 $|O_j|,|I_j|$ 层内上确界，从充分大 $J$ 起积分得
$$
U_j\le C\left(q_0^{j-J}U_J+\sum_{l=J}^j q_0^{j-l} C_l V_l\right),\quad
V_j\le C\left(V_J+\sum_{k=J}^j B_k U_k\right).
$$
常数只用 $\exp(\sum A_j)$。代入并把双和尾吸收，得 $V_j$ 有界，$\sum B_j U_j<\infty$。故 $I_j$ 收敛到一列 $I_\infty$，层内一致。

若 $I_\infty=0$，改从未来倒积分，得 $V_j\le C\sum_{k\ge j} B_k U_k$。代入 $U$ 估计得
$$
V_j\le f_j+(\mathcal TV)_j,\quad
f_j=C U_J\sum_{k\ge j}B_kq_0^{k-J},\qquad
(\mathcal T V)_j=C\sum_{k\ge j}\sum_{J\le l\le k} B_k C_l q_0^{k-l}V_l .
$$
取 $q_0<q_1<\sqrt{q_0}$，$\mathcal T$ 在 $\ell^\infty$ 和 $\sup q_1^{-j}|V_j|$ 中同时为压缩。后者用 $q_1^{l-j}\le q_1^{l-k}$，并以 $q_0/q_1$ 替换双和中的 $q_0$，同样几乎处处收敛。$f$ 在两种范数中均有限。先用无权压缩迭代再用带权 Neumann 级数，得 $V_j=O(q_1^j)$，故 $U_j=O(q_1^j)$。但 $|\epsilon(O_j,I_j)|=\sqrt{\delta_j}$ 与 $q_1^2<q_0$ 矛盾。因而 $I_\infty\ne0$。证毕。

尚不能直接把逐线下界当作 §8.5 的统一下界。对坏线作截断会在 $z$ 方向产生导数代价。$\Gamma'_\rho$ 的可和性在仿射图卡模型中由 $\delta_j|\partial\tilde g|\circ P_j$ 和平方可积性给出，在未知共同流中仍是假设。


### 8.7 逐方向使用好线的补法

在固定终端子盒内，对每个 $X=\partial_\rho,\partial_{z^A}$ 假定 $a_X/e_j,c_X/e_j,b_X$ 一致 $L^2$ 有界、$\Gamma'_X$ 一致 $L^1$ 有界。下列两条足以把 §8.5 的逐点相反方向下界去掉：

1. $r_j/e_j$ 依测度有界，即 $\lim_{M\to\infty}\limsup_j|\{|r_j|>M e_j\}|=0$。
2. 对每个 $X$，除去占比任意小的平行于 $X$ 的整线后，剩余线上 $|I_j|\ge c>0$，$c$ 可依赖所容许的例外比例。

证明。先固定 $M$，取势 $v_j=F_{M e_j}(r_j)/e_j$。对每个 $X$ 分别在其好线上做 §8.5 的证明，$c_X/e_j-Xv_j$ 的 $L^1$ 上界是 $C|\{|r_j|>M e_j\}|^{1/2}+o_{M,c}(1)$。坏线上对 $Xv_j$ 分布配对**沿该线**分部，只损 $CM$ 乘坏线测度，另项损坏线比例平方根。先令 $j$ 大，固定 $M$ 让坏线比例趋零，最后 $M$ 大。因为三个方向用同一个势，测试外导数时势项严格相消，故仍有 $d_{\rho,z}\gamma_\infty=0$。注意无需对好线集合的指标函数求任何导数。

条件 2 的一个直接充分条件是 $|I_j|$ 依测度一致远离零且 $\|XI_j\|_1\to0$，这由一维振幅估计及 Fubini 得到。更弱地，可对 $\arctan |I_j|$ 作同样要求。用 §8.6 的方程，后者的方向导数有界于 $|a_X|+|\Gamma'_X|+|b_X|\,|O_j|$，故 $\Gamma'_X\to0$ 于 $L^1$、$O_j\to0$ 于 $L^2$ 即可。

条件 1 的一个宏观来源是 §8.6 各假设加上
$$
2^{-j/2}+\sum_{k\le j}2^{-(j-k)/2} e_k \le C e_j .
$$
此时 §8.6 第一条迭代估计中 $V_j$ 的逐线有界常数是依测度有界的随机量，$\mathbb E C_k\lesssim e_k$，故 $O_j/e_j$ 依测度有界，再用 $I_\infty\ne0$ 即可。这条过去加权和比 (18) 强；宏观与固定抛物盒之间仍要选心，不能将以上内容当作已经对接完毕。


### 8.8 去掉上节条件 1 的加强要求

事实上 §8.7 条件 1 **只需** $r_j/\sqrt{e_j}\to0$ 于测度，即 §8.5 的尺度。保留条件 2。理由是可以在三维截面 $(\rho,z^1,z^2)$ 上先减去一个常数，该常数可依赖 $s,j$。

取 §8.5 的 $M_j=o(\sqrt{e_j})$，设 $v_j=F_{M_j}(r_j)/e_j$。对每个方向，任给固定 $\varepsilon>0$，可取坏线比例 $\le\varepsilon$，在好线上有
$$
\int_{\rm good}|Xv_j-c_X/e_j|=o_\varepsilon(1).
$$
因而各好线集上的 $Xv_j$ 总 $L^1$ 代价有一致上界（先取 $j$ 充分大）。将三维盒仿射化为单位立方体。在同一 $s$ 独立均匀取两点，依次按三个坐标把第一点移动到第二点，每段所在坐标线均匀分布。整体再对 $s$ 平均。三段中有坏线的概率至多 $3\varepsilon$，三段都好时端点值之差的乘上三段都好这一事件的指标后期望上界为 $C$，由 Fubini 和上述导数积分直接得到。故两点间差值超过 $A$ 的概率 $\le 3\varepsilon+C/A$。取实虚分量各自的截面中位数组成 $m_j(s)$，由中位数一侧至少一半质量，得
$$
\limsup_j|\{|v_j-m_j|>2A\}|\le C/A ,
$$
先令 $j\to\infty$ 再让 $\varepsilon\to0$。对 $F_{2A}(v_j-m_j)$ 作 §8.7 的整线分部：好线上的额外截断误差仅为 $C|\{|v_j-m_j|>2A\}|^{1/2}+o_\varepsilon(1)$，坏线上的势代价 $CA\varepsilon$。三个方向使用同一势且不取 $s$ 导数。依次令 $j\to\infty$、$\varepsilon\to0$、$A\to\infty$，结论成立。

在 §8.6 的共同流条件下，按 (18) 即有 $O_j/\sqrt{e_j}\to0$ 于宏观测度。由该节的 $U_j$ 估计、逐线有界的 $V_j$ 以及 §8.5 最后的几何级数估计即可。再用 $I_\infty\ne0$ 得 $r_j/\sqrt{e_j}\to0$，因此不再需要 §8.7 末尾的更强加权和。仍需在适合的抛物盒中同时选取这些界及条件 2。



## 9. 可直接对接的条件性矛盾及第一缺口

**条件性矛盾。** 设同一列重标时空在两个开条带之间满足 §4（或 §7.3）和 §7.1 的 Rosen 极限及宏观平方平均条件。入口开条带满足 §8.2，且相应 $c_0/e_j$ 的屏幕平均极限被某个紧支 $\rho$ 测试的导数测出非零。终端开条带若满足 §8.3 的 (15)、§8.4 的 (16) 或 §8.8 的好线与依测度条件之一，则矛盾。

证明。由 §4 提取极限，§7 对屏幕半径再取子列。前两种终端条件分别给切向势为零、切向外导数为零，第三种同样给后者。将 $d_{\rho,z}\gamma_\infty=0$ 对屏幕平均，空间导数项 $O(1/R)$，故 $\partial_\rho U=0$。§7.1 迫使入口的对应测试也为零，矛盾。

**判断。** 这条路线换掉了旧稿 P16 的六个条件，但没有无条件实现新输入。在经典全空间，尚无任意可见边界的蓝移速率及入口归一来源。即使给定 H15 型入口，首缺仍是从可见性构造一组在整个传播区不退化的类空叶、边值与统一尺度。§3 的时间估计要求固定边界邻域，而在入口随层移动的边界会多通量项。§5 对割前任意紧段不依赖内部几何，但已取零极限后只控制沿生成元及一侧的横向投影，尚不能代替 §4 的完整时空 $L^2$ 界。若用共同流，未知量还包括割前标签与流的对应、流在抛物尺度的非退化以及图卡中 $\Gamma'_X$ 的配对。特别是 $P_{j*}\partial_{z^A}$ 可带较大的沿界方向分量，不能直接套 §8.1 的仿射模型测度计算。以上内容没有证明或否定原题。

本轮可不依赖上述统一坐标而单独核对的结果是 §3 的有边界 Witten 估计、§5 的单前沿任意割前积分及 §6 的经典 AF 角向估计。§4 的紧性及 §§7–8 的传播检测是条件性的新尝试。优先权未全面排查，D 席独立给出无边界交换式，HKH 方法与 Witten 恒等式是上游已知工具。各命题为本席研究稿，未交叉复核。


### 9.1 移动边界的一种好方向

对 §3 的公式还可去掉一个方向的“固定边界”限制。若边界截面以向内未来零速度 $W=n(T-N)$ 移动，沿该零生成元指定商丛中的平行值，亦即 $P_+D_W\psi=0$，则 (5) 仍成立。确实，$\ker P_+$ 是内向零线对应的旋量直线，沿内向零测地线平行，故商丛条件只约束规定的边值。沿叶法向的变化 $Z=D_{nT}\psi=D_W\psi+nD_N\psi$ 在边界满足 $P_+ Z=n P_+ D_N\psi$。对偶求解仍取 $P_-\chi=0$，此时分部积分留下的边界量恰为
$$
\operatorname{Re}\int_{\partial H}\langle\chi,nD_N\psi-\sigma_N Z\rangle=0 .
$$
因此同样得到 (5)。但入口沿 $T+N$ 移动时，该量多出两倍法向导数，且 $\ker P_+$ 未必沿该方向平行，不能使用此补充。



## 10. 本席计时说明

2026-12-27 00:35:01 UTC 起连续工作。没有睡眠、等待其他席或离岗。系统回显有较大跳时（尤其 00:49:29–00:55:11、01:01:01–01:06:22、01:10:43–01:26:17），期间在推算和写稿，无法从本席分离服务调度时延；收到上级通知曾中止尚未派发的时钟查询，未中断研究。下列时间按工具 UTC 和连续工作区间记，非独立 GPU 计时。实际席位型号未核实。

主攻止 01:35:03 UTC，连续有效时长按上述口径 60 分 02 秒。第 1 轮结束，未启动后续轮次。

## 11. 第 1 轮补足计时

负责人统一保守扣除 §10 的 5+5+15 分钟，原记录调整为主攻 35 分 02 秒。01:37:14 UTC 起补足 25 分钟，仍属同轮。目标为处理经典 AF 初始角标集中和一般外区覆盖。


### 11.1 改用图卡内点的过去零锥，避免坏角标全覆盖

新的切口。§6 的问题在于从一张固定坐标球出发，击中图卡的初始角标可能只有 $O(R^{-2})$。改为从**图卡中一个实际内点** $p$ 的过去光锥在 $\Sigma$ 上截得起始片。通过强凸支撑使同一 $p$ 有面积 $\gtrsim R^2$ 的起始片，所有射线都到 $p$，而且能使用 §6 的有限预算。这里的 $p$ 不在边界上。

**命题 11.1。** 取固定 $p_*\in\Sigma$ 及 $p\in I^+(p_*)$，$K_p=J^-(p)\cap\Sigma$。设在某一 AF 端最远半径为 $R\gg1$。存在一批光滑开截面片 $U_p\subset\partial K_p$，在该端半径 $[cR,R]$ 内，总面积 $\ge c R^2$，其向外欧氏主曲率均在 $[c/R,C/R]$ 内。其内向未来零法测地线直到 $p$ 之前互不割交且无共轭，且 §6 的两枚初始常旋量估计在 $U_p$ 成立，初始角面积元换为 $R^{-2}dA_0$，常数可依赖固定数据而与 $p$ 无关。这里不要求 $U_p$ 的连通分量有统一内半径。

**证明第一步，强凸支撑。** 在端外坐标取 $x_0\in K_p$，$|x_0|=R$，$\nu_0=x_0/R$。固定 $0<\mu<1/4$ 和小球冠 $P$，其中心是 $\nu_0$。对 $n\in\bar P$ 取
$$
f_n(x)=n\cdot x+\frac{\mu}{2R}|x|^2,\qquad
h(n)=\max_{x\in K_p\text{ 的该端}}f_n(x).
$$
最大值在半径 $\ge cR$ 处取得，因为 $f_n(x_0)\ge (0.95+\mu/2)R$。故可把端内侧用坐标闭球补齐而不改最大值。$f_n=h(n)$ 是外包球面的一部分，外法方向 $\nu=(n+\mu x/R)/|n+\mu x/R|$，曲率 $\ge c/R$。

任一最大点 $x$ 是过去零锥的光滑点。详述如下。若有类时余量便不是最大；任意 $x$ 至 $p$ 的因果线必为零测地线，初方向与支撑球面正交，指内，故唯一。由该支撑球面到 $p$ 没有类时曲线，因而其法测地线严格在 $p$ 以前没有球面焦点。$p$ 也不可能是 $x$ 的点共轭点。若有非平凡横向点 Jacobi 场两端为零，其指标型为零，但允许初端沿球面变化时，它与一个初端值取为该场初导数的场的混合指标不为零，违反无类时曲线要求的非负性。由整体双曲性、唯一性与非共轭性，过去零锥在 $x$ 附近光滑（零指数映射逆函数定理，异支由极限曲线紧性排除），与 $\Sigma$ 横截。故在最大点 $\partial K_p$ 的欧氏外向二基形至少是支撑球面的二基形。此结论允许最值点对应支撑球面的焦点恰在 $p$。

还有统一上界 $C/R$。沿到 $p$ 的零线向未来走长度 $c_1R$，取一点 $y$。在所选大半径片所对应的尺度 $R$ 上重标，经典全阶 AF 初值一致趋于平直初值，所以半径固定的小坐标球有统一的光滑局部 Cauchy 存在和光锥几何界。必须排除 $p$ 就在该短段内的情况。本命题的 $p_*\ll p$ 条件正保证这一点，因为该 AF 小块在其初始球的依赖域内，初始球不含 $p_*$。$J^-(y)\cap\Sigma$ 在 $x$ 附近的光滑局部过去光锥截面内切于 $K_p$，二基形有界于 $C/R$。即得上界。


**第二步，开片与面积。** 每个候选最大点的法向决定唯一 $n$，因为从 $\nu$ 和 $x$ 恢复 $n=\lambda\nu-\mu x/R$ 时，$|n|=1$ 恰有一个正根。这个光滑映射 $x\mapsto n$ 的微分在最大点上有界于 $C/R$。由 Sard，几乎每个 $n$ 都是正则值。又 $h$ Lipschitz，几乎处处可微；可微时所有最值点的 $n^\perp$ 投影都等于球面梯度，所以最值点唯一，因 $f_n$ 沿 $n$ 方向严格递增。正则且唯一的最值点由逆函数定理在邻域内给出唯一的光滑极值支，其余支由紧性排除。取所有这些开片组成 $U_p$。面积公式给 $|P|\le C R^{-2}|U_p|$。各线至 $p$ 前都在 $\partial J^-(p)$ 上，若两条线提前相遇将可接成类时线，故无此情形。它们也是从该初始开片起的无焦法线，否则会有类时连接。

**第三步，把 Witten 估计接上。** 令 $D$ 是这些闭支撑球体的全体交再交 $\bar B_{2R}$，得到凸体，含 $B_{cR}$，并在各开片上其边界与 $\partial K_p$ 光滑重合。这不是从单独相切推出的：每个开片的每一点都属于 $D$ 且有外支撑，故整个开片在 $\partial D$ 上。$D$ 的边界可能有角。重标到 $R=1$ 后可用光滑强凸体 $D_i$ 逼近，边界在开片的紧子集上光滑收敛，主曲率下界统一。具体用 $F=\max(\max_n(f_n-h(n)),|x|^2-4)$，它强凸且在有界球上一致 Lipschitz，卷积后取零等值面。在开片上活跃的 $n$ 唯一且在邻域依赖光滑；为说明非退化性，$D_n x$ 在这里可逆，极值方程给 $D_n x=-(D_x^2f_n|_{\partial K_p})^{-1}(D^2_{xn}f)$（此处指限制函数的内蕴 Hessian）。混合块可逆，因为 $\nu\cdot n>0$。故对 $f_n-h(n)$ 的 $n$ 变量 Hessian 是 $-(D^2_{nx}f)D_nx$，可逆。于是 $F$ 在该处附近光滑。卷积后梯度的上界与 Hessian 的正下界给主曲率的正下界。回原尺度，$S_i=\partial D_i$ 在 $[c'R,3R]$ 间，面积 $O(R^2)$，$\theta_k\le-c'/R$，最后一条由欧氏正曲率、度量比较和 AF 一阶误差得到，并不要求角附近的主曲率有上界。

对 $S_i$ 使用 §6，带入初始面常旋量。§6 的证明只用到位置、面积、$-\theta_k$ 下界和 $D\Psi=O(R^{-1-\sigma})$，故预算一致。对 $U_p$ 的任意紧子片和在线上距 $p$ 有正余量的紧星形段，$S_i$ 的相应法线在 $i$ 大时仍在割前。若有异支先到达，紧性给来自 $\partial D$ 的竞争曲线，接到 $p$ 后只能是同一条光滑零线，故起点回到该片内，再由局部无焦与光滑收敛排除。这里把 $D$ 内侧接到原流形，其他端不作坐标要求；只有 $\partial D$ 是本端的球。令 $i\to\infty$，再对开片和生成段对角穷尽，按 §5 的弱紧性取极限，得结论。∎

**所得与未得。** 对同一图卡内点已有 $\gtrsim R^2$ 的初始面积，且其中 $1-O_D(R_0^{-1})$ 比例在 $r_J\ge R_0$ 时满足 §6 的定阈值好角标条件。所有这些线都进入图卡。这样绕过了先前测度 $O(1/R_0)$ 的坏集可能覆盖某个坐标球全部击中标号的问题。代价是终点正是零锥顶点，截面积趋零，且所造初始开片未获统一高阶导数界。


### 11.2 关键新恒等式，两个 Witten 投影量控制全部仿射距离亏损

01:41:19–。上一节已得到广角的起始片。但零锥可能经过强透镜。下面直接用零锥的**顶点条件**和四维真空给出的二维行列式结构来排除大多数线的严重聚焦亏损。

固定一条起始于 $U_p$ 的线，终点仿射时刻记 $S_x$。在初始和沿线平行的有向正交屏幕标架中，记法指数的 Jacobi 矩阵为 $D(s)$，初值 $D(0)=I,\ D'(0)=B_0$，$\Theta=D'D^{-1}$ 对称。此处 $D$ 专指二阶矩阵，非旋量微分。$J=\det D$，$B_0$ 是 $k$ 的初始实二基形。由开片上各线恰好聚于 $p$，$D(S_x)=0$。Vacuum 给
$$
J''=2\det D',\qquad J'(0)=\operatorname{tr}B_0,\qquad J'(S_x)=0. \tag{19}
$$
直接在行列式二次求导中用 $D''=-\mathcal R D,\ \operatorname{tr}\mathcal R=0$。$D'(S_x)$ 可逆，否则 Jacobi 场以零终值和零终导数消失。故顶点附近 $J\simeq_x(S_x-s)^2$。

$P(s)$ 为任意实二维保向相似矩阵（允许零），写为复数 $Q(s)$ 的乘法。$H$ 是常二阶实矩阵。记
$$
F=(P D'-H)D^{-1},\qquad
\mathfrak e=\int_0^{S_x} J(|F|^2+|Q'|^2)\,ds .
$$
若 $Q$ 局部绝对连续，$\mathfrak e<\infty$，则有精确式
$$
-\frac{|Q(0)|^2}{2}\operatorname{tr}B_0+
\operatorname{cof}H:P(0)+ S_x\det H
=\int_0^{S_x}J\big[\det F+\operatorname{cof}F:P'\big]\,ds .\tag{20}
$$
$\operatorname{cof}$ 约定为行列式对矩阵的梯度，冒号为 Frobenius 内积。

证明。展开 $J\det F=|Q|^2J''/2-\operatorname{cof}H:PD'+\det H$，前两项各分部一次。顶点项为零，因 $\int J|Q'|^2<\infty$ 给 $Q=o((S_x-s)^{-1/2})$（从任一晚时刻到 $s$ 用 Cauchy–Schwarz，再令起始时刻趋顶点）。余项是
$$
\operatorname{cof}H:P'D-\operatorname{Re}(\bar Q Q')J'
=-J\operatorname{cof}F:P' .
$$
这里先代 $H=(P\Theta-F)D$，再用
$\operatorname{cof}(P\Theta):P'=\operatorname{Re}(\bar Q Q')\operatorname{tr}\Theta$，其理由是 $\Theta$ 对称，斜对称项消失。得 (20)。∎

**产生所需 $P,H$。** 沿同一批线同时应用 §6 的两枚初始常旋量，记系数为 $(\phi_i,q_i)$，$i=1,2$。初始时这两枚常旋量组成标架。对每个起点 $x$ 选有界系数 $w_i(x)$，使初始常旋量的线性组合恰等于 $\iota(x)$，即 $\sum w_i\phi_i=0,\ \sum w_i Q_{0,i}=1$。令 $Q(s)=\sum w_i q_i(s)$。在 (9a) 的两个截面项**微分之后**才乘 $w_i$ 相加，故 $A$ 精确消失，不出现 $dw_i$。$d\phi_i$ 在生成线标号中不变。$\iota$ 的协变导数投影到 $o$ 的分量为 $B$，通过固定复线性或反线性等距及一个固定尺度因子对应实二基形 $\Theta$（由 $k=\iota\bar\iota$ 微分）。于是所得项恰为 $P\Theta-H D^{-1}$，允许把 $Q$ 统一换成共轭。这是因为初始余向量传到第 $s$ 个截面的实矩阵正是右乘 $D^{-1}$。在初始点 $H=B_0+E_0$，其中 $|E_0|\le C R^{-1-\sigma}$，由 $\nabla^g\Psi_i=O(R^{-1-\sigma})$ 给出。这里不需要控制 $D^{-1}$。因此
$$
\int_{U_p}\big(\mathfrak e+R^{-1}|Q(0)-1|^2\big)\,dA_0\le C_D .\tag{21}
$$
这也是要用两枚而非单枚投影的原因。


**计时。** 本次写入的相邻回显 01:41:36→01:47:10，按负责人统一规则再扣 5 分钟，当前补足目标顺延至 02:07:14 UTC。

**推论 11.2。** 写 $B_0$ 的特征值为 $-a,-b$，$a,b\simeq R^{-1}$，$\bar S=2/(a+b)$。则
$$
\int_{U_p}\left(\frac{\bar S-S_x}{R^2}+R(a-b)^2\right)dA_0\le C_D .\tag{22}
$$
证明。Raychaudhuri 给 $S_x\le\bar S$。令
$$ d=\frac{a+b}{2}-S_x ab
=\frac{(a-b)^2}{2(a+b)}+ab(\bar S-S_x)\ge0 .$$
(20) 左边在 $H=B_0,\ Q(0)=1$ 时恰为 $-d$。一般情形令 $Z=P(0)-I$，左边减去 $-d$ 等于
$$
-\tfrac12\operatorname{tr} B_0 |Q(0)-1|^2+
\operatorname{cof}E_0:Z+(I+S_x\operatorname{cof} B_0):E_0+ S_x\det E_0 .
$$
由于 $|I+S_x\operatorname{cof}B_0|^2=(1-bS_x)^2+(1-aS_x)^2\le C R d$，Young 不等式把误差界为 $d/2+C(R^{-1}|Q(0)-1|^2+R|E_0|^2)$。而 (20) 右边至多 $C\mathfrak e$。积分并用 (21)、$R\int |E_0|^2\le C R^{1-2\sigma}$ 得 (22)。∎


### 11.3 大角面积上的一致剪切控制

从 (22) 得不带旋量的结论。令 $\ell=S_x-s$ 为原归一的剩余仿射长度，$r=R\sqrt J$。在每条线上
$$
R\ell/S_x\le r(s)\le R\ell/S_x+R(\bar S-S_x)/\bar S,\qquad
\int_0^{S_x}\ell^2 |\widehat\Theta|^2ds
\le 2 S_x(1-S_x/\bar S).
$$
第一式是凹性夹在弦和起始切线之间。第二式来自
$r''=-\tfrac12|\widehat\Theta|^2 r$，在 $S_x$ 处用带核 $\ell$ 的积分表达，再代第一式下界。因此
$$
\int_{U_p}\int_0^{S_x}(S_x-s)^2|\widehat\Theta|^2\,ds\,\frac{dA_0}{R^2}\le C_D.\tag{23}
$$
特别地，在任意大比例的起始面积上（常数依赖比例），同时有 $\bar S-S_x\le C,\ S_x\simeq R$ 且
$$
\int_0^{S_x-L}|\widehat\Theta|\,ds\le C/\sqrt L,\qquad
D(s)=\frac{S_x-s}{S_x}\big(I+O(L^{-1/2})\big)\quad(s\le S_x-L,\ L\gg1).
$$
最后一式在平行屏幕中，由 $(D/\sqrt J)'=\widehat\Theta D/\sqrt J$ 得。故在剩余仿射长度仍大时，一整批**确实到图卡**的生成元有接近平直的光学行为，所有可能严重的聚焦被推到离锥顶有界的末段。


### 11.4 同一条趋界类时线在初始端上截得三维大量入射点

以下是另一种不靠 Kerr 的放大，直接对厚壳积分。它与 (23) 权不同，暂不合并。

取一个有界边界图卡中的可见竖线 $\gamma(\tau)$，未来端点时刻 $\tau_*$。固定有无界过去的一个端，$R(\tau)$ 是 $K_{\gamma(\tau)}$ 在此端的最大半径。对充分晚的 $\tau$，$R$ 连续严格递增趋无穷。这由因果过去的嵌套、内点可从较早时刻到达及紧集上的闭性得出。取 $I_T=[\tau_T,\tau_{2T}]$ 为其从 $T$ 增至 $2T$ 的时间段。令 $p=\gamma(\tau)$，用 §11.1 的支撑函数，但把 $R$ 固定为 $T$，取 $\mu<1/8$。$P$ 取在 $\tau_{2T}$ 的最远标号的固定小球冠。考察
$$
\Omega_T=\{(\tau,n)\in I_T\times P:\ h_\tau(n)>1.4 T\}
$$
中唯一正则极大点。均有 $|x|\ge cT$，§11.1 的初始曲率界等照旧。记 $U_\tau$ 为这些开片的并，$W_T\subset\Sigma$ 为随 $\tau$ 扫出的初始点集。每个 $x$ 只可能出现一次，因 $\gamma$ 类时。设 $k$ 仍用初始面归一，$\omega_p=-g(k(p),\dot\gamma(\tau))$。则
$$
dV_\Sigma=\omega_p\,d\tau dA_0,\qquad c T^3\le |W_T|_\Sigma\le C T^3.\tag{24}
$$
事实上，变化场与仿射切向的内积恒定，故初始面的外法向速度恰为 $\omega_p$（此处不是图卡中的逆速度）。对支撑函数有 $\partial_\tau h_\tau(n)=|\nabla_\Sigma f_n|\omega_p$。$h_\tau(n)$ 在所考察的闭区间部分局部 Lipschitz：所有活动点均是光滑零锥点，过去零锥随顶点光滑变化，该性质在相关紧集上有限覆盖即可，取最大值保持局部 Lipschitz。由面积公式 $dA_0\ge cT^2dn$。而 $h_{\tau_T}\le(1+\mu/2)T$，$h_{\tau_{2T}}\ge 1.9T$，每个 $n$ 的有效总增量至少 $0.5T$。Fubini 及 §11.1 的几乎处处正则性给下界，上界直接由壳体体积给出。固定早时刻的紧初始点 $p_*$ 在所有晚时刻顶点的时序过去，保证了统一的 AF 初段长度。

选择图卡中固定的高度差 $b>0$，使从充分晚的顶点向过去走到低 $b$ 的高度，尚未出图卡横向边界。$V$ 为图卡下侧过去集，故每条所选射线均有这样的一段，其仿射长记 $L_x$。令 $y(cT)$ 为固定图卡盒内 $J^+(\{|x_{\Sigma}|\ge cT\})$ 的四体积，趋于零。则
$$
\int_{W_T}L_x^3\,dV_\Sigma\le C T^2 y(cT),\qquad
\int_{W_T}\omega_p^{-1}\,dV_\Sigma\le C T^2 |I_T|.\tag{25}
$$
证明。由不同顶点的过去锥互不相交和同一锥割前单射，时空体积元为 $\omega_p J\,dA_0\,d\tau\,ds=J dV_\Sigma ds$。在末段 $J\ge (S_x-s)^2/S_x^2\ge c(S_x-s)^2/T^2$，故第一式。第二式用 (24) 及 $|U_\tau|\le C T^2$。∎

于是对初始三维体积至少 $c' T^3$ 的同一批点，
$$
L_x\le C(y(cT)/T)^{1/3},\qquad
\omega_p\ge cT/|I_T|,\qquad
\int_{\rm 末段} \omega_{\rm chart}^2 ds\ge c b^2(T/y(cT))^{1/3} .\tag{26}
$$
末式用图卡高度单调和 Cauchy–Schwarz。对任意一个可见竖线、单端和多端都适用。这里得到的是仿射放大，不是波动方程的传输系数。虽然 (24) 由空间角面积积分推出，(25) 所选大量点按 $dV_\Sigma$ 计，而 (23) 是按单张锥上的 $dA_0$ 计，不能无条件将二者的好集合相交。


**计时。** 01:49:06→01:54:40 又出现一个五分钟跳时，再扣 5 分钟，补足目标更新为 02:12:14 UTC。

### 11.5 正测度可见性下放大从三次根提高到超线性，适用于任意末态

01:55:14 推出关键方法。换沿射线积分的顺序，先固定初始点看它的**未来**点锥，再把积分换回各中间点的**过去**截面。未来点锥上的面积单调比较使过去点锥在顶点的退化完全不进入估计。以下只需真空的零收敛、经典 AF、整体双曲性和延拓图卡的联络平方可积。此节不依赖旋量证明中更难核实的部分。

**命题 11.5。** 在某未来边界图卡中有正三维测度的可见竖线。缩至固定较小盒后，有一个端、一个正测度竖线集 $Z$，固定 $b>0$，及 $\eta_T\to0$，使对充分大 $T$ 存在 $E_T\subset \Sigma\times Z$，$|E_T|\ge c T^3$，每个 $(x,z)$ 满足：

* $cT\le|x|\le2T$。$x$ 沿唯一光滑无共轭零测地线到达该竖线的 $p=(t_p,z)$，在图卡内走完固定高度 $b$。$p$ 距边界的图卡高度趋于零。$x$ 是 §11.4 所构造开片上的强凸接触点。
* 从初始面归一的切向 $k$ 在整个末段满足
$$
\sup_{t_p-b\le t\le t_p}\omega^{-1}\le \eta_T/T,\qquad
\omega=-g(k,\partial_t),
\qquad L_x\le Cb\,\eta_T/T .\tag{27}
$$

特别地，可取一个固定竖线标号，使沿无穷多 $T$ 上至少 $c'T^3$ 体积的初始点同时有上述结论。注意终点高度随初始点变化。

*证明。* 先取正测度 $Z$，使得各线同一端可见，且图卡留有固定宽度。取较小竖线集和 $b$，由锥比较，向过去落差 $b$ 的末段在盒内。还可让固定初始紧点 $p_*$ 在各足够晚顶点的时序过去。在包含这些盒底的固定紧集上，初始因果过去所见的半径统一有限，因此 §11.4 的 $\tau_T(z)$ 纬带在 $T$ 大时可统一使用。用 $|K_{p}|$ 或其最大半径在紧盒上的上界即可知 $\sup_z |I_T(z)|\to0$；更明确地，离边界高度至少 $\epsilon$ 的较小闭子盒是 $M$ 内紧集，故这些顶点距界高度随 $T$ 一致趋零。极大标号选择可用有限套固定小球冠代替随 $z$ 变的球冠，使集合可测。

令 $E_T^0=\{(x,z):z\in Z,\ x\in W_T(z)\}$，(24) 给 $|E_T^0|\ge c T^3$。由 (25)
$$
\iint_{E_T^0}\omega_p^{-1}\,dV_\Sigma dz=o(T^2).\tag{28}
$$

对任何非负 $G$，证明
$$
\iint_{E_T^0} dV_\Sigma dz
\int_{t_p-b}^{t_p}\frac{G(q)}{\omega_q}\,dt_q
\le C T^2 \int_{\Pi\cap J^+(A_{cT})}G\,d^4V .\tag{29}
$$
$\Pi$ 是固定图卡盒。先固定 $x$，$p$ 是未来点锥 $N_x=\partial J^+(x)$ 上的光滑点，点到点无共轭且唯一已由 §11.1 给出。用初始方向 $\nu$ 和图卡时间 $t_p$ 参数化这张锥。记 $\mathcal A_x(s)$ 为从 $x$ 出发、初始立体角单位面积的屏幕雅可比。由图卡内竖线投影公式，
$$ dz\simeq \mathcal A_x(s_p)\,d\nu\,dt_p.$$
这是因为沿生成元的图卡时间微分已经吸收频率，无需再乘 $\omega_p$。对同一条线的较早 $q$，零收敛给 $\sqrt{\mathcal A_x}$ 在割前凹且在起点为零，故
$$
\mathcal A_x(s_p)\le (s_p/s_q)^2\mathcal A_x(s_q)\le C\mathcal A_x(s_q).
$$
末步用了初始 AF 小块的统一仿射长度 $s_q\ge cT$ 和 $s_p\le CT$，前者因 $q$ 也在固定初始紧点的未来（可先使整个小盒在该点的未来）。在 $q$ 先积分，后把可用的 $t_p$ 积掉，长度 $\le b$。同样的投影公式给 $\mathcal A_x(s_q)d\nu dt_q\simeq dy$，$y$ 是 $q$ 的图卡空间坐标。即使整张点锥有别的割迹，此处仅用同一非割段，且同一竖线上未来点锥至多有一个点。所用段一直留在图卡，故沿该段每一给定较早点只产生长度至多 $b$ 的较晚参数。

于是左边至多
$$ Cb\int dV_\Sigma(x)\int \frac{G(W_x(y),y)}{\omega_q}\,dy ,$$
只计所用较早点，$W_x(y)$ 为 $N_x$ 在该竖线上的高度。对固定 $y$ 在 $x$ 上作 coarea，$|\nabla^\Sigma_x W_x(y)|=1/\omega_q$，这是沿零线变分场与 $k$ 的内积守恒。因此余下的内积分恰是所用 $x$ 在 $\partial K_q$ 上的初始面积。由 $K_q\subset K_p$ 且 $x\in K_q$，同一个强凸外支撑球仍然适用。所有被计的 $x$ 都在 $|x|\le2T$ 内并在同一凸包的边界（可用 $K_q$ 在该端的坐标像与补入的内球作凸包，或只对被计集合取凸包）。故总面积至多 $C T^2$，由凸体面积单调性和 AF 度量比较即得。由此证 (29)。

最后，沿归一零线，图卡度量和时间方向一致有界，
$$
\left|\frac{d}{dt}\omega^{-1/2}\right|\le C|\Gamma_{\rm chart}|\omega^{-1/2}.
$$
一维基本定理及 Cauchy–Schwarz 给
$$
\sup_{\rm 末段}\omega^{-1}
\le 2\omega_p^{-1}+Cb\int_{\rm 末段}|\Gamma_{\rm chart}|^2/\omega\,dt.
$$
(29) 取 $G=|\Gamma_{\rm chart}|^2$，因图卡中联络平方可积且 $\Pi\cap J^+(A_{cT})$ 缩向空集，右边为 $o(T^2)$。结合 (28) 后用 Markov 即得 (27)。固定标号的结论对 $T$ 取二进子列，用纤维体积上界 $CT^3$ 和上极限即可。∎

**定量意义。** 在整个体积 $\gtrsim T^3$ 的初始厚壳子集上得到 $T/o(1)$ 的整段频率放大，远强于 (26)。若能把几何光学传输延至初始宽度 $d\sim T$ 的低频真空波，§0 的功率计数已足够全部 $\sigma<1$。但是这里没有完成低频传输，不能把单条零测地线上的频率当成有限波长波包的振幅。


**计时。** 相邻时钟 01:55:27→02:06:18，保守再扣整 10 分钟，补足目标 02:22:14 UTC。


### 11.6 以中间锥重新计量的二选一

对 (29) 可保留 $x$，右边改为
$$
Cb\int_{\Pi\cap J^+(A_{cT})} d^4V(q)\int_{U(q)}G(q,x)\,dA_0(x).\tag{30}
$$
$U(q)$ 是在 $x$ 到 $p$ 途中可以出现的全部起始点。即使它们不是 $K_q$ 的严格支撑点，也可把外支撑球的二次系数 $\mu$ 改小，保留切点法向使接触成为严格且唯一。具体地，原支撑不等式为
$\nu\cdot(y-x)\le-c|y-x|^2/T$。取更小的系数后，严格二次余量保留，且在 $x$ 处选择 $n'$ 使 $n'+\mu' x/T$ 沿 $\nu$，正如 §11.1。$x\cdot\nu\ge c'T$，故只须取支撑值大于固定内球的方向。对所有这些方向一起用 §11.1 的凸交与 §11.2，统一得到
$$
\int_{U(q)}(\bar S_q(x)-S_q(x))\,dA_0\le C_D T^2 .
$$
此处 $S_q$ 是从 $x$ 到 $q$ 的仿射长，$\bar S_q$ 用的是 $\partial K_q$ 自己的初始二基形。$K_q\subset K_p$ 给其半径上界，固定初始紧点给其初段下界。代入 (30)，
$$
\iint_{E_T^0}\int_{\rm 末段}
\frac{1+\bar S_q(x)-S_q(x)}{\omega_q}\,dt_q\,dV_\Sigma dz
\le C_D T^2 y(cT).\tag{31}
$$
于是按 $dV_\Sigma\,dz\,dt_q$，除去任意小的相对份额，其余三元组同时有 (27) 且
$$ 1+\bar S_q(x)-S_q(x)\ \le C_\varepsilon\, y(cT)\,\omega_q/T .$$
因此对于增长不快的频率，**中间点锥本身**有定量的弱畸变。例如对任意 $L\gg1$，要么 $\omega_q\gtrsim_\varepsilon T L/y(cT)$，要么该中间锥满足 $\bar S_q-S_q\le L$，从初始面直到剩余仿射长度 $M L$ 的积分剪切均为 $O(M^{-1/2})$。没有把 (23) 的单锥面积直接当成初始三维体积使用。



### 11.7 一阶可积已够几何放大

(27) 其实只要求图卡联络属于 $L^1$。直接对正函数 $\omega^{-1}$ 使用
$|d(\omega^{-1})/dt|\le C|\Gamma|/\omega$，在 (29) 取 $G=|\Gamma|$。若图卡可见尾部高度上界记 $d(T)$，则更精确地有
$$
\iint_{E_T^0}\sup_{\rm 末段}\omega^{-1}\,dV_\Sigma dz
\le C T^2\left[d(T)+\int_{\Pi\cap J^+(A_{cT})}|\Gamma|\,d^4V\right].
$$
$d(T)$ 可取 $\sup_z|I_T(z)|$。这只是几何结论，不改变原题的延拓门槛。


## 12. 最终停点

02:14:44 UTC 收到负责人转达的调度更新，停止按读数间隔补时。首段 00:35:01–01:35:03，续段 01:37:14–02:14:44，按新口径列自然经过时间，合计 97 分 32 秒，包含上面记载的时钟跳进。没有按旧扣减规则补到其顺延目标。

续段的最强独立进展为 §§11.1–11.3 和 §11.5。用过去点锥上有外支撑球的截面换掉预先指定的坐标球，获得面积 $\gtrsim R^2$、确实射入指定顶点的广角片。两枚 Witten 投影和二维行列式恒等式给其起始无迹二基形、仿射距离亏损和远离顶点时的剪切控制。再从未来点锥反换积分，正测度可见性给体积 $\gtrsim T^3$ 初始厚壳上的整段放大 $T/o(1)$，不需 Kerr。两个命题的权不同，联合时只得到 §11.6 的二选一。引用方面只初查了 [Mars–Soria 的零 Penrose 不等式工作](https://iopscience.iop.org/article/10.1088/0264-9381/33/11/115019)，未认定首创。

首个动力学缺口是跨过有限波长透射与幅度成本。定理是射线结论，不能保证时空波包能量也被按同一比率放大。面积结论亦无统一开片半径和高阶导数控制。未证明或否定原题。第 1 轮 J 席停在这里。
