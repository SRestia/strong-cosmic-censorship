# OP56-025 独立席 E

本地 UTC+8。接单可核时刻 2026-12-26 14:21:24。准备至 14:21:45，主攻自 14:21:45 计，初始余 60 分。席位 /root/e，父席指示 GPT-6.3 Astra High Fast，实际具体模型、High/Fast 与额度没有本席独立可读回执，不据此虚报。无派生。

## 核心结论与阅读顺序

**全题未解。** 最强局部结果见定理 10。对 Luk–Sbierski (LS) §4.1 的特征初值及其蓝移区，给定一条未来因果尾曲线，在紧化坐标 $V\uparrow0$、$u\to u_0<u_f$，并在某候选延拓中有外部极限，即排除该延拓在此极限点附近连续非退化且 $W^{1,p}_{\rm loc}$，任意 $p>1$。相应局部 $W^{1,1}$ 延拓可以构造。文末另有非最优的对数可积性补充。

* 引理 1–3 将延拓中联络可积性转化为参考标架中零第二基本形式的必要可积性。命题 4 将 LS 的开角域发散加强为几乎每个标签的发散。
* 引理 7–9 用两张零面的相反取向从单曲线提取正测度观察者，结合推论 6 完成定理 10。球冠面积简证由本题负责人提出。
* G 的另一套内部假设与命题 11–12 的特征数据相对泛型单列，定理 10 均不依赖它们。
* 命题 13–14 与推论 15 给出 Cauchy 数据的条件归约。尚缺一般光滑完备渐近平坦真空约束数据内具有所述终段结构的稠密发展类。也没有证明每个允许的出口都进入某个 LS 型条带，或构造具有非瘦性的可延拓初值族。

## 口径

据 [Dafermos–Luk 第21页 §1.4.1 猜想3](https://arxiv.org/pdf/1710.01722#page=21)，对象是泛型渐近平坦真空初值的极大 Cauchy 发展，禁连续 Lorentz 度量且 Christoffel 局部平方可积的延拓。泛型拓扑未在猜想句内指明。按题卡取无边界完备光滑三维初值，时空四维，含单端，不加对称或近 Kerr 条件。延拓要求同维连通、光滑微分结构、等距嵌入为真开子集，度量连续非退化，弱 Levi-Civita 联络局部平方可积，外侧无方程要求。后项等价于度量系数局部 $W^{1,2}$，由有界逆矩阵、Christoffel 公式及度量相容式双向得到。泛型暂具体化为每一固定端标记及微分拓扑类型内加权光滑拓扑的剩余集，取 $1/2<q<1$，在每个端取 $\sup r^{q+j}|\partial^j(h-\delta)|$ 与 $\sup r^{q+1+j}|\partial^j k|$ 全阶有限，内区取光滑拓扑。此解释另加常用衰减约定，不能冒充猜想原句。约束在正定开集中相对闭，背景 Fréchet 空间完备可度量，此泛型含密性。

## 公开前沿与本席方向

[OpenAI, 2026-09，结果 264 的索引与摘要](https://aixiv.online/abs/2610.00898) 只声称每个固定旋转亚极端 Kerr 双端桥附近加权光滑拓扑的未来版本。[可检索稿件](https://hub.valency.io/works/W_zusdbjcn) §3、7 使用正测度有界速度的终止测地线族和平均 holonomy，另依赖专用 Kerr 比较与扰动，未独立验证。 [Y. Li, 2612.01346v1](https://hexagonmath.org/pdf/2612.01346v1) §2–4 以双零标架、候选图下竖线、标签推前和光学流积分分部处理双分支奇异特征数据。该文 §4 需要横向比对量及其角向 Lipschitz 包络和时间矩，并不声称完整泛型结论。题卡所列 [Li 2612.02729](https://hexagonmath.org/2612.02729v1) 与 [Cacciatori–Ursino 2612.31023](https://arxiv.org/abs/2612.31023) 为紧致对称情形，前者摘要为 $W^{1,4}$ 不可延拓与 $L^2$ 浓缩必要条件，后者为 $C^2$。本席尝试独立建立少假设的局部准则，分离几何与泛型动力学。

## 局部引理 1　固定标签与延拓坐标

令光滑时空内有参考坐标 $(s,y)\in(0,s_0)\times Q$，$Q$ 为有界矩形，$s\downarrow0$ 是候选边界，体积密度有统一正下界。记坐标联络矩阵 $A_\mu=(\Gamma^\alpha_{\mu\beta})_{\alpha,\beta}$。假设对几乎每个 $y$ 有 $\int_0^{s_0}|A_s(s,y)|\,ds<\infty$。若存在连续非退化的延拓，在其一个预紧坐标片 $U$ 中有 $\widetilde\Gamma\in L^2$。以 $\Phi$ 表示等距嵌入在两坐标中的表达，$P=D\Phi$，它们只在落入 $U$ 时有定义。假设有固定紧集 $K\Subset U$、$B<\infty$ 与 $s_j\downarrow0$，使
\[
E_j=\{y:\Phi(s_j,y)\in K,\ |P(s_j,y)|+|P(s_j,y)^{-1}|\le B\},
\qquad \inf_j|E_j|>0 .
\]
则存在正测度可测标签集 $E\Subset Q$、稍大紧集 $K'\Subset U$，以及常数 $B'$，使对全部 $y\in E$ 和所有充分小的 $s>0$，
\[
\Phi(s,y)\in K',\quad |P|+|P^{-1}|\le B',\qquad |P(s,y)-P_*|<\eta .
\]
这里 $P_*$ 为可逆常矩阵，$\eta>0$ 可任意预置（可缩小 $E$ 与尾段），$B'$ 与 $K'$ 可先选，且 $|P_*|+|P_*^{-1}|$ 也可统一控制。

**证明。** 在稍大预紧片 $U'\supset K$ 中，将 $F=|\widetilde\Gamma|\circ\Phi$ 延零到其原像外。由嵌入单射和体积比较，$\int F^2 ds\,dy<\infty$。光滑内侧取 $\widetilde\Gamma$ 的光滑代表，因此 Fubini 可逐列使用。有限测度给出 $|\limsup E_j|\ge\limsup|E_j|>0$。对其中满足两种可积性的每列，从足够晚的一次良好截面出发。等距坐标变换满足
\[
\partial_\mu P=P A_\mu-\widetilde\Gamma(\Phi)(P e_\mu,P\cdot).
\tag{1}
\]
在 $|P|\le 2B$ 期间，$|\partial_s P|\le 2B|A_s|+4B^2 F$，而 $|\partial_s\Phi|\le2B$。取尾部积分与 $s$ 长足够小，便不能首次达到预设的矩阵偏移 $1/(2B)$ 或离开 $K'$，其中 $K'$ 含 $K$ 的固定闭邻域。于是全尾段成立，逆矩阵由扰动界控制。每列 $P$ 有极限。可测性可用有理 $s$ 与连续性处理。对充分小的共同尾段、极限矩阵有限细分、逐列收敛，再取内区正测度子集即得。$\square$

## 局部引理 2　切向连接的一维变差估计

承接引理 1。取任意一个切向坐标 $i$，若
\[
\int_0^{s_0}\!\!\int_Q |\partial_i A_i|\,dy\,ds<\infty,
\tag{2}
\]
则对 $E$ 中几乎处处的标签，$\int_0^{s_*}|A_i(s,y)|^2ds<\infty$，其中 $s_*$ 为共同尾段长。更精确地可取正测度子集 $E'\subset E$，其上有
\[
\int_{E'}\int_0^{s_*}|A_i|^2ds\,dy
 \le C\int_Q\int_0^{s_*}(1+|\partial_i A_i|+F^2)ds\,dy .
\tag{3}
\]
只对 $E'$ 需控制常数，结论不假设延拓与参考结构在边界兼容。

**证明。** 先按引理 1 固定 $K',B'$；记 $B'\ge 1$。对 $E$ 沿 $i$ 的线截面用一维密度定理与 Fubini。几乎处处的 $x\in E$ 存在 $\rho(x)>0$ 使每个 $0<h\le\rho(x)$ 时 $[x,x+h e_i]$ 在线截面内属于 $E$ 的长度超过 $3h/4$，整段落在 $Q$ 内。用 $\rho\ge1/m$ 的可测层穷尽这些点，固定一个正测度层 $E'$。

固定 $s$ 及其余切向坐标，在这一条线上写 $a=|A_i(s,x)|$。若 $a$ 足够大，取 $h=c/a\le1/m$，$c>0$ 是只依赖先验界的小常数。断言
\[
\int_{[x,x+h e_i]}(|\partial_i A_i|+F^2)\,d\ell\ge \delta a
\tag{4}
\]
对某 $\delta>0$ 一致成立。若不然，则全段 $|A_i-A_i(s,x)|\le\delta a$，且 $\int F\le\sqrt{c\delta}$。由 (1) 在 $|P|\le2B'$ 期间
\[
|P-P(s,x)|\le 2B'(1+\delta)c+4(B')^2\sqrt{c\delta},\qquad
|\Phi-\Phi(s,x)|\le 2B'h.
\]
先选 $c$ 小，再选 $\delta\ll c$，再将幅值门槛取得足够大，停时论证保证全段在 $U'$ 内且上述界成立。对任意 $\ell\in[h/2,h]$，
\[
|P(s,x+\ell e_i)-P(s,x)-\ell P(s,x) A_i(s,x)|
\le c\big(2B'(1+\delta)c+4(B')^2\sqrt{c\delta}+2B'\delta\big)
  +4(B')^2\sqrt{c\delta}.
\]
主项范数至少为 $c/(2B')$。常数使右端小于 $c/(4B')$，并在引理 1 中预取 $2\eta<c/(4B')$。区间后半可选端点落在 $E$，两端都近 $P_*$，矛盾。此处的常数选择按 $B',K'$、$c,\delta$、$\eta$、$m$、幅值门槛的顺序进行。

剩下是线上的覆盖。固定 $s>0$ 后 $E$ 所在内区幅值有界。将过门槛的基点按 $a$ 二进区间从大到小处理，每级从未与已选段相交者中取极大互不交子族。每级段长有正下界，在线上有限。每个未选基点的段遇到某已选段 $I_k$，其幅值 $a\le2a_k$ 且长度 $h\le2h_k$，故基点被 $5I_k$ 覆盖。积分上界为 $\sum_k20h_k a_k^2=20c\sum_k a_k$；用 (4) 和不交性得 (3) 的逐线版本，低幅值由常数项支付。不需可测选段，因两端的逐线积分本身可测。Fubini 后再让各密度层穷尽得到逐标签结论。$\square$


**推广与校正。** 上述结论可表述为“几乎每条能无限次返回同一延拓内区并有界换标架的参考列上，切向矩阵必为 $L^2_s$”。对引理 1 的良好极限列按共同尾段长与极限矩阵小球作可数分层，应用引理 2 即得。这里返回可只要求某个趋零序列依标签而变，略微放宽界及紧集即可用有理尺度作可数表达。

可取任意光滑标架 $e$，其参考坐标矩阵 $B_e,B_e^{-1}$ 一致有界，无需导数界。改记 $P=D\Phi\,B_e$，$A_\mu$ 为沿 $\partial_\mu$ 的该标架联络矩阵。式 (1) 的末项改为 $\widetilde\Gamma(\Phi)(P B_e^{-1}e_\mu,P\cdot)$，$\partial_\mu\Phi=P B_e^{-1}e_\mu$，仅常数改变。更一般地 $A_i=D_i+R_i$，$R_i\in L^2$，只需 $\partial_i D_i\in L^1$。证明中取 $a=|D_i|$，在 (4) 的左端以 $|\partial_i D_i|+F^2+|R_i|^2$ 代替，余项在有界标架内同样至多 $C\sqrt{c\delta}$。这容许低阶切向标架项没有可控导数。

若把 $2$ 换成 $p>1$，则 (2) 的相应量是 $|\partial_i (|D_i|^{p-2}D_i)|$，零点可改作光滑正则化 $(1+|D_i|^2)^{(p-2)/2}D_i$。在 $a\gg1$ 的段上，该量积分 $<\delta a^{p-1}$ 意味着 $D_i$ 变化至多 $o_{\delta\to0}(1)a$（按 $a$ 归一化后，半径 $[1/2,2]$ 的环带上一致可逆）。若 $\int(F^p+|R_i|^p)<\delta a^{p-1}$，Hölder 给误差 $O(c^{1-1/p}\delta^{1/p})$。因 $h a^p=c a^{p-1}$，同样覆盖即得。主论证先用 $p=2$。


## 局部引理 3　不假设角坐标二阶正则性的几何版

取紧的 $u$ 区间和紧化坐标 $V=-s\uparrow0$，角截面是 $S^2$。令 $L,N$ 为两条光滑零法向，$g(L,N)=-2$，在参考坐标中 $L,N$ 和切于角截面的单位向量均一致有界，连同任意正交屏标架组成的基的逆也一致有界。令 $\chi,\underline\chi$ 分别是 $L,N$ 的角向第二基本形式，$\zeta$ 是法丛联络。要求球面度量 $\gamma$ 与固定光滑度量一致等价，高斯曲率一致有界，时空体积密度有统一正下界。假设
\[
|\underline\chi|+|\zeta|\le C,\qquad
\int |\not\nabla\chi|\,ds\,du\,d\mu_\gamma<\infty .
\tag{5}
\]
另假设沿每条固定 $(u,y)$ 参考列，可选屏标架使 $A_s$ 逐列 $L^1$（几乎处处即可）。在任一引理 1 那样正测度的有界截面回返族上，几乎每个回返标签都有
\[
\int_0^{s_*}|\chi(s,u,y)|^2\,ds<\infty .
\tag{6}
\]
这里 $\not\nabla$ 是内禀角向导数，不需估计紧化角坐标的二阶变化。

**证明。** 沿 $s$ 的标架可直接按列构造，应用引理 1 的 ODE 及分层，在正测度 $E$ 上可假设嵌入导数与逆有界、像在固定内区，且 $D\Phi L$ 在全尾部同在半径 $\eta$ 的一个小球内。按 $u$ 固定截面，取 $E_u$ 的面积密度点，再用统一密度半径 $1/m$ 分层。在这些点为心的每个小球内，坏集相对面积可预设任意小，球与面积先用固定度量。由一致等价，改用各 $s$ 对应 $\gamma$ 仍成立，常数统一。球面单射半径一致有正下界，由曲率、体积与直径界的标准 Cheeger 单射半径估计得到；因此在小于某一致尺度的极坐标中面积因子与径向距离可比。

固定 $(s,u)$。从上述密度点 $x$ 取 $a=|\chi(x)|$ 大，$h=c/a$。在单位圆上占固定正比例的初速 $w$ 同时满足
\[
 |\chi_x(w,\cdot)|\ge c_0 a,\qquad \exp_x(\ell w)\in E_u\ \text{对某 }\ell\in[h/2,h].
\]
第一项由奇异值分解，第二项用极坐标与坏集小面积，剔去射线后半全落在坏集者。沿对应单位速球面测地线平行移动两个屏向量，首向量即速度，连同 $L,N$ 构成标架。其沿线联络矩阵 $A$ 由 Weingarten 公式是 $\chi(w,\cdot)$ 的固定线性组合加一致有界项，且奇异主项 $D$ 在 $L$ 列上的范数至少 $c_0 a$，沿线 $|D'|\le C|\not\nabla\chi|$。以此标架写 (1)，速度在标架中的分量为常向量。与 (4) 同一论证，比较的只是 $D\Phi L$ 一列，可得
\[
\int_0^h (1+|\not\nabla\chi|+F^2)(\exp_x(rw))\,dr\ge\delta a.
\tag{7}
\]
常数只依赖固定界。具体地，若左端更小，则 $D$ 偏移至多 $C\delta a$，有界项积分 $O(h)$，环境项小于 $C\sqrt{c\delta}$。主项的 $L$ 列在 $\ell\in[h/2,h]$ 时贡献至少 $c_0 c/(2B')$，取 $c$、$\delta$、$\eta$ 小再取 $a$ 大，矛盾。

对固定单位切丛内的初值沿球面测地流参数 $\tau\in[0,1]$，取所有满足密度、幅值和 (7) 的时刻作基点，在 $[\tau,\tau+h]$ 上用引理 2 的一维不交段覆盖。得到这些时刻 $a^2$ 的积分被 $[0,2]$ 上 $C(1+|\not\nabla\chi|+F^2)$ 的积分控制。条件 (7) 可测，不需选择返回时刻 $\ell$。用测地流保持的 Liouville 测度在初值上积分；因每个高幅值密度点至少固定正比例的方向满足 (7)，得到 (3) 的内禀版本。再沿 $s,u$ 积分，由 (5) 得 (6)。对全部可数层重复即得几乎处处陈述。$\square$


## 来自 Luk–Sbierski 特征发展的逐标签下界

以下以 [Luk–Sbierski, 2604.04877](https://arxiv.org/pdf/2604.04877)（LS）§4.1 的**全部**特征假设及其定理估计为上游，取足够多初始导数。不是把这些条件作为一般光滑 Cauchy 数据的已知推论。记其下划线 $u$ 为 $t$，另一个为 $u$；$V=u_{\mathrm{CH}^+}$ 指其紧化的下划线坐标，$V=-e^{-\kappa t}/\kappa$，$\kappa=2\kappa_->0$，$r=dV/dt=e^{-\kappa t}$。在任意紧 $u$ 条带 $I\Subset(-\infty,u_f)$ 与充分大的 $t$，用 LS (4.36)–(4.37) 的角坐标 $y$。记
\[
 \lambda=\Omega^2,\quad L={}^{[2]}e_4=-2\nabla u,\quad N={}^{[2]}e_3=\partial_u,\quad
 Z=\lambda L=\partial_t+r b_{\rm CH},\quad f=\lambda^2\alpha .
\]
$\alpha$ 是 $R(L,\cdot,L,\cdot)$ 型屏张量；符号约定差异仅影响下文的整体正负号。由 LS Theorem 4.35 及 (4.37)，$\lambda\asymp r$，$|b_{\rm CH}|\lesssim1$，屏度量与固定光滑度量一致等价。

**命题 4。** 在上述条带上，对几乎每个 $(u,y)$，
\[
 \int^\infty t^q |f(t,u,y)|^2_\gamma\,dt=\infty,
 \qquad
 \int^0 |\chi(V,u,y)|_\gamma^2\,dV=\infty .
\tag{8}
\]
这里 $q\ge7$ 为 LS 的权指数，与本席初值拓扑中的指数无关。

**第一个断言。** LS Theorem 8.47 的开角域结论本身不够。用下列方式加强其证明。对任一给定面积下界 $m>0$，存在 $c_m>0$ 使自旋 $2$、$l=2$ 的任一谐波线性组合 $H$ 满足
\[
 \int_A |H|^2\ge c_m\|H\|_{L^2(S^2)}^2\qquad(|A|\ge m).
\]
否则单位球紧性给出强 $L^2$ 非零极限，且其在一列面积至少 $m$ 的集合上的平方积分趋零；其零集面积至少 $m$，与极点外实解析性矛盾。旋转或方位相因子不改变此常数。因而 LS (8.33)–(8.34)、(8.43) 后的可积余项给出在 LS 中间超曲面 $\Gamma$ 上，**任意逐 $v_+$ 面积有统一正下界的可测角域族**内 $\int v_+^q|\Omega^4\alpha|^2\,dv_+\,d\omega=\infty$。此处用的是 $L^2$ 三角不等式，未对角平均作点态推断。

令 $B$ 为紧化角坐标中任一正面积 Borel 集，可先缩到单一球面图。LS §8.1.8 的 $\Pi:(t,y)\mapsto(v_+,\vartheta_=)$ 在尾部全 Jacobian 有统一正下界，$\partial_t v_+>0$ 且有统一上界，$v_+\asymp t$，见 (8.20)–(8.23) 和 Lemma 2.27。故对每个充分大的固定 $v_+$，每个 $y$ 唯一定出 $t=t(v_+,y)$，再映到 $\vartheta_=$ 的角 Jacobian 是全 Jacobian 除以 $\partial_t v_+$，故其像面积至少 $c|B|$（坐标取局部一致等价的光滑面积）。应用前段于这些像就得到 LS (8.53) 的左端对 $W_{\rm CH}=B$ 也发散。该式之前的 Grönwall 估计是逐点的，误差 I、II 的加权积分在整个球面与相应区域有限。于是对任意固定 $u\in I$，只在 $B$ 和 $t$ 上积分该逐点估计，即有
\[
 \int^\infty t^q\int_B |f(t,u,y)|^2\,d\mu_\gamma\,dt=\infty .
\]
这里 $t$ 可统一晚到 $\Gamma$ 的起始 $u$ 位于 $I$ 以前。若有限能量标签集有正面积，取其能量有界正面积子集即矛盾。再用 Fubini 得第一个断言。

**上游正则性。** LS Proposition 8.45 第 3、5、7、8 项，Proposition 8.54 第 1 项及 (6.57) 的纯角导数界给出
\[
 |\underline\chi|+|\zeta|+|\eta|+|\underline\eta|+|K_\gamma|\lesssim1,\qquad
 r|\chi|\lesssim t^{-a},\qquad a=\min((q_--3)/2,(q+3)/4)>1,
\]
\[
 \int^\infty r\|\not\nabla\chi\|_{L^1(I\times S^2)}dt<\infty,\qquad
 f,\ \not\nabla_{\partial_t} f\in L^2_t L^\infty_{u,y}.
\tag{9}
\]
更具体地，(6.57) 取 $i=1,j=k=0$ 控制 $\Omega^2\not\nabla$ 作用在奇异的迹与无迹差量，球面 $L^2$ 权为 $t^{(q_--3)/2}$，已足作 $L^1_t$；背景项由 [Dafermos–Luk Appendix A, Proposition A.19](https://arxiv.org/pdf/1710.01722#page=209) 的角导数界，两个球面联络之差由 (6.57) 的度量差项及其角导数控制。最后一个界用 $\partial_t=Z-rb_{\rm CH}$，而 LS Proposition 8.54 同时控制 $f$ 的 $Z$ 导数和角导数。屏张量在时空方向的导数均指投影联络，满足内积微分法则。

**第二个断言。** $L$ 是仿射零梯度。屏 Weingarten 矩阵满足 $\not\nabla_L\chi=-\chi^2\pm\alpha$。固定 $(u,y)$，令 $C=r\chi$，则
\[
 \not\nabla_{\partial_t} C=-\kappa C-(\lambda/r) C^2
                       \pm (r/\lambda)f-r^2\not\nabla_{b_{\rm CH}}\chi .
\tag{10}
\]
对几乎每列，(9) 保证 $f$ 及其协变一阶时间导数平方可积，故 $|f|$ 有界，又 $\int r|\not\nabla\chi|dt<\infty$。若 $\int|\chi|^2dV<\infty$，则 $\int |C|^2/r\,dt<\infty$。用 $t^q f$ 与 (10) 配对，乘导数有统一界的截断函数后沿 $t$ 积分，将 $C$ 的时间导数分部给 $t^q f$ 及截断。各项一致有界，因为
\[
 \int^\infty t^q\big[(|f|+|\not\nabla_{\partial_t}f|)|C|
           +|f||C|^2+|f|r^2|\not\nabla\chi|\big]dt<\infty .
\]
前两项用指数权与 Cauchy–Schwarz，末项用 $\sup t^q r<\infty$。由 $r/\lambda\asymp1$ 得 $\int^\infty t^q|f|^2dt<\infty$，矛盾。这里无需对 $\lambda/r$ 求导。$\square$

**推论 5。** LS 条带上，任意候选连续非退化、联络局部 $L^2$ 延拓都不能使引理 1 的有界回返截面成立，亦不能有正测度标签族的无限次有界回返。事实上 (9) 给 (5)，且在固定角坐标沿 $V$ 屏平移标架。由 $\partial_V=(\lambda/r)L-b_{\rm CH}$、$\nabla_LL=0$、$\nabla_LN$ 只含有界挠率项及角向 Weingarten 公式，标架的 $A_V$ 至多 $C(1+|\chi|)$，沿列可积。用引理 3 与命题 4 即得。此为无延拓对称性假设的必要条件。


## 从候选图下观察者到有界截面

**推论 6。** 取候选延拓内的预紧图下坐标柱 $(\tau,z)$，$\partial_\tau$ 一致未来类时，$z$ 属于有界开集，$\tau_0<\tau<F_0(z)$。若正三维测度的 $z$ 的竖线终段位于上述 LS 条带，且 $V\uparrow0$，则该候选延拓不可能有局部平方可积联络。可数个这样的条带也同样排除。

**证明。** 下述估计与 [Li §2](https://hexagonmath.org/pdf/2612.01346v1#page=4) 的双光学动量估计同类。将 $\partial_\tau$ 单位化成 $T$，沿固有时 $\sigma$ 其加速度 $A=\nabla_T T$ 的静止系范数至多 $C|\widetilde\Gamma|$，故几乎每条竖线加速度可积。记
\[
 p=-g(T,L)=2T(u),\quad h=-g(T,N)=2(\lambda/r) T(V),\quad
 T=(hL+pN)/2+w,\quad |w|^2=ph-1 .
\]
由 $\nabla_LL=0$、$\nabla_NN=(\partial_u\log\lambda)N$、两混合零向联络的屏分量有界、(9) 及角向 Weingarten 公式，
\[
 \left|\tfrac d{d\sigma}\log(p+h)\right|
 \le C\big(|A|+p+h+|\chi|h\big).
\]
其中 $\partial_u\log\lambda$ 由 LS (6.57) 及球面 Sobolev 控制的 $\underline\omega$ 型项给出，在紧 $u$ 带有界。奇异项的估计仅用 $|\chi(w,w)|/(p+h)\le|\chi|h$。右端沿尾部可积，因为 $\int |\chi|h\,d\sigma\lesssim\int^\infty t^{-a}dt$。故 $p,h$ 有界且远离零，$w$ 有界。竖线速度在参考坐标中有界，$\partial_\tau V$ 有界且远离零。两图度量及逆有界、同一单位类时向量在两图分量有界，故坐标变换导数及逆有界（在 $g+2T^\flat\otimes T^\flat$ 正定度量下比较范数）。

取可数分层使这些界、内区以及公共 $V$ 尾段一致，保留正测度竖线族。固定 $V$ 的截面，以 $z$ 映到该竖线交点的 $(u,y)$。单射来自坐标单射与 $V$ 严格单调，全坐标变换行列式绝对值与 $1$ 可比，故截面行列式大小为全行列式绝对值除以 $\partial_\tau V$，亦有正下界。用局部隐函数定理及面积公式得引理 1 的截面假设（有限角图可抽取一图和子序列），与推论 5 矛盾。$\square$

**量词警告。** LS Theorem 1.2(3) 的 Lipschitz 版本只需一条共同终止的类时测地线。推论 6 要求正测度竖线族。任何连续延拓中未来图下局部存在竖线柱，不保证该柱的正测度终段进入特定 LS 条带。LS 自身另有光滑人工边 $H_q$，不能从该局部解直接宣称整个时空不可延拓。尤其不能偷换为全体光滑渐近平坦初值的泛型定理。


## 从单一锚定曲线取得正测度观察者族

本节补上推论 6 在 LS 局部问题中所需的正测度步骤。使用相交两张零超曲面有相反取向这一事实。以下估计的球面等周改进由本题负责人提出。

**引理 7（有向行列式）。** 在三维球 $B_R(0)$ 上，$F,G$ 一致 $L$-Lipschitz，值域为 $\mathbb R^3$，两者在开集 $D$ 外相等，$0\in\overline D$。若
\[
 \det DG-\det DF\ge c\,{\bf1}_D\quad\text{a.e.},\quad c>0,
\]
则 $|D\cap B_r|\ge c' r^3$ 对 $0<r<R$ 成立，$c'$ 只依赖 $c,L$。反号亦同。

**证明。** 分行作望远镜和，用 $\operatorname{div}(\nabla f\times\nabla g)=0$，
$\det DG-\det DF=\operatorname{div}X$，$|X|\le C L^2 |G-F|$。分布恒等式可由光滑逼近直接验证。取 $w(r)=|D\cap B_r|$，用径向截断对几乎处处 $r$ 得
\[
 cw(r)\le C L^2\int_{\partial B_r\cap D}|G-F|,
 \qquad w'(r)=\mathcal H^2(\partial B_r\cap D).
\]
若球面有补点，每个 $z\in\partial B_r\cap D$ 到该球面补集的欧氏距离 $\rho$ 满足 $\pi\rho^2\le w'(r)$，因对应球冠在 $D$ 中；$|G-F|(z)\le 2L\rho$。若整球面在 $D$ 中，直接用 $w\le4\pi r^3/3$。故总有 $w\le C w'^{3/2}$。开集的闭包含中心，所以每个半径 $w>0$；积分 $(w^{1/3})'\ge c''$ 得结论。$\square$

**引理 8（向过去的可用初柱）。** 设原时空含开子域
\[
 \mathcal P=\{u<b_1,\ t>C_R-u,\ y\in S^2\},
 \qquad S=\{t=C_R-u,\ u<b_1\}
\]
及其光滑下边 $S$。光学变量 $u,t$ 沿未来类时曲线严格增加；$S$ 类空，且其 $u\le b_2$ 部分对每个 $b_2<b_1$ 向 $u\to-\infty$ 完备。设有未来因果尾曲线 $\gamma$ 位于 $\mathcal P$，$u\to u_0<b_1,\ t\to\infty$，其在某连续非退化真延拓中有边界极限 $p$。在以 $p$ 为原点、竖线一致类时的锥可控坐标 $(\tau,z)$ 内，存在 $\tau_0<0$ 使 $(\tau_0,0)$ 落在 $\mathcal P$ 的像内，且对所有充分晚的 $\gamma(\tau)=(\tau,z(\tau))$，竖段
\[
 \{(\sigma,z(\tau)):\tau_0\le\sigma\le\tau\}
\]
都在 $\mathcal P$ 的像内。时间取向按 $\gamma$ 选择。此结论不假设 $p$ 原已是光滑类时曲线穿出的图点。

**证明。** 缩小图，$z(\tau)$ 为 Lipschitz，$\tau\uparrow0$。从每个 $\gamma(\tau)$ 沿竖线向过去，止于首次遇 $S$ 或较低固定图底 $\tau_-<0$，记其高度 $h(\tau)$。未到 $S$ 时不会先失去原坐标。事实上固定起点后，$u,t$ 递减且 $u+t\ge C_R$，因而二者均在有界区间，$u\le b_2<b_1$，角球紧；极限如非下边只会落在 $\mathcal P$ 内。取 $b_2$ 使晚期起点满足该上界。

在 $h>\tau_-$ 处，横截相交及此前紧竖段使 $h$ 局部为一张类空图在 $z(\tau)$ 上的值，Lipschitz 常数由锥界统一控制。任一连续分支向其有限参数端点取极限，若高度极限高于图底，则所提升的 $S$ 上曲线对诱导黎曼度量长度有限，因图内系数有界和统一斜率界。向过去完备性与 $u\le b_2$ 保证极限仍在 $S$。若参数端点仍在 $\gamma$ 内部，首次相交也必须为该极限。更高的相交会由横截性和紧先行竖段延续到附近；更低的相交或无相交会使该极限点已在 $\mathcal P$ 内，皆矛盾。于是 $h$ 在整个尾段统一 Lipschitz（每个高于底部的分支只能连续接到底部）。若 $\lim h=0$，同一提升给 $p\in S$，矛盾。

故可选 $\tau_0$ 及 $d>0$，使 $[\tau_0-d,\tau_0+d]$ 在所有晚期竖段内部。还需排除 $(\tau_0,z(\tau))$ 在原坐标中逃逸。固定充分晚的 $\tau_*<0$，用 $[\tau_*,\tau]$ 上的投影路径 $z(\cdot)$，在高度差 $d$ 内缓速正向或反向走完它。因其 Lipschitz 且剩余参数长可任意小，这给出完全在上述竖段中的两条未来类时路径，分别从 $(\tau_0-d,z(\tau_*))$ 到 $(\tau_0,z(\tau))$ 和由后者到 $(\tau_0+d,z(\tau_*))$。于是中间点的两光学变量都夹在两固定内点的相应值间，且与下边保持裕量。紧性给出 $(\tau_0,0)$ 在 $\mathcal P$ 内。$\square$

**引理 9（两张零面的截断）。** 延续引理 8，在任意紧 $u$ 条带假设
\[
 g=-2a(du\otimes dV+dV\otimes du)+
 \gamma_{AB}(dy^A-b^A dV)(dy^B-b^B dV),\qquad V=V(t)\uparrow0
\tag{11}
\]
光滑内侧且连续非退化至 $V=0$，其中 $a>0$，$\gamma$ 正定，$b$ 有界。设在每张固定 $u$ 的零面上 $\int^0\sup_y|\chi|\,dV<\infty$，$\chi$ 取 $L=a^{-1}(\partial_V+b^A\partial_A)$ 的角向第二基本形式。那么在引理 8 的候选坐标图中有正三维测度的竖线族，始于 $\tau_0$，终段处于某紧 $u$ 条带并满足 $V\uparrow0$。

**证明。** 选常数 $b_0$ 满足 $u_0<b_0<b_1$，仍以 $b$ 记角移。缩小 $z$ 球使起始平面 $\tau_0$ 落在 $\mathcal P$，$u<b_0$，且 $V$ 一致远离零。这可行，因为引理 8 的竖段上 $u$ 均不超过晚期 $\gamma$ 的 $u$。沿紧球上竖线向未来，在 $u=b_0$ 或 $V=-\epsilon$ 两者先到处截断，记高度 $\tau_\epsilon(z)$。先允许在图内固定上限 $\tau_+>0$ 截断。固定 $\epsilon>0$ 时，在遇到这两个面以前 $u,t$ 都被控制且与下边有距，因此竖线不会先离开 $\mathcal P$。

截面是两个光滑零图及常数帽的局部最小值。即使在交界处也可局部应用隐函数定理，因为竖线横截两零面，交界前的竖段紧且各光学量严格单调。锥界给统一 Lipschitz 常数。由引理 8，对于每个小 $\epsilon$，所有充分晚的投影 $z(\tau)$ 都在 $V=-\epsilon$ 先到的开集 $D_\epsilon$ 内，且 $\tau_\epsilon(z(\tau))\le\tau$。于是 $0\in\overline{D_\epsilon}$，$\tau_\epsilon(0)\le0$，可取共同球使上限帽永不触发。所有截面都处在固定紧 $u$ 条带。

**角坐标选择。** 在 $u=b_0$ 沿 $K=\partial_V+b^A\partial_A$ 输运球面标签 $Y$，使 $KY=0$，以一个固定负 $V$ 截面的球面为标准；再令 $Y(V,y)$ 与 $u$ 无关。沿输运流拉回的角度量满足 $\mathcal L_K\gamma=2a\chi$ 在屏切向上的恒等式，故由假设与 Grönwall 得 $D_yY$ 及其逆一致有界；$\partial_V Y=-D_yY\,b(b_0,V,y)$ 亦有界。所需标准截面可取在所有起始 $V$ 值之前而仍在 $u=b_0$ 的 $\mathcal P$ 内，因为 $t>C_R-u>C_R-b_0$，并已缩至紧起始球。

令 $G_\epsilon(z)=(\tau_\epsilon(z),Y_\epsilon(z))$ 为截面高度与输运标签。$Y_\epsilon$ 在 $u=b_0$ 分支沿零核不变，在 $V=-\epsilon$ 分支也沿 $\partial_u$ 不变，两支取值一致于交界。故该图的 $Y_\epsilon$ 导数统一有界：对任一切向量 $X$，$|dY(X)|\le C\sqrt{g(X,X)}$，而图斜率有界。跨接仍 Lipschitz，例如在小邻域内用两光滑分支，跨支时沿直线取中间交点。$G_\epsilon$ 一致收敛至 Lipschitz 映射 $F$，因为若在同一竖线上两次截断不同，期间 $\Delta V\le\max(\epsilon,\epsilon')$，$\Delta u\le C$，由 (11) 和竖线一致类时，
\[
 |\Delta\tau|+\operatorname{length}_{S^2}(y)
 \le C\big(\sqrt{\Delta u\,\Delta V}+\Delta V\big).
\]
因此可再缩共同球和 $\epsilon$ 的上界，使所有 $Y_\epsilon$ 都在一个固定的有向球面坐标片内，视作 $\mathbb R^2$ 值映射。

**反向行列式。** 在 $u=b_0$ 分支，用有向体积 $du\wedge d\tau\wedge dY^1\wedge dY^2$，在 $V=-\epsilon$ 分支用 $dV\wedge d\tau\wedge dY^1\wedge dY^2$。若 $J=\det\partial(u,V,y)/\partial(\tau,z)$，则两分支上分别有
\[
 \det DG_\epsilon=
 J\det(D_yY)\,\frac{K\tau}{\partial_\tau u},\qquad
 \det DG_\epsilon=
 -J\det(D_yY)\,\frac{\partial_u\tau}{\partial_\tau V}.
\tag{12}
\]
局部角图均取同一取向。两分式为正且与 $1$ 可比，因为
$2a\,\partial_\tau u=-g(\partial_\tau,K)$、$2a\,\partial_\tau V=-g(\partial_\tau,\partial_u)$，对未来零向量 $X$ 有 $-g(\partial_\tau,X)\asymp d\tau(X)$。体积密度比较控制 $|J|$ 及其倒数，故两支行列式符号相反，绝对值均有统一正下界。交界是一张二维面在三维上的光滑投影，零测。

若所求竖线族为零测，则对几乎处处 $z$，先到 $u=b_0$ 且其 $V<0$，因始终先到 $V=-\epsilon$ 的竖线即给出所求族。此时 $F$ 在这些点附近局部等于 $u=b_0$ 的分支，故行列式满足第一种取向。$G_\epsilon=F$ 在 $D_\epsilon$ 外，$D_\epsilon$ 内行列式取反向。引理 7 得每个固定小球内 $D_\epsilon$ 的体积一致有正下界，反于 $\epsilon\downarrow0$ 时这些开集递减至零测集。$\square$


## 本席最强局部结论

**定理 10（LS 条件下单锚定的局部 $W^{1,2}$ 障碍）。** 在 LS [§4.1](https://arxiv.org/pdf/2604.04877#page=32) 的真空特征初值假设下，取该文 Theorem 1.2 的小参数、导数阶数和区域。任何含有其蓝移区的光滑原时空，不能等距开嵌入连续非退化、联络局部平方可积的时空，使得一条未来因果曲线最终在该区域中、$t\to\infty$、$u\to u_0<u_f$，并在候选时空中有原像之外的极限。特别是 LS Theorem 1.2(3) 同一锚定类时测地线的结论在此正则性下成立。

**证明。** 选 $u_0<b_0<b_1<u_f$，并在引理 8 使用比 LS 的 $C_R$ 稍大的任意固定 $C_*> \max(C_R,1+b_1)$，使下边严格在已知区内。由 LS §4.2.2、(4.13)、(4.34)，整片 $\{u<b_1,t>C_*-u\}$ 及下边可用。在下边诱导度量至少 $4\Omega^2 du^2$，而 $\Omega^2$ 在 $u+t=C_*$ 有一致正下界，由 LS (6.29) 的 Kerr 相对比较及 [Dafermos–Luk Proposition A.15](https://arxiv.org/pdf/1710.01722)；在有界 $u$ 范围角球紧。因此下边所需方向完备。按 (4.36)–(4.37)，式 (11) 取 $a=\lambda/r$，引理 9 的可积性由 (9)。合并引理 8、9 和推论 6 矛盾。$\square$

引理 8 的向过去完备性不可随意删去。有限零矩形中一整面可能压到角点，[Cameron–Sbierski §3.3](https://arxiv.org/pdf/2609.05167) 的角点例说明，仅凭一条共终曲线和参考规范下的联络发散并不够。引理 9 没有主张两种延拓在边界上同胚。

**截至 14:39（UTC+8）。** 单锚定障碍已形成候选，后续核验并研究全题所缺步骤。上游 LS 的全部特征假设、光滑初值泛型能否给出这些假设、所有可能的不可预测出口能否由这些局部区域覆盖，是不同问题。


## 加强：局部 Sobolev 阈值

**负向。** 定理 10 实际排除每个 $p>1$ 的连续 $W^{1,p}_{\rm loc}$ 延拓。只需考虑 $1<p<2$。引理 1、推论 6 只用沿线 $L^1$。引理 3 中 (7) 改为
\[
 \int_0^h(1+|\not\nabla\chi|+F^p)\,dr\ge\delta a^{p-1}.
\]
若失败，$a\ge1$ 保证变差小于 $C\delta a$，环境积分至多 $c^{1-1/p}\delta^{1/p}$。覆盖以 $ha^p=c a^{p-1}$ 计费。得到回返标签上 $\int|\chi|^p dV<\infty$。反之在 (10) 中，这会给出 $\int |C|^p r^{1-p}dt<\infty$，因 $C$ 有界也有 $\int |C|^2 r^{1-p}dt<\infty$。任一严格正的指数权足以作同一分部估计，矛盾。

**正向。** LS 的特征发展本身在任一相对紧的开视界条带可作连续非退化 $W^{1,1}_{\rm loc}$ 延拓。以下给出换规范的论证以避免要求紧化坐标内移项或 lapse 的横向导数可积。

在条带末段设 $K=\partial_V+b$，则 $K=aL$，$N=\partial_u$。记 $W=[N,K]$，它切于球面。除 (9) 外用
\[
 \int^0\sup_{u,y}(|\chi|+|\not\nabla\chi|)dV<\infty,\qquad
 |W|+|\not\nabla W|+|\not\nabla_N W|\le C ,
\tag{13}
\]
\[
 |N a|+|N^2a|+|\not\nabla a|+|\not\nabla^2 a|+|\not\nabla Na|\le C .
\tag{14}
\]
这些界在足够高导数的 LS 假设下来自 (6.57) 与球面 Sobolev (6.33)。第一项对奇异的迹和无迹量取至三阶角导数；$W=a(\not\nabla_N L-\not\nabla_LN)$，括号是挠率项；$a=\Omega^2/r$，$N r=\not\nabla r=0$，$N\log\Omega$ 是有界的对侧零向联络，$\not\nabla\log\Omega$ 由挠率控制。只需 (6.57) 中有界组的一次 $N$、角向一阶及球面嵌入所需导数。背景量用光滑 Kerr 在紧条带的对应界。此处与 (9) 一样取整个条带，不延伸到 $u=-\infty$。

固定晚期 $V_0<0$，沿 $K$ 将初始角标签 $\vartheta$ 输送，现坐标向量 $\partial_V=K,\ \partial_u=N+B$，其中 $B$ 切于球面。以下角指标与 $\gamma$ 均在新标签下。由
\[
 \partial_V\gamma=2a\chi,\qquad \partial_V B^A=W^A
\]
先得 $\gamma$ 与固定度量一致等价，$\gamma,B$ 一致连续延至 $V=0$。再由黎曼度量联络变分公式 $\partial_V\Gamma(\gamma)=\gamma^{-1}*\not\nabla(a\chi)$ 及 (13) 控制角向 Christoffel，从而控制 $\partial_\vartheta\gamma$ 与 $\partial_\vartheta W$；积分后 $\partial_\vartheta B$ 有界。此时
\[
 \partial_u\gamma=2\underline\chi+\mathcal L_B\gamma,\qquad
 (\partial_u W)^A=[N,W]^A+[B,W]^A
\]
均有界，后一式用 $[N,W]=\not\nabla_NW-\not\nabla_W N$ 的屏表示。由 $\partial_V B^A=W^A$ 再得 $\partial_u B$ 有界。由 (14)、$\partial_u=N+B$ 与已得的角联络、$B$ 的一阶界知 $a$ 关于 $(u,\vartheta)$ 的一、二阶坐标导数有界；混合项可先对 $\partial_u a=Na+B(a)$ 取角导数。这里所有界均局部使用球面光滑图。

取新横向坐标
\[
 x=-\int_V^0 a(u,\xi,\vartheta)d\xi .
\]
该写法虽有端点积分，若只知有限阶导数界，不能直接断定换图在内部光滑。为保留光滑嵌入，实际使用
\[
 X=\int_{V_0}^V a(u,\xi,\vartheta)d\xi,\qquad
 X_*(u,\vartheta)=\int_{V_0}^0 a(u,\xi,\vartheta)d\xi .
\]
则 $X_V=a\asymp1$，$X$ 在内部光滑，$X_*$ 至少 Lipschitz。$dV=a^{-1}(dX-X_u du-X_A d\vartheta^A)$，代入 (11) 在输运标签中的形式，第一项的 $a$ 完全消除，屏项为 $\gamma_{AB}(d\vartheta^A+B^Adu)(d\vartheta^B+B^Bdu)$。系数只含 $\gamma,B,X_u,X_A$，这些量一致连续延至 $X=X_*$，且一阶弱导数局部可积；对后两项用 (14) 的换图版本，对前两项用 (13) 与各方向界。行列式在此图等于 $-4\det\gamma$，保持非退化。

在 $X>X_*$ 一侧按 $X\mapsto2X_*(u,\vartheta)-X$ 镜映**系数**。这是 Lipschitz 图上的标准 $W^{1,1}$ 延拓，内外同迹，连续且保持 Lorentz 符号；仅需一张局部角图。新图用 $(X,u,\vartheta)$ 作光滑坐标，按内侧光滑换图粘贴原发展。LS 原区域内 $V\to0$ 且 $u$ 留在紧条带的序列无内部极限，故粘贴 Hausdorff。这只给出局部延拓，不对外侧强加真空方程。于是以该单锚定方式看，LS 发展的局部阈值恰在 $p=1$。


## 第二种旋转真空输入的负向判据

另检 [Gurriaran, 2603.17911](https://arxiv.org/pdf/2603.17911)（下称 G）。其 Theorem 4.6.5 假设的是给定黑洞内部截面上的近 Kerr、非线性 Price 型估计及非零的 $(Q_{-2},Q_{-1},Q_1,Q_2)$，和 LS 的入射假设不同。这里给出对 G 的应用论证，沿用其全部假设与估计，仅论 $1<p\le2$ 的负向。需要 G Proposition 6.2.19 的至少一阶角导数估计。

把 G 的两个双零变量记作 $u,t$，其中 $t$ 表示趋于 $+\infty$ 的下划线变量，$V=u_{\rm CH}$，$r=dV/dt=e^{-|\kappa_-|t}$ 为紧化因子；Kerr 半径另记作 $r_K$。定理 4.6.3 的区域正是引理 8 所需，(3.3.23)、(6.2.18) 在固定 $u+t=C_*>C_R$ 给出下边完备性。由 G §6.2.7 和 Proposition 6.2.19 得 (11)、(5)、(9) 的联络部分，$r(|\chi|+|\not\nabla\chi|)\lesssim_I r+t^{-2-\delta/3}$；屏联络与挠率按 (6.2.18) 有界。因而只须重证
$\int|\chi|^p dV=\infty$ 对几乎每标签。G 没有必要给出 $f=\Omega^4\alpha$ 的横向导数估计，下面直接对其显式主项作测试。这里 $\alpha,\chi$ 在 G 的双零标架中。

固定任意紧条带中的 $u$。若有限能量标签有正面积，则有正面积集 $B$ 使 $\int|\chi|^p dV$ 一致有界。仍以 $y$ 表示固定的紧化角标签。由 (10)，对任意屏对偶张量 $P(t,y)$，若 $P,\not\nabla_{\partial_t}P$ 在 $B$ 上有统一的多项式界，则
\[
 \left|
 \int_B\int_T^{T+1}\eta(t-T)t^6(r/\lambda)\langle P,f\rangle \,dt\,d\mu_0(y)
 \right|\xrightarrow[T\to\infty]{} 0
\tag{15}
\]
这里取意为括号内绝对值随 $T\to\infty$ 趋零，$\eta\ge0$ 为任意非零紧支光滑窗，支集在 $(0,1)$，$\mu_0$ 是固定光滑面积。事实来自把 $\not\nabla_{\partial_t} C$ 分部给测试，$\int |C|^2 r^{1-p}dt$ 一致有界，(10) 末项有指数小量。若 G 的零对归一化相差常数，则 (10) 仅改变固定非零系数。

**选择测试。** G 的中间图为 $u_\Gamma(t)=t^\gamma-t$。在其上由 (9.2.5) 有
\[
 \|f-\psi\|_{L^2(S)}\lesssim t^{-6-\delta/3}.
\]
以该图上的 Kerr 角 $(\theta,\varphi_+)$ 和 G 的 $q_K=r_K+i a_{\rm Kerr}\cos\theta$，记
\[
 H(t,y)=\frac{\sin^2\theta}{q_K^2}
 \sum_{|m|\le2} Q_m A_m(r_-)\,Y^{+2}_{m,2}(\cos\theta)e^{im\varphi_+},
\quad
 X_0=\left(1-\frac{M a_{\rm Kerr}^2 r_-\sin^2\theta}{(r_-^2+a_{\rm Kerr}^2)^2}\right)\partial_{\varphi_*}.
\]
$X_0$ 用实际双零角变量所对应的 Kerr $\theta$。在任一避开两极的紧角带上，G (9.2.24)–(9.2.29) 的计算给
\[
 t^6(\psi+i{*}\psi)(X_0,X_0)
      =-4\sqrt6\, W_K(t/t'_K)^6 H+o(1)
\tag{16}
\]
一致成立，$t'_K$ 为 G 的 Kerr advanced 坐标。这里关键是用 (9.2.25) 直接以 $X_0$ 代替 $\widetilde X$，误差 $O(\Omega_K^2)$，无需 G (9.2.28) 的额外角变换。因而没有固定的 $O(|u_f|^{-1})$ 余量。另两误差来自 $|u_\Gamma|^{-2-\delta/3}$ 与 $r_K-r_-=o(1)$。$W_K$ 与 $t/t'_K$ 一致正且有界。

每个 $t$ 在 $u_\Gamma$ 截面，$y\mapsto(\theta,\varphi_+)$ 的面积 Jacobian 和倒数一致有界。第一步由 G (6.2.28) 和 DL §16 的角换图界，第二步由 G (3.3.19)–(3.3.23)，尤其 $\partial_{\theta_*}\theta\asymp1$、$\sin\theta\asymp\sin\theta_*$，$\varphi_+-\varphi_*$ 与 $\varphi_*$ 无关。取光滑截断 $\xi(\theta)\ge0$ 支持在避开两极（亦可避开赤道）的角带，去掉的面积足够小，使 $B$ 的像在 $\xi=1$ 区仍有统一正面积。非零条件及 G (4.1.2)、(9.2.36) 后的非消失说明，$H$ 中的角谐波和不是零函数。用命题 4 的有限维论证，
$\int_B \xi |H|^2d\mu_0\gtrsim_B1$。
在 $\Gamma$ 上取实线性测试
\[
 P_\Gamma(A)=-\xi\operatorname{Re}\big[\bar H(A+i{*}A)(X_0,X_0)\big].
\]
从 $\Gamma$ 沿 $N=\partial_u$ 对屏对偶束平行移动到选定 $u$，得 $P$。记 $d=h_{\mathrm{tr}\underline\chi}$ 为 G (9.1.4) 的正因子。由 (9.1.5) 的逐点界，
\[
 t^6 P(f)(t,u,y)
 = (d_\Gamma/d_u)t^6 P_\Gamma(f_\Gamma)(t,y)+O_I(t^{-2\delta/3}).
\]
关键是保留平行输运及正标量因子，不以固定精度 Kerr 张量取代它们。于是由 (16) 及 (9.2.5)，左端乘任一上下有界的正权（且远离零）后在 $B$ 上积分，充分晚时仍有统一正下界。

**测试导数。** 在 $\Gamma$ 上沿固定 $y$ 的 $t$ 导数，$P_\Gamma$ 的投影协变导数至多多项式增长。确切地，原双零角坐标的速度为 $b(u_f,t,\cdot)$，有界；$u'_\Gamma=O(1)$。G (3.3.21) 使 $r_K$ 的各有关导数有 $\Delta$ 因子，抵消 $\varphi_+$ 中 tortoise 方位移项的 $O(\Delta^{-1})$ 导数；(3.3.21) 后的 $h$ 的角导数即使只用积分长度估计也至多 $O(1+t)$。故在截断角带 $H$ 和标量系数符合要求。对 $\partial_{\varphi_*}$，沿 $N$ 的屏导数由 $\underline\chi$ 控制，沿 $Z=\Omega^2L$ 由 $\Omega^2\chi$ 和角移项的一阶角导数控制，角向导数由 G Proposition 6.2.19 的度量差估计及 Kerr 角图界控制。屏 Hodge 星平行。

在 $u_\Gamma(t)\le u'\le u$ 上，固定 $y$ 的 $\partial_t$ 与 $N$ 对易，且 $\partial_t=Z+O(\Omega^2)$，误差是角向量。这是因为 $b(u',t)-b(u_f,t)$ 由 (3.3.13) 积分，挠率有界且 $\Omega^2\asymp e^{-|\kappa_-|(u'+t)}$。屏投影联络的曲率在 $(N,\partial_t)$ 上一致有界。其时空曲率项只含 $\Omega^2$ 乘 $(\rho,{}^*\rho,\underline\beta)$ 型分量，由 (6.2.18) 有界；投影修正为两个屏投影导数的乘积，$N$ 方向有界，$\partial_t$ 方向至多 $C\Omega^2(1+|\chi|+|\underline\chi|)$，亦有界。这些界在角截断外可不使用，因为零初始测试沿 $N$ 仍为零。故交换平行输运和时间导数，仅累积 $O(t)$ 误差，$\not\nabla_{\partial_t}P$ 满足 (15)。取正权 $r/\lambda$ 后下界与 (15) 矛盾。

据此在 G 的上述输入下同样得到定理 10 的单锚定负向结论。此项应用用到 G 的显式 Kerr 主项和若干标架公式，核对负担大于 LS 版本；主结论定理 10 不依赖此应用。


## 特征数据的非空性与相对泛型候选

这里的参数是特征初值，不是题卡的完备渐近平坦 Cauchy 初值。以下给出产生 LS (4.1)–(4.6) 的具体办法，特别注意其 (4.4) 也约束高阶横向导数，单独指定视界波形还不够。

**命题 11。** 固定 $0<|a_{\rm Kerr}|<M$。在 LS 事件面规范中，存在含任意小非零扰动的光滑双特征数据族，满足 LS §4.1 全部条件，取 $q=7$。在下述参数空间内，所取非轴对称尾项系数非零是开稠密条件。

**规范与自由资料。** 此段以 $v$ 记 LS 事件面上的下划线 $u$（区别于 Kerr 的 $v_+$），取 $\rho=-2s$，将角 $\varphi_*$ 换为共转角 $\varphi_*-\omega v$，$\omega=a_{\rm Kerr}/(M r_+)\ne0$。LS (4.10) 在这些变量下为
\[
 g=2\,dv\,d\rho+F\,dv^2+2H_A\,dv\,dx^A+h_{AB}\,dx^A dx^B,
 \quad (F,H)|_{\rho=0}=0,\quad F_\rho|_{\rho=0}=-2k,
\]
其中 $k=2\kappa_+>0$，即 $D_{\partial_v}\partial_v=k\partial_v$。$h_j,H_j,F_j$ 记在 $\rho=0$ 的 $j$ 阶横向导数，不除阶乘。令 $h_*$ 是同一坐标的 Kerr 事件面度量。下面的 $O_\infty(v^{-d})$ 表示任一固定有限阶的 $v$、角导数均有此量级，不承诺求导增益。小量常数仅需在 LS 所需的有限高阶控制。

取 $m_0\in\{-2,-1,1,2\}$。在非共转的视界角坐标下选实 $h_*$-无迹对称张量 $T$，只含方位模数 $\pm m_0$，稍后精确给出。将 $T$ 拉回共转坐标为 $T_v$，其两模沿 $v$ 的频率分别为 $\pm m_0\omega$。取事件面度量
\[
 h_0=e^{2w}h_* \exp\big(v^{-4}h_*^{-1}T_v+D(v,x)\big),
 \qquad D=O_\infty(v^{-6})
\]
其中 $D$ 为任意小光滑无迹自伴场。取 $\vartheta=\frac12\operatorname{tr}_{h_0}\dot h_0=2\dot w$，$B=\dot h_0/2$，点表示共转导数。Raychaudhuri 方程
\[
 \dot\vartheta-k\vartheta=-\tfrac12\vartheta^2-|B^{\rm tf}|^2
\]
以 $\vartheta(\infty)=w(\infty)=0$ 求解。右侧无迹范数由共形数据决定，为 $O_\infty(v^{-8})$，故
$\vartheta(v)=\int_v^\infty e^{-k(z-v)}(\vartheta^2/2+|B^{\rm tf}|^2)(z)\,dz$
在小加权球收缩，$\vartheta=O_\infty(v^{-8}),\ w=O_\infty(v^{-7})$。高阶界由微分方程或微分积分式归纳。由 $\operatorname{Ric}_{vA}=0$ 在事件面上得
\[
 \dot H_{1A}+\vartheta H_{1A}
 =2\,\operatorname{div}_{h_0} B_A-2\partial_A\vartheta .
\tag{17}
\]
取 $H_1$ 末值为 Kerr 值。右侧首项为 $\operatorname{div}_{h_*}\partial_v(v^{-4}T_v)$，非线性余项 $O_\infty(v^{-8})$，自由余项 $O_\infty(v^{-6})$。积分得 $H_1-H_{1,K}=v^{-4}\operatorname{div}_{h_*}T_v+O_\infty(v^{-5})$。

在横向特征面 $v=1$ 取任意充分近 Kerr 的光滑共形数据，与角点 $h_0(1)$ 配合；例如在固定小段以平滑截断将角点共形差补入 Kerr 的共形数据，再加角点为零的小自由场。取近 Kerr 的角点横向膨胀，用该面仿射 Raychaudhuri 解面积因子。角点挠率由 (17) 解出的 $H_1(1)$ 指定，因为高斯零坐标中 $D_A\partial_v$ 的 $\partial_v$ 系数为 $-H_{1A}/2$。这正是两张特征面的自由资料，可参见 [Luk, 1107.0898，Definitions 1–2 及其后](https://arxiv.org/pdf/1107.0898#page=7) 的归一化。事件面如改为仿射参数只需常数初值归一化后使用 $d\lambda/dv=e^{k(v-1)}$。对任一有限事件面段可用该文的光滑特征局部存在，按横向仿射零测地线恢复上述规范；下面只需要两面上的光滑 jet，不要求这些局部解已有统一的内区宽度。角点附近及固定横向小段上的有限阶导数随这些小扰动趋于 Kerr，亦可由互换两面的约束传输直接得到。

**横向导数。** 对每个固定 $j$，各度量 jet 与 Kerr 之差均为
\[
 v^{-4} U_{j,v}(x)+O_\infty(v^{-5}),
\tag{18}
\]
其中 $U_{j,v}$ 为一个只含 $\pm m_0$ 模的固定张量的共转拉回。首项对 $T$ 实线性。为核对这一点，写
$g^{v\rho}=1,\ g^{\rho\rho}=d=-F+|H|_h^2,\ g^{\rho A}=-H^A,\ g^{AB}=h^{AB}$。其余逆度量分量为零。用
\[
 R_{\mu\nu}=\tfrac12 g^{\sigma\tau}
 (\partial_{\sigma\mu}g_{\tau\nu}+\partial_{\sigma\nu}g_{\tau\mu}
 -\partial_{\sigma\tau}g_{\mu\nu}-\partial_{\mu\nu}g_{\sigma\tau})
 +Q(g^{-1},\partial g)
\]
（$Q$ 对一阶导数二次）。当 $j\ge2$ 时，$\partial_\rho^{j-2}R_{\rho A}=0$ 与 $\partial_\rho^{j-2}R_{\rho v}=0$ 先解出 $H_j/2,F_j/2$，其余各项至多含 $j-1$ 阶 jet 的切向导数，因 $H(0)=0$ 消去 $H^B\partial_\rho^2 h_{AB}$ 和 $H^B\partial_\rho^2 H_B$ 的最高项。

继而 $\partial_\rho^{j-1} R_{AB}=0$ 对每个 $j\ge1$ 是
\[
 (\partial_v+j k)h_j=\mathcal L(h_0,\dot h_0)h_j+S_j,\qquad
 \mathcal L=O_\infty(v^{-4}),
\tag{19}
\]
其中 $S_j$ 只含已知项。具体地 $-\partial_{v\rho}h$ 给时间导数，$-d\partial_\rho^2 h/2$ 贡献 $-(j-1)k h_j$；余下同阶 $h_j$ 系数由一阶部分在 $\rho=0$ 对 $\partial_\rho h$ 的偏导给出。在 $\rho=0$，$\Gamma^v_{AB}=-h_{1AB}/2$，$\Gamma^\rho_{AB}=-\dot h_{0AB}/2$，$\Gamma^C_{vA}=B^C_A$，$\Gamma^C_{\rho A}=h_1{}^C_A/2$，$\partial_\rho\Gamma^\rho_{AB}$ 给 $-k h_{1AB}$；其余含 $h_1$ 的乘积都同时含 $\dot h_0$，这也核实 $j=1$ 的线性。$F_j,H_j$ 是已知，故传输三角化。由轴对称平稳背景和先前各阶 (18)，$S_j-S_{j,K}$ 及 $\mathcal L h_{j,K}$ 有同型首项。对每个频率 $\nu=\pm m_0\omega$ 用 $(jk+i\nu)^{-1}$ 求首项，余量用指数稳定核求界。$\mathcal L$ 可积，逐次微分归纳即可。由此证 (18)。

**选择 $T$ 与径向 Teukolsky 递推。** 令 $\Psi=R(e_4,m,e_4,m)$，此处固定使用 LS (2.46)–(2.47) 的背景向量。视界上 $e_4=c\,\partial_v$（共转），$c>0$ 为常数，$m$ 去掉生成线分量后为 Kerr 屏的归一化复零向量 $M_0$。按首项的线性，忽略整体曲率号，
\[
 \Psi|_{\rho=0}
 =\tfrac{c^2}{2}v^{-4}\big[(k\partial_v-\partial_v^2)T_v\big](M_0,M_0)
     +O_\infty(v^{-5}).
\tag{20}
\]
这是 $R_{vAvB}=-\ddot h_{0AB}/2+k\dot h_{0AB}/2+ B_A{}^C B_{CB}$ 的直接结果。实无迹对称张量到自旋 2 线丛的映射 $T\mapsto T(M_0,M_0)$ 是逐点实线性同构；南北相位与 LS §7.1 及 §2.7 的自旋约定相合。$k i m_0\omega-(i m_0\omega)^2\ne0$。故可取 $T$ 使 (20) 首项正好为 $v^{-4}d_0Y^{[2]}_{m_0,2}(\theta,\varphi_+)$，$d_0$ 为任意小复常数。这里从非共转 $(\theta_*,\varphi_*)$ 到 $(\theta,\varphi_+)$ 的视界球面变换光滑轴等变；$v_+=2v+\beta(\theta_*)$，$\varphi_+-\varphi_*$ 在视界仅依赖纬度。亦可由 LS §2.4–2.5 的平稳正则坐标和 $e_4|_{r=r_+}=2(r_+^2+a_{\rm Kerr}^2)\partial_{v_+}+2a_{\rm Kerr}\partial_{\varphi_+}$ 直接核对。恒定倍数已吸收到 $d_0$。

在非共转坐标中 (18) 的首项不依赖 $v$（除公共因子）。背景到 $(v_+,r,\theta,\varphi_+)$ 的换图是光滑定常轴等变的，$v_+-2v$ 及 $\varphi_+-\varphi_*$ 与 $v,\varphi_*$ 无关。故对全部规定阶数
\[
 \partial_r^j\Psi|_{r_+}=v^{-4}P_j(\theta,\varphi_+)+O_\infty(v^{-5}),\qquad
 \partial_{v_+}\partial_r^j\Psi|_{r_+}=O_\infty(v^{-5})
\tag{21}
\]
且 $P_j$ 只有 $\pm m_0$ 模。因 $v$ 与 $v_+/2$ 仅差有界角函数，在作角投影时可把公共因子换成 $(v_+/2)^{-4}$，误差同阶。

关键是 $P_j$ 仍只含 $l=2$。由 (18) 取真空方程 $v^{-4}$ 系数，各阶横向 jet 的首项满足 Kerr 线性化真空方程至任意有限阶（公共因子求导为次阶）。其 $\Psi$ 满足自旋 $+2$ 线性 Teukolsky 方程。此局部微分恒等式也可直接由 LS Proposition 3.9、(3.25) 和 (7.3) 取首项：Kerr 上 $\Psi_0,\Psi_1$ 及两主零方向的剪切、非测地项为零，非线性源在本阶消失。背景四向量与随度量调整的归一化四向量在该曲率分量上的线性差也为零，因为在 Kerr 主标架的 $R(e_4,m,e_4,m)$ 中任一单槽换成任意向量均为零（型 D 和真空迹条件）。所以可用固定背景向量的 (21)，含其全部径向 jet。

对 LS (2.82) 在 $r=r_+$ 取 $j$ 阶径向导数并取首项得到
\[
 \big[(j-1)\Delta'_+ + 2a_{\rm Kerr}\partial_{\varphi_+}\big]P_{j+1}
 +\big[\mathring\Delta_{[2]}-4+j(j-1)-2j\big]P_j=0 .
\tag{22}
\]
这里用 $\Delta(r_+)=0,\ \Delta^{\prime\prime}=2$，$\partial_r^j(\Delta\partial_r^2)$ 的两项系数为 $j\Delta^{\prime}_+$ 和 $j(j-1)$，$\partial_r^j(-2(r-M)\partial_r)$ 的两项为 $-\Delta^{\prime}_+$ 和 $-2j$。第一算子在 $\pm m_0$ 模上可逆，包括 $j=1$；第二算子逐自旋谐波对角。由 $P_0=d_0Y^{[2]}_{m_0,2}$ 递推即可。这个非轴对称选择避免了径向共振而不需要另加某阶横向数据的消失假设。

**检查权重与泛型范围。** (18) 使 LS (4.1) 的小量成立，固定横向小段的光滑近性给 (4.6)。取 $q=7$，$q_-<7$，$v^{-4}$ 对 (4.2) 平方可积。对 (4.4)–(4.5) 首项消失，$v^7v^{-10}$ 可积；自旋角导数在南北片均正则。只要 $d_0\ne0$，(4.3) 如 $\int v^{-1}dv$ 发散。取参数 $d_0$、$D$ 与上述横向自由扰动的乘积拓扑，$D$ 用 $v^6$ 乘各有限阶导数的 sup 半范数，横向数据用光滑拓扑，近性只约束足够高但有限多阶。则 $d_0\ne0$ 在小参数开球中开且稠密。结论仅为这族特征数据的相对泛型；本构造未给出将其实现为一般完备 AF Cauchy 发展的事件面所需的全局外区问题。


## 放宽到不预设尾项的特征数据

**命题 12。** 保持 $q=7$，固定充分接近 $7$ 的 $q_-<7$。考虑固定规范、固定小横向特征面段上的光滑真空特征数据，要求事件面上各有限阶高斯零坐标度量 jet 与 Kerr jet 的差均为 $O_\infty(v^{-2})$，且 LS (4.1)、(4.2)、(4.4)、(4.5) 左端的各有限阶对应范数有限。给定两面上各阶 jet 的光滑拓扑，事件面增加上述 $v^2$ 加权 sup 半范数及各加权 $L^2$ 量的拓扑（比较时用固定背景体积和固定图或正则标架）。在 LS 规定的有限阶小量、上界取严格不等式的开区内，满足 (4.3) 的特征数据稠密且为 $G_\delta$。因此定理 10 和其 $p>1$ 加强适用于这一较大的相对泛型类。此处没有对背景数据预设首项展开或谐波组成。

**证明。** 对给定背景资料写 $h_0=e^{2w}h_*\exp D$。$D$ 是无迹自伴的共形对数，原只知 $O_\infty(v^{-2})$。将 $D$ 改为 $D+v^{-4}h_*^{-1}T_v$，按命题 11 取小系数 $d_0$。使用与原资料相同的末值重新求解面积、挠率。原资料的 $\vartheta=O_\infty(v^{-4})$，由有界末值条件和指数核直接得，$w=O_\infty(v^{-3})$。新解可先在统一晚段取收缩，随后由有限区间连续依赖延到 $v=1$。以下各误差对固定背景与固定阶数为 $O(|d_0|)$ 乘所示权。剪切范数平方之差 $O_\infty(v^{-6})$，故 $\delta\vartheta=O_\infty(v^{-6})$、$\delta w=O_\infty(v^{-5})$，其中 $\delta$ 表示新旧资料之差。特别地
\[
 \delta h_0=v^{-4}T_v+O_\infty(v^{-5}),\qquad
 \delta\dot h_0=\partial_v(v^{-4}T_v)+O_\infty(v^{-6}).
\]
第二式用面积项求导恰有额外一阶衰减，不能仅从第一式的 $O_\infty$ 记号形式推出。(17) 作差时，背景连接与 Kerr 之差为 $O_\infty(v^{-2})$，与 $O_\infty(v^{-4})$ 扰动相乘为六阶；新旧连接差乘原剪切也是六阶。因此 $\delta H_1=v^{-4}\operatorname{div}_{h_*} T_v+O_\infty(v^{-5})$。在 $v=1$ 以原横向数据为基准取命题 11 的角点修正，保持横向膨胀及其余自由参数。所有有限阶的角点变化均为 $O(|d_0|)$。

(19) 与两条代数递推作差，系数和源中背景偏离 Kerr 的因子只要乘上四阶扰动就成为余项，且稳定核不亏幂。因此差量仍满足 (18)，首项与从 Kerr 开始时相同。真空非线性在差量中的所有背景误差同样至少六阶，故 (20)–(22) 同样适用于差量。由命题 11 的权重检查，所有规定上界的差趋于零；横向固定段上的全 jet 由光滑约束的有限区间连续依赖。这样得到趋近原数据的真空特征扰动族。原资料若不满足 (4.3)，其 $l=2$ 投影在该权下平方可积，加入任意上述非零差量后则不再平方可积。稠密性得证。发散是 $\bigcap_{n\ge1}\bigcup_{J\ge1}\{\text{在 }1\le v\le J\text{ 的积分}>n\}$，故为 $G_\delta$。$\square$

**拓扑说明。** 稠密与 $G_\delta$ 已直接证明，不以数据空间的 Baire 性代替密性。这里用可实现光滑特征数据的相对拓扑。横向 jet 的连续依赖亦可在上述坐标中看出：在 $v=1$，先用 $R_{\rho A}=0$ 沿 $\rho$ 解 $H$，再联立 $R_{AB}=R_{\rho v}=0$ 解 $\partial_v h$ 与 $F$。其主导数分别为 $\partial_\rho^2 H$、$\partial_\rho\partial_v h$、$\partial_\rho^2 F$，$R_{\rho v}$ 中的 $\partial_\rho\partial_v h$ 可用 $R_{AB}$ 代去。$R_{\rho A}$ 只含 $h,H$ 及其横向与角导数，后两式不含 $\partial_v F,\partial_v H$，故逐次对 $v$ 微分仍为从角点出发的常微分层级。只需有限横向段原解仍正则且角点改变充分小。此拓扑说明与初始口径的 AF Cauchy 拓扑毫无等同性主张。


## 有限区间的紧性障碍与全题的 Baire 归约

以下回到 $p=2$。给出一个可用于光滑 Cauchy 稳定性的形式。它把“稠密数据具有某一类未来几何”转成“剩余数据不可延拓”，不要求对初值扰动证明极大寿命连续或边界定位连续。相空间取正测度族再作可数分层的思路参照 [OpenAI 预印本 §3、7](https://hub.valency.io/works/W_zusdbjcn)；此处给出所需相空间论证，几何障碍改用上述局部引理。

**命题 13（有限带紧性）。** 固定定理 10 的一条紧条带 $I\times S^2$，$s=-V$。只用引理 3 的几何界、$\int_0^\sigma \sup |A_s|\,ds\to0$（沿列屏平移标架）以及命题 4 的第二个发散。令 $s_n\downarrow0$，设在 $[s_n,s_0]\times I\times S^2$ 有光滑度量 $g_n$，满足与参考几何一致的度量和逆矩阵界以及
\[
 |\nabla^{g_n}-\nabla^g|\le C
\tag{23}
\]
（固定正定背景范数）。设这些带来自光滑时空，且各时空嵌入各自候选延拓。则不可能有如下统一见证：

* 单个有界候选图内度量、逆及 $\|\widetilde\Gamma_n\|_2$ 都有统一上界。
* 在 $s=s_n$ 上有测度至少 $m>0$ 的标签，嵌入像在图内、距图边缘至少 $d>0$，$|D\Phi_n|+|D\Phi_n^{-1}|\le B$。这里标签测度取固定 $du\,d\mu_0$，候选图可随 $n$ 改变。

**证明。** 只须在一张较小角图内保留固定正质量，可先用有限图抽子列。记 $F_n=|\widetilde\Gamma_n|\circ\Phi_n$，图外延零。体积比较给 $\int F_n^2\le C_1$。式 (1) 在参考标架中仅多一项一致有界的联络差乘 $P$，由 (23) 在 (7) 的常数项内吸收。先按 $B,d$ 与参考标架界放宽至较大界及较小裕量，选定引理 3 所需的 $\eta>0$，再把回返标签按 $D\Phi_n L$ 投入有限个半径 $\eta/16$ 的球。抽子列使同一球内质量至少 $m_1>0$。

取 $\sigma>0$ 很小。对某一预置很小的 $\delta>0$，满足
$\int_{s_n}^\sigma F_n\,ds>\delta$ 的标签测度至多 $C_1\sigma/\delta^2$。在其余标签上，从 $s_n$ 的好点出发引理 1 的停时法可保持至 $\sigma$，使裕量、矩阵界略微放宽、$D\Phi_n L$ 变化小于 $\eta/8$。也可从任意 $\sigma_n\in[\sigma/2,\sigma]$ 向前或后作同样估计。先将 $\delta$ 取得充分小，再缩 $\sigma$，用 $\int_0^\sigma \sup |A_s|\to0$。放宽后的常数只由初始界决定，不随 $\sigma$ 变。这里 $D\Phi_nL$ 是适配标架的同一列。

**防止标签集越来越碎。** 在 $[\sigma/2,\sigma]$，用一个 $[0,1]$ 值截断 $U_n$ 表示以下条件：到候选图边缘仍有裕量，换图矩阵及逆有界，$D\Phi_nL$ 在上述小球的稍大同心球内。使来自 $s_n$ 的好标签在非例外列上取值一；支集将上述各界再稍微放宽，使从支集再运行一次停时法仍保证引理 3 所需各界及半径 $\eta$。可用到图外的距离、两个矩阵范数和 $D\Phi_nL$ 到球心的距离作固定分段线性截断。图外延零，在内侧遇图边缘时截断已为零。对固定 $n$ 及原带内点，若像沿序列在候选图有界内区收敛，则由嵌入连续性该点仍在此图；如候选图不有界，可在见证中要求像坐标模长有统一上界，或先取有界图。以下只用有界图。由 (1) 在固定早带有
\[
 |D_{u,y} U_n|\le C_\sigma(1+F_n).
\]
选 $\sigma_n\in[\sigma/2,\sigma]$ 使截面 $U_n(\sigma_n,\cdot)$ 的 $W^{1,1}$ 范数统一有界。Rellich 紧性给子列在 $L^1$ 收敛至 $U$。例外列取小于 $m_1/4$ 后，$U=1$ 的集有测度至少 $3m_1/4$（由依测度收敛）。取基准集 $E=\{U>3/4\}$，其内 $U_n(\sigma_n,\cdot)\le1/2$ 的测度趋零。

固定引理 3 所需的小面积误差 $\varepsilon_0$。对固定 $E$ 各 $u$ 层取统一半径 $\rho>0$ 的角向密度好点，误差阈值为 $\varepsilon_0/2$，损失小于 $m_1/8$。再剔除前述两种例外列及其角向 Hardy–Littlewood 极大函数超过 $\varepsilon_0/2$ 的点。逐球面用弱 $(1,1)$ 再对 $u$ 积分，损失至多
$C\varepsilon_0^{-1}(C_1\sigma/\delta^2+o(1))$。可在一开始选择 $\sigma$ 使此量小于 $m_1/4$，因为 $\varepsilon_0$ 由固定几何界和 $\eta$ 决定，与密度半径无关。余下的 $E_n'$ 具有统一正测度，其每个基点的所有小球上都能以引理 3 所需高比例找到良好终点，且从 $\sigma_n$ 至 $s_n$ 整段上这些标签都满足所需一致界。引理 3 的证明只须基点有此密度，终点仅需满足矩阵条件，故它给出
\[
 \int_{E_n'}\int_{s_n}^{\sigma/2}|\chi_g|^2\,ds\,du\,d\mu_0\le C_{\rho,\sigma}.
\]
注意这里是同一**参考**度量的 $\chi_g$，在球面测地流上也用参考几何。由逐列发散，任意固定阈值以下的标签测度趋零，矛盾。$\square$

**命题 14（稠密模型足够）。** 取文首的 Baire 初值空间。假设有一稠密类，其每个发展对初面上的几乎每个未来单位类时测地线种子均满足下列二者之一：
1. 未来固有时无穷。
2. 末段落在该发展内某个参考条带，$s\downarrow0$ 且标签留在条带内部，参考类时速度有界，$-ds/d\sigma$ 远离零。每个发展允许可数个条带，满足命题 13 中对参考几何的假设。

则原空间中未来 $C^0\cap W^{1,2}_{\rm loc}$ 可延拓者瘦。过去方向独立作同样假设，取交即得两侧结论。条带可选定理 10 的 LS 条带或上述 G 条带，此时速度条件由推论 6 同一估计取 $A=0$ 得出。这里采用通常的光滑 Cauchy 稳定性，即固定极大发展内紧区域及其至初值的紧因果依赖区可在邻近发展的共同局部规范中任意有限阶逼近。若不引用这一标准结论，可将此有限区间性质计为命题的明示假设。

**证明。** 首先给任一未来延拓选预紧的图下类时柱，顶为 Lipschitz 图 $t=f(z)$，图下紧邻部分在原像内，图上在原像外。使用连续延拓的标准未来边界图引理，参见 [Sbierski, 2208.07752, Proposition 2.3](https://arxiv.org/pdf/2208.07752#page=8) 及其文献。缩至近平直坐标，取紧内区底块与小的单位质量壳空间协动量球，使稍大动量球中的速度 $|dz/dt|$ 乘以图的 Lipschitz 常数小于 $1/2$，且 $dt/d\sigma$ 与其逆一致有界。取出发点在 $f(z)-\delta<t<f(z)-\delta/2$，沿未来单位测地线至动量越界或首次到图。最多经历 $2\delta$ 坐标时间。以 $t$ 作时间，约化 Hamilton 方程保持 $dz\,dp$，$|dp/dt|\le C|\widetilde\Gamma|$。固定时间增量，对仍活着的出发相点作流变换也保持 $dt\,dz\,dp$（起始时间平移）。故在所有出发点上平均、即对其积分，路径累计的动量总变差至多
\[
 C\delta\int_{\{0<f(z)-t<C'\delta\}}|\widetilde\Gamma|\,dt\,dz=o(\delta)
\]
（略扩底块）。出发相体积与 $\delta$ 可比，故正测度轨道未越界而到图，速度有界、固有时有限。停时前均为光滑原时空轨道，若尚在图下且动量有界则在局部可续，故没有遗漏更早故障。

每条此类轨道在原时空与初值面唯一相交，流盒定理给到初面种子的投影是光滑下沉，故种子集有正六维测度。其可测性可按流在有理时间上的紧截断，也可取 Borel 轨道集的解析投影再用内正则性。对速度有界的尾段可统一选一个候选图，其余至初面的紧段由有限图覆盖。可取统一有限图族服务正测度子集，因为一个延拓有可数预紧图基。于是可延拓数据被可数见证类覆盖：固定初面紧坐标种子盒、$B<\infty,m>0$（取整数或有理数），盒内测度至少 $m$ 的种子寿命不超过 $B$，每条全轨逐点至少有一张统一族中图，其像内区裕量 $\ge1/B$ 且坐标速度 $\le B$；该族不超过 $B$ 张有界图，度量、逆、$L^2$ 联络范数不超过 $B$。图本身是存在量，不作可数枚举。种子以空间协动量作参量，用正则截面体积。

若某类闭包有内点，取上述稠密模型中的一个内点及同类序列趋之。对模型上寿命大于 $B$ 的每个种子，序列最终寿命也大于 $B$，由逐点有限时间稳定性及支配收敛可忽略它们与见证种子集的交。余种子几乎处处由可数条带及可数层覆盖，层上末段的内区、速度、横截常数和起始 $s$ 裁剪均统一。取有限层再取子列，得到一个固定层在序列见证集中的交的测度有正下界；可先以紧子集逼近使损失任意小。

固定任意小 $s_j\downarrow0$ 中的一个。横截光滑依赖，模型的交点、速度界和从初面到此的有限观测在邻近发展中保持（略放宽常数）。具体地，可先取固定较早 $s$ 层的横截，按有限多个种子邻域选其局部分支，随后沿该条带严格单调地跟踪至 $s_j$。紧种子集上对每个固定 $j$ 仅需有限个局部流盒及有限时间稳定性。沿序列对 $j$ 对角抽取，并令共同坐标内 $[s_j,s_0]\times I\times S^2$ 上的 $C^1$ 误差足够小以满足 (23) 及度量比较。这里不需任何关于误差随 $j$ 的统一演化定量估计。

从初面到 $s=s_j$ 的测地截面流保持三位置三协动量的正则体积，即使目标面在邻近数据下不再是零面，因横截性可在单位质量壳上局部解出法向协动量，拉回辛形式即标准截面形式。不同种子不会合并于同一终端相点，因为初面是 Cauchy 面。分支按可测选取后分片用面积公式。三维终端切向协动量有统一界，故终端的三维位置投影有统一正测度。再按见证图有限分配保留固定质量；两图中同一单位速度有界，故 $D\Phi_j$ 及逆有统一界。矛盾于命题 13。每个见证类无处稠密，证毕。$\square$

此充分判据的用途是允许只做稠密模型和有限区间稳定性。尚未证明这样的模型在一般渐近平坦数据中稠密；一般可能的类空强奇性仍需额外控制，见下一节。不能用命题 12 的特征数据稠密性替代此处的 Cauchy 稠密性。


## 加入类空奇性与体积集中

**推论 15。** 命题 14 的稠密模型允许第三类有限寿命轨道。对模型本身可取某个非负 $H\in L^1(M,d\mathrm{Vol}_g)$，使这第三类轨道上
\[
 \int_0^{T(w)} H(\gamma_w(\sigma))\,d\sigma=\infty .
\tag{24}
\]
允许可数个 $H$，亦可先以正可和系数及归一化 $L^1$ 范数组成一个函数。取 Borel 代表。

**证明。** 设命题 14 中同一见证类的序列趋于模型，$S_n$ 为紧种子盒中的见证子集，取 $\mathbf1_{S_n}\stackrel{*}{\rightharpoonup}a$ 于 $L^\infty$，则 $0\le a\le1$ 且 $\int a\ge m$。支配收敛知 $a$ 只支撑在模型寿命不超过 $B$ 的种子上。对任意非负紧支连续函数 $\phi$，有
\[
 \int a(w)\int_0^{T(w)}\phi(\gamma_w(\sigma))\,d\sigma\,dw
 \le C_B \int_M \phi\,d\mathrm{Vol}_g .
\tag{25}
\]
先在序列每个发展上证这个估计。$(w,\sigma)$ 的测度 $dw\,d\sigma$ 经测地流对应单位质量壳的不变测度，即时空体积乘纤维双曲体积；由 Hamilton 流盒或截面辛体积直接得。映射单射，因为初面为 Cauchy 面。见证轨道在每一时空点都落入不超过 $B$ 个图的有界速度集之并，这些纤维集的双曲体积有统一界，因图中度量及逆有界，或用有界 Lorentz 正交化。故估计成立。传到极限时，先在模型流的开存在域 $\{(w,\sigma):0<\sigma<T(w)\}$ 内加紧支连续截断 $0\le\zeta\le1$。有限稳定性使流及紧支函数的比较一致，可取共同规范包含所考察轨道段与 $\phi$ 支集，并将 $\phi$ 在邻近发展对应区域外延零。用弱星收敛，再令截断递增穷尽得 (25)。故占据测度被 $C_Bd\mathrm{Vol}_g$ 控制，(25) 可用于所有非负 Borel 函数。取 $\phi=H$ 排除第三类，剩余正质量须在命题 14 第二类上，照原证完成。$\square$

例如若奇性附近紧空间带可用 $t\downarrow0$ 度量，体积密度 $\le C t^\alpha$，所考察单位类时测地线末段满足 $|dt/d\sigma|\le C_w t^{-\beta}$，$\beta<\alpha$，则取带内 $H=t^{-1-\beta}$，带外为零。其 $L^1$ 范数有限，沿轨道的积分至少为 $C_w^{-1}\int|d\log t|=\infty$。可数个带与指数均可。特别地，若
\[
 g=-dt^2+h_t,\quad \sqrt{\det h_t}\le C t^\alpha,\quad
 (t/2)\partial_t h_t\le\beta h_t,\quad 0\le\beta<\alpha,
\]
则令 $E=|dt/d\sigma|$，由测地线方程 $d\log E/dt=-(\partial_t h_t)(\dot x,\dot x)/(2E^2)\ge-\beta/t$，得到所需的速度上界。此条件包括非平坦 Kasner 紧空间带（$\alpha=1,\ \beta=\max p_i<1$，坐标位移由 $\int t^{-p_i}dt$ 控制），以及 Schwarzschild 黑洞内部的 $r\to0$ 终段。后者令 $t=\int_0^r(2M/\rho-1)^{-1/2}d\rho\asymp r^{3/2}$，空间度量为 $(2M/r-1)dx^2+r^2 d\omega^2$，体积密度 $O(t)$，最大相对膨胀率乘 $t$ 趋于 $2/3$，可取 $2/3<\beta<1$。沿因果曲线 $|dx/dt|\le (2M/r-1)^{-1/2}$，故可数紧空间带足够。这里的验证仅用于说明判据覆盖范围，具体模型的不可延拓有独立文献。


**无统一幂次的版本。** 仍由 (25)，对某类种子若存在一列非负 Borel 函数 $H_j$，满足 $\sup_j\|H_j\|_{L^1(d\mathrm{Vol}_g)}<\infty$ 而
$\liminf_j\int_0^{T(w)} H_j(\gamma_w(\sigma))\,d\sigma=\infty$
几乎处处，则该类上 $a=0$，只须 Fatou 引理。特别地，在有限坐标体积的空间带 $U$ 及高斯时间 $t\downarrow0$ 下，令 $D(t,x)=\sqrt{\det h_t}$，对每条尾段在带内的轨道只要求
\[
  D(t,x(t))\, E(t)\longrightarrow0,\qquad E=|dt/d\sigma|.
\tag{26}
\]
取 $H_j=D^{-1}\epsilon_j^{-1}\mathbf 1_{\{\epsilon_j<t<2\epsilon_j,\ x\in U\}}$，$\epsilon_j\downarrow0$。时空积分为 $|U|$，沿轨道得到 $(DE)^{-1}$ 的区间平均，趋于无穷。若有正 lapse $N$ 或 shift，同理将 $D$ 替成时空体积密度 $N D$，此时乘积为 $D$ 乘相对于切片法向的能量，时间取向不影响判据。

在高斯时间下，设 $A=\frac12 h_t^{-1}\partial_t h_t$，则沿轨道
\[
 \frac{d}{dt}\log(DE)=
 {\rm tr}A+d_x\log D(x')-h_t(Ax',x')
 \ge {\rm tr}A-\max(0,\lambda_{\max}(A))-|d_x\log D|_{h_t},
 \qquad x'=dx/dt,\quad |x'|_{h_t}\le1.
\]
故右侧从 $t$ 积至固定小时间的积分沿轨道趋于正无穷即足够。该条件不要求指数与平坦 Kasner 指数之间有统一间隙，甚至不要求主曲率具有点态极限。空间坐标或参考空间体积形式只要在固定紧带上以有界正因子互比，(26) 不变。此版只用于检验稠密模型假设，不给出一般真空演化的这类估计。


## 对数可积性的补充

以 $\Phi_b(z)=z[\log(e+z)]^b$，$b\ge0$，考查连续非退化度量的联络是否局部属于 $L^{\Phi_b}$。此条件光滑换图不变，等价于度量全部一阶弱导数满足同一条件。以下只对 LS 的紧 $u$ 条带，令 $a_0=(q_- -3)/2$。

* 定理 10 的单锚定负向结论在 $b\ge q-a_0$ 成立。
* 上文构造的局部延拓在 $0\le b<q_-/2-9/4$ 成立。

两界间尚有间隙，不声称精确的对数临界值。

**几何传递。** $\Phi_b$ 为凸递增函数，有加倍性。将 (7) 改成
\[
 \int_0^h(1+|\not\nabla\chi|+\Phi_b(F))\,dr\ \ge\ \delta \Phi_b(A)/A,\qquad A=|\chi(x)|,\ h=c/A.
\tag{27}
\]
若不成立，则主项偏移为 $O(\delta\log^b(e+A))=o(A)$。又 Jensen 给
$\Phi_b(h^{-1}\int_0^h F)\le(\delta/c)\Phi_b(A)$。
给定任意小的 $\eta'>0$，对充分大的 $A$ 有 $\Phi_b(\eta' A)/\Phi_b(A)\ge\eta'/2$，故 $\delta$ 充分小时 $\int_0^h F\le c\eta'$。与 (7) 同一反证即得 (27)。不交段覆盖中较长段对应较小振幅，而固定倍数的放宽由加倍性保证，所以 $h\Phi_b(A)=c\Phi_b(A)/A$ 给出同一结论，即回返标签上几乎处处 $\int \Phi_b(|\chi|)\,dV<\infty$。引理 1 与推论 6 只需 $L^1$。由于 $r=e^{-\kappa t}$，在 $|C|=r|\chi|\ge r^{1/2}$ 处 $\log(e+|\chi|)\ge\kappa t/2$；补集的 $|C|$ 指数小。故几乎每个这样的标签上
\[
 \int^\infty t^b |C|\,dt<\infty.
\tag{28}
\]

**负向用到的上游界。** 仅用 (9) 就可排除 $b\ge 2q-a$，因为 $|C|\lesssim t^{-a}$ 与 (28) 给出 $\int t^{2q}|C|^2dt<\infty$，足以作 (10) 的配对。要取得上述较小指数，在紧条带上可用 LS (6.96) 及其后使用这些估计的 Proposition 8.54 证明，得到
\[
 |f|+|\not\nabla_{\partial_t} f|\ \lesssim_I\ t^{-a_0}.
\tag{29}
\]
具体地，在 (6.96) 中对差量 $\Omega^4\widetilde\alpha$ 有带 $t^{a_0}$ 权的球面 $L^2$ 界，包含 $(\not\nabla_Z)^k\not\nabla^i$，取 $k\le1,i\le3$。将角导数放在 $\not\nabla_Z$ 外不丢权。在每一固定 $u$ 上用随 $Z$ 走的角坐标，$\partial_t\gamma=2\lambda\chi$，$\not\nabla_Z$ 与坐标时间导数仅差逐指标作用的 $\lambda\chi$，角联络的时间变分是 $\gamma^{-1}*\not\nabla(\lambda\chi)$，所以所需交换项只含 $\lambda\chi$ 的有界角向 jet 与该差量的纯角导数。(6.57)、挠率对 $\not\nabla\log\Omega$ 的控制和球面 Sobolev 足够。背景项在紧带上有 $\Omega^4=O_I(r^2)$，Kerr 正则双零标架的对应量与角导数有界，$Z$ 导数也有界；$Z\log\Omega$ 由 LS §6 的 lapse 估计控制。也可直接沿用 LS Proposition 8.54 第一点证明中对背景的分离。再用 $\partial_t= Z-r b_{\rm CH}$ 得 (29)。因此 $b\ge q-a_0$ 时，(28) 控制 (10) 分部积分后含 $C$ 或 $C^2$ 的全部项，余项仍指数小，矛盾。

**正向。** 在构造的 $X$ 图中，度量一阶导数至多 $C_I(1+|\chi|)$。固定条带上 $|\chi|\lesssim r^{-1}$，故只须 $\int t^b r|\chi|\,dt\,du\,d\mu_\gamma<\infty$。LS (6.58) 的第三组（不取导数）和背景界给出
$\int t^{q_- -7/2} r^2|\chi|^2\,dt\,du\,d\mu_\gamma<\infty$，其中 $\langle u+t\rangle\asymp_I t$。由 Cauchy–Schwarz 及 $2b-q_-+7/2<-1$ 得结论，镜映保留该条件。即使只用 (9)，也有 $b<a-1$ 的正向结论。


## 复核补记

1. **(23) 可降低为积分界。** 命题 13 保持度量与逆的有界性，联络差只要 $\|\nabla^{g_n}-\nabla^g\|_{L^2(ds\,du\,d\mu_0)}\le C$ 即可。将证明中的 $F_n$ 统一换成 $F_n+|\nabla^{g_n}-\nabla^g|$，后项在整带取值。在参考标架有界且换图矩阵受控的停时区间上，(1) 新增项至多常数倍的后项，沿球面测地线亦然；截断的导数只在同样受控的区间需要估计。故 Chebyshev、截面紧性和 (7) 不变。更换 $L^2$ 为任意固定 $L^p$，$1<p\le2$，并相应要求参考 $|\chi|^p$ 逐列发散，证明亦同，其中例外列测度上界改为 $C\sigma^{p-1}/\delta^p$。据此命题 14 和推论 15 也有相应的 $p>1$ 版本。若参考模型统一为 LS，每个固定 $p=1+1/j$ 得到的剩余集再作可数交即可同时处理所有 $p>1$。
2. **特征数据在有限始段的角投影。** 在 (21) 一带所有发散与尾部判断均在充分大的 $v_+$ 进行。若 $v_+-2v$ 的角依赖使角点附近的固定 $v_+$ 截面部分落在 $v<1$，在命题 11 中可把视界共形资料向过去光滑补足有界长度（先对 $v^{-4}$ 在 $1$ 以下作正则截断），用同一角点 jet 向后求解传输。小扰动在该紧段上仍小。命题 12 的相对拓扑中也可直接在固定有限补段上规定这些 jet 的光滑拓扑，或按相同光滑线性延拓算子在坐标中补足投影所需的横向 jet。有限补段不影响权重收敛、发散或小扰动的连续性。
3. **角向交换。** 在 (13)–(14) 中若要从先角后 $N$ 的协变估计用球面 Sobolev 得 $N$ 导数上界，可用固定 $V$ 的 $N=\partial_u$ 坐标，$\partial_u\gamma=2\underline\chi$；与 (29) 同一联络变分公式，交换系数只含有界的 $\underline\chi$ 及角导数。$N$ 在此规范下的非仿射性不影响屏联络的此公式。


## 命题 14 使用的有限时间稳定性

为说明归约中所需的共同坐标识别，给出标准构造。设光滑真空数据序列在紧集光滑收敛，极限数据的极大发展为 $(M,g)$，$\Sigma$ 为初面。给定 $K\Subset M$，则充分晚的序列发展中存在从 $K$ 一个公共邻域的光滑嵌入，初面上保持原标记，拉回度量在 $K$ 上光滑收敛。只需标准的拟线性波方程局部适定性、有限传播、真空 Einstein 波映射规范约化与约束传播、极大发展的普适嵌入性质。具体如下。

按 [Bernal–Sánchez Theorem 1.2](https://arxiv.org/pdf/gr-qc/0512095) 取 $\Sigma=\{\tau=0\}$ 的 Cauchy 时间，沿正交方向分裂 $M=\mathbb R\times\Sigma$，$g=-N^2d\tau^2+h_\tau$。取 $|\tau|<T$ 包住 $K$。从 $K$ 向初面的因果段全在某紧集，因 Cauchy 性和全局双曲性（否则取极限曲线避开初面）。取投影的相对紧开邻域 $U\Subset\Sigma$。略加宽参考锥，记 $\widehat g=-(1+\eta)^2 N^2d\tau^2+h_\tau$。对充分小 $\eta>0$，从 $K$ 向初面的所有 $\widehat g$ 因果段都留在 $(-T,T)\times U$ 且必达初面。否则取 $\eta\downarrow0$ 及第一次触及侧边的段，闭柱内坐标速度有统一界，极限给原锥反例。对 $K$ 的一小邻域同理。记 $D(U)$ 为向初面的全部 $\widehat g$ 因果曲线必达 $\{0\}\times U$ 的开依赖域，限于此时间区间。它在柱内，因为竖线类时；进一步，域内一点向初面的全部因果段仍在此域。两性质均由拼接得到。这里可在稍大柱外任意光滑补全空间并保持零移位，用光滑闭空间上的锥定义依赖域，不需全局加宽后仍有 Cauchy 性。

取包含 $\overline U$ 的较大相对紧光滑区域的双倍化闭流形，将参考度量在闭时间片上光滑延拓，保持正 lapse、零 shift、正定空间度量。对未知度量 $G$ 用固定波映射规范向量
$W^\mu=G^{\alpha\beta}(\Gamma(G)^\mu_{\alpha\beta}-\Gamma(g)^\mu_{\alpha\beta})$
及约化方程
\[
 \mathrm{Ric}(G)-\tfrac12\mathcal L_W G=\mathrm{Ric}(g).
\]
这里右边为已知光滑张量，物理柱内为零，这样闭空间上的参考度量恰为解。取收敛数据和参考 lapse、shift，空间度量的时间导数由第二基本形式给定，另外四个时间导数由初面 $W=0$ 唯一给定；用截断将与参考的差在 $\overline U$ 之外稍远处延零。闭空间上参考解光滑存在整个闭时间片，故拟线性波方程的局部连续依赖沿有限时间迭代，给出充分晚的序列在同片上的解，光滑收敛且锥窄于 $\widehat g$（所需柱上）。在 $D(U)$，初值约束给出 $W$ 的法导数也为零，缩并 Bianchi 恒等式给 $W$ 的齐次波方程，有限传播故 $W=0$，即解为真空。

为对接完整初面，在 $\Sigma$ 其他各处取同一背景规范与同一物理初始 lapse、shift，用通常局部解，对每个小开球 $B$ 限制在类似 $D(B)$ 的小时间部分，缩至锥仍窄于 $\widehat g$。各域交集中每点的全部参考宽锥回溯段仍在交集内，故约化唯一性使解相同。这里各域只用各自紧柱内的宽锥，同一物理点用同一宽锥。并域覆盖整个初面，是序列数据的整体双曲发展，因为任一域中从一点朝初面的不可续因果曲线必到初面，且 $\tau$ 严格单调。故按 [Choquet-Bruhat–Geroch 极大发展定理，参见 Sbierski](https://arxiv.org/pdf/1309.7591) 可嵌入对应极大发展，得到断言。这样命题 14 中的紧时间稳定性无须视作新的动力学猜想。


## 特征族权指数的推广

命题 11、12 选 $q=7$ 为具体例子。相同论证给出 **每个 LS 所允许的固定整数 $q\ge7$** 的相对泛型版本。为免同横向坐标混写，记 $d=(q+1)/2$，将共形扰动因子 $v^{-4}$ 换成 $v^{-d}$，命题 11 的自由余项改作 $O_\infty(v^{-d-2})$。首项非零频率与 (22) 不变，因非共转坐标中对公共因子求导仍降一幂。Raychaudhuri 给 $\vartheta=O_\infty(v^{-2d})$，$w=O_\infty(v^{1-2d})$，(17) 的非首项积分后至多 $O_\infty(v^{-d-1})$，(18) 的余量也取此阶。命题 12 中不改背景 $O_\infty(v^{-2})$ 要求，只改 LS 加权范数的 $q,q_-$，则差量 $\delta\vartheta=O_\infty(v^{-d-2})$，$\delta w=O_\infty(v^{-d-1})$，$\delta\dot h_0$ 扣掉扰动导数后为 $O_\infty(v^{-d-2})$，故 (17) 作差的余项亦能按所需阶积分。最后 $q_--2d<-1$，$q-2d=-1$，$q-2(d+1)=-3$，分别足以核对 (4.2)、(4.3)、(4.4)–(4.5)。包括 LS Remark 4.8 指出的另一有兴趣的 $q=11$。这里仍然只在双特征数据空间内作论断。


## 稠密性归约的有限观测版本

命题 14、推论 15 中模型存在性的量词可放宽。给定任意非空初值开集、一个固定紧种子盒、$B<\infty$ 与 $\epsilon>0$，只要在此开集中存在一个模型，使盒内除体积 $<\epsilon$ 的种子外，每个种子或寿命 $>B$，或被参考条带、体积障碍中的某一个涵盖。此模型可依赖全部四个参数。事实上若给定见证类闭包包含开集，只须取 $\epsilon<m/2$。弱星质量 $\int a\ge m$ 中，至多 $\epsilon$ 能落在异常集，因 $0\le a\le1$。余者照原证。

另有完全只用有限观测的充分条件。说明如下。对每个固定见证参数 $(B,m,\text{种子盒})$ 和任意非空开集，若能找到一列其中的模型，有如下性质，则同样得到该类无处稠密。

* 在每个模型上，除体积 $<m/2$ 的盒内种子外，种子都已光滑存在超过固有时 $B$，或在有限段内横截若干参考条带之一的 $s=s_n$ 面。要求条带数、参考速度上界和横截裕量可在序列上一致选取，$s_n\to0$。各面均取内区，可先取紧种子子集，只损失 $<m/4$。
* 各条带只需到 $s_n$ 为止。将它们标记在统一的 $[s_n,s_0]\times I\times S^2$ 上，满足命题 13 的参考几何界，所有常数统一，$\lim_{\sigma\downarrow0}\sup_{n:s_n<\sigma}\int_{s_n}^\sigma\sup|A_{s,n}|ds=0$。在每个固定早带 $[\sigma/2,\sigma]$ 上，适配标架的切向联络有统一界。每一条带对任意固定小 $\sigma>0$ 有
\[
 \int_{s_n}^\sigma|\chi_n|^2 ds\longrightarrow\infty
 \quad\text{依标签测度},
\]
即任一固定有限阈值以下的标签测度趋零。

若开集包含在见证类闭包内，对于第 $n$ 个模型单独使用有限稳定性，选足够接近的一个见证者，保留这些有限时刻的存在、横截及速度界，并满足 (23)。于是有正质量见证种子落在有限条带的截面；与命题 14 同样使用辛截面体积后得到命题 13 的统一回返。该命题的证明中固定早带的 Rellich 紧性只要求统一切向联络界与同一标签域；极大函数和密度半径用固定背景度量。最后矛盾只用上述依测度发散，无需同一参考 $\chi$ 或逐点单调性。此条件不要求构造任一个无限末段可精确分类的模型，但也仍缺一般真空初值中这样的有限观测族。


该有限观测版本还可同时允许第三类。每个模型任选一个 $0\le H_n\in C_c(M_n)$，$\int H_n d\mathrm{Vol}_{g_n}\le1$，若种子在其某一有限正则段上已有 $\int H_n(\gamma_w)\,d\sigma>n$，则无需其截面或长寿信息。确实，在第 $n$ 个模型先对这批种子作紧逼近和有限段选择，再挑足够近的见证者，保持积分 $>n/2$，且函数的时空积分至多 $2$。在见证者上直接用 (25) 的序列端估计，至多 $4C_B/n$ 的见证种子能在此类中。因此仍有统一正质量的截面种子。若要使用同一模型的多项非负检验，可先求和再按总时空积分归一化。这里取单侧严格不等式，有限段积分的连续性足以转移。


**同样的有限观测可用对数尺度。** 固定 $b>0$，把见证中的联络平方积分改为 $\int\Phi_b(|\widetilde\Gamma|)\le B$，参考发散改为 $\int\Phi_b(|\chi|)ds\to\infty$，(23) 保留有界差或相应的 $\Phi_b$ 积分界。在命题 13 的例外列估计中，Jensen（将列在 $s<s_n$ 处延零）给出
\[
 \left|\left\{\int_{s_n}^\sigma F_n\,ds>\delta\right\}\right|
 \le \frac{C}{\sigma\Phi_b(\delta/\sigma)}\ \longrightarrow\ 0
 \quad(\sigma\downarrow0).
\]
用 (27) 代替 (7)，其余紧性与转移照旧。此处 $b>0$ 对统一小测度有实质作用，单纯的 $L^1$ 有界不够。LS 的每个固定 $q,q_-$ 可在相应 $b\ge q-a_0$ 下用此加强。


## 本席核验边界及计时

* 原文定位、LS 的关键假设与引用段落、G 的相关局部公式按公开版本核对。保留已有特征演化定理作为引用，不主张已重证 LS 或 G 的全文。二手索引和摘要仅作查新线索。以上结果是本席提交的证明候选，未作外部审稿或独立优先权认定。
* 关键可独立抽审的链条是引理 1–3、命题 4、第 (10) 式、推论 6、引理 7–9 与定理 10。全题缺口集中在末段的模型稠密性或另一充分条件所需的有限观测构造。G、相对特征泛型、对数加强均为附加结论，删去不影响此链。
* 2026-12-26，UTC+8，/root/e。准备 14:21:24 至 14:21:45，共 21 秒。主攻 14:21:45 开始。相邻时钟采样中见 14:43:52 至 14:49:16、15:01:11 至 15:07:04 两个长间隔，该时段处于研究推理中，未见明确暂停或平台终止，按负责人口径计入。上下文自动压缩后继续同轮。无确认中断，无安全中止，未另启轮次或派生子席。15:20:42 可核时刻余 63 秒。具体模型与速率配置的可见性见文件开头。
* 主攻计时至 15:21:45，按 60 分钟收卷，剩余 0。收卷记录写入时刻 15:21:44。
