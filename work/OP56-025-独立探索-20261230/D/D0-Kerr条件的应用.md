# D 组负责人研究稿二　旋转内视界条件下的几乎处处发散

本稿与 [稿一](D0-延拓与横向能量.md) 合用。所取输入为 Luk–Sbierski, *The formation of a weak null singularity in the interior of generic rotating black holes*, [arXiv:2604.04877](https://arxiv.org/abs/2604.04877)，下称 LS，按 2026-04-07 稿的公式编号。只使用文中 §8.3 末步之前的估计。该文 §4.1 采用特征数据，尤其 (4.3) 是带权低模下界，(4.4) 控制高模。没有在本项目的渐近平坦 Cauchy 数据空间证明其泛型性。

## 1. 结论与输入

在 LS 蓝移区的任意紧横向块 \(I\times V\Subset(-\infty,u_f)\times S^2\)，记 \(t=\underline u\)，\(\theta=\vartheta_{\mathcal{CH}^+}\)，
\[
 v=-s=-(2\kappa_-)^{-1}e^{-2\kappa_-t},\qquad
 \lambda=\Omega_{\rm LS}^2\asymp s,\quad P={}^{[2]}e_4,\quad
 D=e'_4=\lambda P .
\]
这里 \(\Omega_{\rm LS}\) 在 \((u,t)\) 图，稿一光滑内侧图所用 \(\Omega^2=\lambda/(2\kappa_-s)\)。\(D\) 沿 \(t\) 增加的零生成线，\(Dt=1\)，与稿一的 \(L\) 同轨。设 \(f=\lambda^2\alpha\)，\(\alpha_{ij}=R(P,E_i,P,E_j)\) 采用 LS 的号差约定，范数均为屏面的张量范数。本文用 LS 的下列中间结果为输入：

1. LS (8.33)–(8.34) 在比较面 \(\Gamma\) 上给出 \(\int v_+^q\|(\psi_0)_{\ell=2}\|_2^2dv_+=\infty\) 及 \(\int v_+^q\|(\psi_0)_{\ell>2}\|_2^2dv_+<\infty\)。由 (8.43) 及其后估计，有 \(|\psi_0|\le C|f|+\mathrm{err}\)，误差带同一权平方可积。
2. LS §8.1.8 的比较面坐标变换 \(\Pi(t,\theta)=(v_+,\vartheta_=)\) 在各图上光滑单射，Jacobian 双边有界，\(\partial_t v_+\asymp1\)，\(v_+\asymp t\)，参见 (8.20)–(8.23)。用避开极轴的局部坐标及标准面积。必要时缩小角块，去掉零测度的极轴。
3. LS (8.52)–(8.53) 的逐生成线估计和可积误差，见下节。LS Prop. 8.54 给出 \(f,\not\nabla_D f,\not\nabla_{\theta} f\) 在 \(L^2_tL^\infty_{u,\theta}\) 中，其中最后一项只指角导数。
4. LS (4.36)–(4.37)、Prop. 4.40、(6.57)、(6.113)、Prop. 8.45、Prop. 8.54 和 (8.60) 首项的角坐标估计满足稿一的上界。具体而言，\(\partial_\theta b\) 在各紧块可积，\(\partial_\theta\gamma\) 由 §8.3 推出 (8.60) 的角图估计有界。真空下 \(R(L,X,Y,Z)\) 由 \(\beta\) 控制，其 \(ds\) 可积性来自 \(\lambda\beta\) 的 \(dt\) 可积性。对 \(\chi\) 有 (4.41)，而 \(s|\chi|\) 及 \(s|\not\nabla_\theta\chi|\) 的有界性用 (6.57) 的 \(\Omega_{\rm LS}^2\) 加权差估计、球面 Sobolev 与平稳背景项即得。

**结论。** 在这些输入下，几乎每个 \((u,x)\) 上，沿终值为 \((u,x)\) 的 \(D\) 轨道有
\[
 \int^\infty t^q |f|^2 dt=\infty,\qquad
 \int_0^\epsilon|\chi|^2ds=\infty .\tag{1}
\]
故在任意连续度量、联络局部平方可积的延拓图里，接近这一部分内视界的竖直类时线至多占零测度。若能对全部未来边界应用稿一末节的覆盖条件，就得到该发展整体的未来不可延拓。

## 2. 不需要开集的低模下界

对任意 \(m>0\)，存在 \(c_m>0\) 使每个面积至少 \(m\) 的可测 \(B\subset S^2\) 和每个自旋二的 \(\ell=2\) 场 \(p\) 满足
\[
                \int_B |p|^2\ge c_m\int_{S^2}|p|^2 .
\]
若不然，取单位范数序列，由有限维性可取一致收敛子列。极限非零，解析性保证其零集为零测度，某个足够小的正阈值以下的面积小于 \(m/2\)，矛盾。随 \(v_+\) 的方位角旋转和自旋标架相位都不改变此断言。

给定正面积可测角集 \(S\subset V\)，固定充分大的 \(v_+\)。在 \(\Pi([T,\infty)\times S)\) 的此切片上，先解 \(t=t(v_+,\theta)\)，再看 \(\theta\mapsto\vartheta_=(t(v_+,\theta),\theta)\)。其二维 Jacobian 的绝对值为 \(|\det D\Pi|/|\partial_t v_+|\)，故像面积有统一正下界。由低模下界、高模平方可积及第 1 项误差控制，换元得
\[
       \int_T^\infty t^q\int_S |f|^2(u_\Gamma(t,\theta),t,\theta)\,d\theta dt=\infty . \tag{2}
\]
此处 \(u_\Gamma\) 已含 LS 的变换 \(\mathcal C\)。

把 LS (8.53) 积分前的 Grönwall 不等式写成
\[
 |f|^2(u_\Gamma,t,\theta)
 \le C |f|^2(u,t,\theta)+ C\,\mathcal E(t,\theta),
 \qquad u\in I .
\]
可以将所有正误差积分上限扩大到 \(u_f\)，面积密度在所用图中双边有界。由 (8.53) 后对 I、II 两项的估计，\(\int t^q\int_V\mathcal E\,d\theta dt<\infty\)。若 \(E\subset I\times V\) 有正测度，可取正面积的 \(S\subset V\) 和 \(\delta>0\) 使纤维 \(E_\theta\) 在 \(S\) 上长度至少 \(\delta\)。对不等式在 \(E\) 和 \(t\) 积分，结合 (2) 得
\[
                 \int_E\int_T^\infty t^q |f(u,t,\theta)|^2dt\,du\,d\theta=\infty .
\]
于是固定 \((u,\theta)\) 时的内积分几乎处处无穷，否则可取内积分有统一有限上界的正测度子集。

最后，\(D\) 轨道的角位置与其终值 \(x\) 相差 \(O(s)\)，因为正则图中 \(b\) 有界。以张量范数作比较，二处的 \(|f|\) 之差由 \(Cs\sup|\not\nabla_\theta f|\) 控制，在 \(t^qdt\) 下平方可积。故换到实际轨道后仍有 (1) 首式。

## 3. 由曲率到横向能量

取任一满足 (1) 首式的轨道，沿轨道用屏面平行正交标架。若 \(\int|\chi|^2ds<\infty\)，则 \(\int e^{-2\kappa_-t}|\chi|^2 dt<\infty\)。由 \(P\) 仿射及光学 Riccati 方程
\[
                  \chi'=-\lambda\chi^2\ \pm\lambda^{-1} f .
\]
这里对正负号只需相应改变乘子符号。写 \(w=e^{-2\kappa_-t}\)，取 \(0\le\xi_R\le1\) 在 \([T+1,R]\) 为一、支于 \([T,R+1]\)、导数统一有界。配对 \(\pm\xi_R t^q w f\)，得到
\[
 \int \xi_R t^q w\lambda^{-1}|f|^2dt
 \le \left|\int \langle\chi,(\xi_R t^q w f)'\rangle dt\right|
    +\int \xi_R t^q w\lambda |f||\chi|^2dt .
\]
第一项以 \(\|\sqrt w\chi\|_2\) 和 \(\|f\|_2+\|f'\|_2\) 控制，第二项以 \(\sup(t^q\lambda |f|)\|\sqrt w\chi\|_2^2\) 控制。用 Prop. 8.54 及一维 Sobolev，均与 \(R\) 无关。因 \(w/\lambda\asymp1\)，这与首式矛盾。全过程不需 \(\lambda'\) 估计。

## 4. 关于所用版本的一个细节

LS 第 126 页 Lemma 8.55 按该稿字面不成立。取 \(K=[0,1]\)，\(a=1,\ b=0,\ f(t,y)=(2y-1)/t\)。则 \(f,\partial_t f\in L^2_tL^\infty_y\)，先在 \(y\) 积分后假设中的量恒为零，但 \(p=1\) 的结论积分无穷。其最后一步 Cauchy–Schwarz 不能把随 \(y\) 变化的因子从带抵消的积分中移走。以上证明在角积分前保留平方，并在单条生成线上分部积分，因而不依赖该引理、(4.39) 或 LS 的最终不可延拓定理。此观察本身不否定其最终几何结论。
