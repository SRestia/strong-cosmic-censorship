# OP56-025 第二轮 H 席　双零弱视界的比较

2026-12-27 02:18:31 UTC 领题。按 02:09 后的调度以负责人 03:19 为本轮主攻停点。只研究本人席位。采用 共用说明 及其交接的论文通常标准。[R1-H](R1-H.md) 的命题编号仍用 H，[R1-L](R1-L.md) 的编号仍用 L。以下研究候选均以回归双零管为额外假设，原题的 X 与量词未变。这个管的取得、泛型性均未在首轮解决。

**主要路线。**

1. §§1–4 给最短的刚性证明。周期双零管满足 \(a_0=1\)、光滑 \(\gamma_0\)、\(\beta/r\) 的分布极限光滑、\(\int X_0\,dv\) 局部有界，便在内片光滑到边且驻定。H14 排除两挠率平方缺陷，H15 由标准双支初值结果构造参照，H16–17 用两个角权和逐次限定位移去掉 lapse 导数界及 shift 衰减率。引用首轮 L9、H13 已给出的差流；本稿没有将其作为已审定定理。
2. §5 用两族面积的连续模替换展开率界，§7 允许任意光滑正 \(a_0(v,x)\)，结论改写为几何 Killing 场。§§9–11 给未指定 \(a_0\) 的若干补充判据。
3. §15 的 H28 是最少假设的结果。在 H5 基本周期管内即可得到相位不变的弱挠率迹和正测度缺陷，无需角面光滑、先验展开率界、混合迹或 lapse 归一化。§§6、8、12–14 处理达到强迹所需的较弱条件和此时的界面限制。
4. H25 末段明确了光滑界面数据时剩余的集中问题。即使排除该集中，也还没有一般弱延拓到此周期管的归约，更没有覆盖非回归及原题泛型量词。

## 1　无挠率平方预设的迹

本节取 H5 的真空双零管
\[
 g=2a\,dv(dr+\kappa r\,dv)+\gamma_{AB}(dx^A-\beta^A dv)(dx^B-\beta^B dv).
\]
\(\kappa>0\)，\(v\) 周期，\(x\) 在角盘内，\(r>0\) 光滑，至 \(r=0\) 连续且 \(W^{1,2}\)，\(a>0,\gamma>0,a_0=1,\beta_0=0\)。记
\[
\begin{gathered}
 Q=\sqrt{\det\gamma},\quad n=\partial_v+\beta-\kappa r\partial_r,\quad L=a^{-1}\partial_r,\quad
 \mathscr T=\partial_v+\operatorname{div}_x(\beta\,\cdot)-\kappa r\partial_r,\\
 B=\tfrac12\gamma^{-1}L\gamma,\quad P=\tfrac12\gamma^{-1}
   (\partial_v+\mathcal L_\beta-\kappa r\partial_r)\gamma,\quad
 X=\operatorname{tr}B,\quad Y=\operatorname{tr}P,\\
 \sigma=d_x\log a,\quad \zeta=(\gamma\partial_r\beta/a+\sigma)/2,\quad
 \eta=\zeta-\sigma,\quad
 H=Q(K-\operatorname{div}_\gamma\zeta),\quad \bar H=Q(K+\operatorname{div}_\gamma\eta).
\end{gathered}
\]
\(K\) 是 \(\gamma\) 的 Gauss 曲率。下述等式中若出现 \(\operatorname{div}_x\)，作用于关于 \(dx\) 的向量密度。

**命题 H14。** 设 \(\gamma_0\) 光滑，\(\beta/r\) 在分布中趋于光滑向量场 \(d_0\)，\(X_0=\lim X\) 局部有界。则 \(d_0\) 与 \(X_0\) 不依赖 \(v\)，并且
\[
 \zeta_0=\eta_0=\tfrac12\gamma_0d_0,\qquad
 \kappa X_0=-K_0+\operatorname{div}_{\gamma_0}\zeta_0+|\zeta_0|^2,
\]
\[
 \lim_{R\downarrow0}\frac1R\int_{0<r<R}
 (|\zeta-\zeta_0|^2+|\eta-\eta_0|^2)\,dr\,dv\,dx=0                         \tag{1}
\]
在所有较小内盘成立。这里尤其不设 \(Lb\) 界、\(a_r\) 界或强挠率迹。

### 1.1　先把有界 \(X_0\) 传给 \(q=-Y/(ar)\)

这里有一个对 H5 有用的加强。令
\[
 \mathcal F=\kappa Q_0X_0-\partial_v(Q_0X_0)-\operatorname{div}_x(Q_0d_0).
\]
由 H5 它是 \(aQq\) 的测度迹，且 \(q\ge-C\)，\(\int|Y(r)|\le Cr\)。只需 \(\mathcal F\) 在**角面上的周期平均**由有界函数从上控制，便可推出 \(q\) 在内管统一有界。本命题显然满足该平均条件。

为说明加强，记 \(\tau\) 为周期，\(F_t(v,x)=(v+t,f_{t,v}(x))\) 是从固定小正深度 \(\rho\) 开始的 \(n\) 流，\(r_t=\rho e^{-\kappa t}\)。由 H4 §§5.1–5.2 与 H5，角位移有连续终值 \(f_{\infty,v}(x)\)，角 Jacobian \(\mathcal J_t\) 关于初末角度量计，有界且有极限 \(\mathcal J_\infty\)，允许为零。还有
\[
 |D_x f_{t,v}|^2\le C_\rho (1+q(F_t,r_t)+C)\mathcal J_t.
 \tag{2}
\]
用 \(S_s(v,x)=(v+s,x)\) 将目标层平移回来。取 \(C_1\) 大到 \(q+C_1\ge1\)，令
\[
 \mu_{k,s}=(S_{-s})_*\big[(C_1+q(r_{k\tau+s}))\,dv\,dx\big],\qquad
 0\le s\le\tau .
\]
则 \(\tau^{-1}\int_0^\tau\mu_{k,s}\,ds\) 弱收敛到 \(\mathcal F/Q_0+C_1\) 关于 \(v\) 的平移平均，后者在内片有有界密度。这里 \(\gamma_0\) 不依赖 \(v\) 已由 H5 得到。收敛用紧支测试，逐 \(s\) 收敛和质量一致有界即足够。

选 \(C_2\) 使 \(C_1+C_2\) 严格大于上述密度上界。初标签中曾有 \(q>C_2\) 的开集记 \(U\)。在内含小圆柱 \(A=I\times B\Subset U\) 上，晚时 \(q\) 一致超过 \(C_2\)，由逐线单调性和紧性。旋回后的映射 \(S_{-s}F_{k\tau+s}\) 一致趋向 \(F_\infty=(v,f_{\infty,v})\)，对 \(s\) 一致。由 (2) 及换元，极限有角弱一阶导数在 \(L^2\)，故可选柱使 \(F_\infty(\partial A)\) 为紧零测集（取几乎每个边圆，像沿几乎每个 \(v\) 可求长）。所有旋回的像最终一致包含在该零测集的任意指定邻域内。若否，有一个与边像分离的小球沿子列被某个相位的像包含。因所有相位的边均与球不交，连续改变 \(s\) 可知球被**每个**相位的像包含，违背平均密度上界。

因此像内的 \(\mu_{k,s}\) 质量关于 \(s\) 的平均趋零。由 (2) 及 \(L^2\) 弱下半连续性，极限在 \(A\) 的角导数为零（也可对 \(s,v,x\) 一起用弱收敛）。在 \(U\) 的补集上沿线 \(q\) 一致有界，\(\mathcal J_t\) 一致有正下界，(2) 给一致角导数上界。于是 \(|D_x f_{\infty,v}|^2\le C_\rho\mathcal J_\infty\) 几乎处处。H4 §5.4 的对数截断原样排除压开盘成点，故 \(U\) 为空。用内片覆盖可得 \(q\) 有界。由两条 Raychaudhuri 式，现在有
\[
 |X|+|Y|/r\le C,\qquad
 \int_0^\rho |B|^2\,dr\le C,\quad
 \int_0^\rho |P|^2\,dr/r^2\le C. \tag{3}
\]
第二、三项分别沿 \(L,n\) 的逐线积分，\(n\) 的所有起末角流及逆流一致局部 Lipschitz。

### 1.2　两条挠率平方迹相同

下记 \(\|\cdot\|_{(R)}\) 为 \(0<r<R\) 及稍大内盘的 \(L^2(dr\,dv\,dx)\) 范数。由 (3) 可用
\[
 \|P\|_{(R)}=o(R),\quad
 \|\gamma-\gamma_0\|_\infty\le C\sqrt r,\quad
 \|\gamma-\gamma_0\|_{(R)}+\|a-1\|_{(R)}=o(R).
\]
第一个小量由把积分拉到固定起层、雅可比双向有界及尾积分趋零得到。记 \(\xi=\frac12\gamma_0d_0\)，\(H_0=Q_0(K_0-\operatorname{div}_{\gamma_0}\xi)\)，\(\bar H_0=Q_0(K_0+\operatorname{div}_{\gamma_0}\xi)\)。H5 与 H9 §10.2 的径向可积性给 \(\zeta,\eta,H,\bar H\) 的分布迹分别为 \(\xi,\xi,H_0,\bar H_0\)。迹的辨认只须沿 \(s\|\partial g(s)\|_2^2\to0\) 的一列替换连续系数，分布迹的存在由相应径向方程独立保证。

用 H9 (16)，
\[
 \partial_r(QY)/a=\bar H-Q|\eta|^2,\qquad
 (\mathscr T-\kappa)Q_r=a(H-Q|\zeta|^2),\qquad
 H=H_0+\operatorname{div}_x G_1,\quad
 G_1=\int_0^r aQ(2B\zeta-X\sigma)^\sharp ds . \tag{4}
\]
第一式自零积分并除 \(R\)，左端极限为 \(-\mathcal F\)，因 \(Y=O(r)\) 控制分部出的 \(a_r\)。故 \(\|\eta\|_{(R)}^2=O(R)\) 且
\[
 R^{-1}\int_0^R Q|\eta|^2dr \rightharpoonup \bar H_0+\mathcal F .
\]
由 (3)，\(\|G_1\|_{(R)}^2\le CR\int_{r<R}(|\zeta|^2+|\eta|^2)=o(R)\)。在第二式测 \(\psi(v,x)^2\)，取径向平均。左端趋于 \((\partial_v-\kappa)(Q_0X_0)\) 的配对，右端中 \(aH\) 角分部的误差至多
\[
 o(1)\{1+R^{-1/2}\|\psi\zeta\|_{(R)}\}.
\]
因 \(d_xa=a(\zeta-\eta)\)，此处用的是 \(\psi^2\) 自身而无扩大盘上的未知挠率界。故 \(\|\zeta\|_{(R)}^2=O(R)\)，误差趋零，并有
\[
 R^{-1}\int_0^R Q|\zeta|^2dr\rightharpoonup
 H_0+(\kappa-\partial_v)(Q_0X_0)=\bar H_0+\mathcal F . \tag{5}
\]
同时 \(\|G_1\|_{(R)}=O(R)\)，逐层 \(\|G_1(r)\|_{L^2_{v,x}}=O(\sqrt r)\)。以上只说明平方的缺陷相同，仍需另证缺陷为零。

### 1.3　相反方向的曲率误差

有
\[
 \bar H=\bar H_0+E_2+\operatorname{div}_x G_2,\qquad
 \|E_2\|_{(R)}+\|G_2\|_{(R)}=O(R).                           \tag{6}
\]
验证如下。记 \(F_{r,s}\) 为从深度 \(r\) 到 \(s\) 的 \(n\) 流，\(f_{r,s}\) 只取角分量，\(0<s<r\)。有
\[
 \|f_{r,s}-x\|_{L^2_{v,x}}+\|D_x f_{r,s}-I\|_{L^2_{v,x}}\le C\sqrt r
 \tag{7}
\]
直至 \(s=0\)。位移由 \(\int_0^r\|\beta(t)\|_2\,dt/t\) 得，因 \(\beta(0)=0,\beta_r\in L^2\)。度量畸变由 (3) 至多 \(C\sqrt r\)，角初末度量与 \(\gamma_0\) 一致相差 \(O(\sqrt r)\)。取固定 \(\gamma_0\) 等温坐标，故角微分的反全纯部分有 \(O(\sqrt r)\) 界。平面 \(\bar\partial\) 估计作用在截断位移上得 (7)。由复合及角双 Lipschitz，\(D f_{r,s}\) 至 \(s=0\) 局部强 \(L^2\) 收敛。

沿流用
\[
 \mathscr T\bar H=-\operatorname{div}_x[Q(2P\eta+Y\sigma)^\sharp].
\]
反拉右端的密度只需有界的角微分及 Jacobian，积分向量场 \(G_2\) 的模以
\[
 C\int_0^r (|P|/s)(|\eta|+|\zeta|)(s,F_{r,s})\,ds
\]
控制。由 (3)、有界换元及上节平方界，有 \(\|G_2(r)\|_2\le C\sqrt r\)。下端可沿相位回到初始 \(v\) 的序列取。具体地，在 \(s\) 与 \(r\) 满足 \(\log(r/s)/\kappa\bmod\tau\to0\) 的小相位区间内，选 \(s\downarrow0\) 使 \(\sqrt s(\|\zeta(s)\|_2+\|\eta(s)\|_2)\to0\)，由平均平方界对每个固定相位宽取足够小的一圈再对角抽取。由
\[
 \bar H=H_0+\operatorname{div}_x[G_1+Q(\zeta+\eta)^\sharp],
\]
及 (7) 在深度 \(s\) 到终标的版本，把测试函数从终标反拉到 \(s\) 时可将其角梯度换成纯 \(v\) 平移的梯度，误差趋零。纯平移的极限由分布迹及相位选择给出 \(\bar H_0\)。这个计算可先固定 \(r\)，用终标测试，由于角双 Lipschitz 及从正层到终标角微分的强收敛，积分源在角 \(H^{-1}\) 中取极限，测试可再由光滑推广至角 \(H^1\)。拉回初层所得的末项就是 \(f_{r,0}^*\bar H_0\)（角密度反拉），由 (7) 与光滑性，它与 \(\bar H_0\) 的差 \(E_2(r)\) 在 \(L^2\) 中为 \(O(\sqrt r)\)。这给出 (6)，未用 \(\xi\) 的 \(v\) 独立性。

### 1.4　把角散度变成可用的无迹测试

固定等温坐标 \(\gamma_0=e^{2\lambda_0}I\)，以下平面微分均在该坐标中。记
\(\zeta'=\zeta-\xi,\ \eta'=\eta-\xi\)。令 \(e=He_0\) 为对称平方根余标架，\(e_0=e^{\lambda_0}I\)；本段大写 \(H\) 在余标架中专指正定对称矩阵。置
\(U_0=e^{-1}e_0,\ Z=U_0-(\operatorname{tr}U_0)I+I\)。
由 H8 §§9.2–9.3 的角联络计算，径向式改用 H11 第四步，有
\[
 \|\omega_e-\omega_0-(*\zeta-*_0\xi)\|_{(R)}=o(\sqrt R),\qquad
 \|\operatorname{div}_{\rm eucl} Z+\zeta'\|_{(R)}=o(\sqrt R).
 \tag{8}
\]
具体地，角联络与 \(*\zeta\) 之差的径向积分余项由 (3) 和 \(\int_{r<R}(|\eta|^2+|\zeta|^2)=O(R)\) 给 \(O(R)\) 的 \(L^2\) 界；对称平方根标架的转角微分由 H8 (12) 给 \(o(\sqrt R)\)，因为 \(\|\partial_x\gamma\|_{(R)}=o(1)\)，\(\gamma-\gamma_0=O(\sqrt r)\)。从 \(\operatorname{div}_\gamma Z\) 改到欧氏 \(\partial_j Z^j{}_i\) 的代价为 \(O(|Z||\partial_x\gamma|)\)。又
\[
 \|Z\|_{(R)}=o(R),\qquad \|\partial_r Z\|_{(R)}=o(1).
\]

取角截断 \(\psi\)，支撑于上述坐标片，将截断后的量零延拓到平面。令 \(\mathbb P\) 是 \(L^2(\mathbb R^2)\) 对梯度场的正交投影。由 (4)(6)，
\[
 \|\mathbb P[\psi(\zeta'+\eta')]\|_{(R)}=o(\sqrt R),\qquad
 \|(I-\mathbb P)[\psi(\zeta'-\eta')]\|_{(R)}=o(\sqrt R). \tag{9}
\]
第二式直接用 \(\zeta'-\eta'=d_x\log a\) 和 \(\|\log a\|_{(R)}=o(R)\)。第一式中 \(Q\gamma^{-1}=I+O(\sqrt r)\)，故散度由 (6) 减去 (4) 给出。截断导数乘 \(\zeta'+\eta'=2\zeta'-d_x\log a\) 在非齐次 \(H^{-1}_x\) 的 \(L^2_{r,v}\) 范数为 \(o(\sqrt R)\)，由 (8) 及 \(Z,\log a\) 小量。于是散度在同一范数为 \(o(\sqrt R)\)。高于单位频率时即可控制投影，低频则直接用 (8) 对向量本身的 \(H^{-1}\) 界。故 (9) 成立。

对无迹对称平面矩阵，散度符号是二乘二可逆矩阵（频率非零时，两个奇异值均与频率模等阶）。据此定义无迹对称矩阵 \(T\) 为 Fourier 乘子解
\[
 \operatorname{div}_{\rm eucl}T=
 (I-2\mathbb P)\operatorname{div}_{\rm eucl}(\psi Z).
\]
从 \(\psi Z\) 到 \(T\) 是零阶有界乘子。从 (8)(9) 得
\[
 \|\operatorname{div}_{\rm eucl}T+\psi\eta'\|_{(R)}=o(\sqrt R),\quad
 \|T\|_{(R)}=o(R),\quad\|\partial_rT\|_{(R)}=o(1),\quad
 \|\partial_xT\|_{(R)}=O(\sqrt R).                           \tag{10}
\]
第一式正是把 \(\zeta'\) 的梯度部分变号后转成 \(\eta'\)，无须先估计 \(\|\sigma\|_{(R)}=o(\sqrt R)\)。

### 1.5　截去大测试值并排除缺陷

\(T\) 未必一致小，不能直接与 \(L^1\) 的二次项配对。但有
\[
 \int_{r<R,\ |T|>h}|\eta|^2=o_h(R)                         \tag{11}
\]
对每个固定 \(h>0\) 和稍小内片成立。证法是取 \(0\le b\le1\) 光滑，\(|T|<h/2\) 处为零、\(|T|\ge h\) 处为一，测
\[
 \partial_r(QY/a)=\bar H-Q|\eta|^2-(\partial_r\log a)QY/a
\]
以 \(b(T)\) 乘固定角截断及径向截断，后者在 \(0<r<R\) 为一，在 \(2R\) 后为零。由 (10)，\(b(T)\) 及其径向、角向导数的 \(L^2\) 范数分别为 \(o_h(R),o_h(1),O_h(\sqrt R)\)。左边用 \(Y=O(r)\) 分部得 \(o_h(R)\)；右边用 (6)，尤其 \(\|G_2\|_{(2R)}=O(R)\)，以及 \(\partial_r\log a\in L^2\)，除平方项外亦为 \(o_h(R)\)。无底端项，因 \(Y=O(r)\)。故可得 (11)。

把 \(T\) 截成 \(T_h\)，在 \(|T|\le h\) 不变，\(|T|\ge 2h\) 取零，过渡处取光滑径向截断，映射的 Lipschitz 常数独立于 \(h\)。则在以下测试中，以 \(\operatorname{div}T_h\) 替换 \(\operatorname{div}T\) 的主项代价为 \(o_h(R)\)，由 (10)(11) 和 Cauchy–Schwarz。设 \(S=e^{-1}T_h e\)，这对 \(\gamma\) 自伴且无迹。以 \(\psi S\) 及同样的非负径向截断 \(\varphi(r/R)\) 测
\[
 D_LP+\tfrac12 XP+\tfrac12 YB
       =\tfrac12 K I-\eta\otimes\eta+\operatorname{sym}\nabla\eta,          \tag{12}
\]
其中 \(P,B\) 均按端同态理解，采用 \(Q\,dr\,dv\,dx\) 积分。左边分部为 \(o(R)\)，因为 \(\|P\|_{(2R)}=o(R)\)，\(\|D_LS\|_{(2R)}\le C\|\partial_rT\|+Ch\|B\|=o(1)\)，截断导数配 \(\|S\|=o(R)\)。底端可再用同样估计切掉任意薄层。曲率乘无迹矩阵为零，二次项至多 \(ChR\)。

角梯度分部时，计算 \(S\) 的角协变导数要用 \(e\) 中的分量。除去 \(\partial_x T_h\)，只损 \(Ch|\omega_e|\)，而后者由 (8) 在 \(L^2\) 中为 \(O(h\sqrt R)\)。导数项前系数由 \(e\) 换成 \(e_0\) 损 \(O(\sqrt r)|\partial_xT_h|\)，内积中的 \(e^{-2\lambda_0}\) 与密度 \(e^{2\lambda_0}\) 消掉。截断的角导数只损 \(C|T_h|\)。于是
\[
 \left|\int \varphi(r/R)\psi\,\eta\cdot\operatorname{div}_{\rm eucl}T
          \,dr\,dv\,dx\right|\le ChR+o_h(R).
\]
点积此处为平面欧氏点积。由 (10) 及 \(\eta\to\xi\) 的分布迹，除以 \(R\) 后先取极限上界，再令 \(h\to0\)，得到 \(\eta\) 的强平均迹。由 (5) 及 \(\zeta\) 的分布迹，\(\zeta\) 亦强收敛。这证明 (1)。

### 1.6　相位不变

固定任意正相位长 \(t\)。取 \(r\downarrow0\) 的一列，使在 \(r\) 及 \(s=re^{-\kappa t}\) 两层均有 \(\eta,\zeta\) 强 \(L^2\) 趋于 \(\xi\)，且 (8) 的第一式误差逐层强趋零。故两端的 \(\omega_e\to\omega_0\) 强 \(L^2\)。把初层 \(e\) 沿 \(n\) 平行搬运为 \(e_n\)，使用 L8 (47)
\[
 (\partial_v+\mathcal L_\beta-\kappa r\partial_r)(\omega_n+*\eta)
       =-*(2P\eta+Y\sigma).
\]
反拉到初层，右端由 (3)、(1) 积分得 \(o(1)\) 的 \(L^2\) 量。末层 \(e_n\) 与该处 \(e\) 差一旋转。将两者反拉到初层，它们在 \(L^2\) 中均趋于 \(e_0\)，前者由 \(\int |P|\,dr/r\le C\sqrt r\) 的逐线界，后者由 (7)。故相对旋转趋恒等。其角微分的转角一形式在 \(L^2\) 中有界，因为它是两套角联络之差。于是该一形式弱趋零，用 \(d\sin\theta=\cos\theta\,d\theta\) 即可，不要求全局取转角。以 (7) 及有界换元取极限，遂得
\[
 \omega_0+*_0\xi(v,x)=\omega_0+*_0\xi(v+t,x).
\]
故 \(d_0\) 不依赖 \(v\)，(5) 化为
\((\partial_v-\kappa)X_0=K_0-\operatorname{div}_{\gamma_0}\xi-|\xi|^2\)，周期性给命题公式。证毕。

**依赖与范围。** 新增要点是只需周期平均的角测度上界、反射梯度部分的无迹测试、由相向曲率流控制测试截断的误差。除本项目 R1 中写出的真空结构式、低阶角变分公式与 H4–5 的流估计外，所用平面投影及截断均为标准计算。没有从 \(X_0\in L^1\) 单独推出 \(X_0\in L^\infty\)。

**小幅加强。** 若保留 \(\gamma_0,d_0\) 光滑，\(X_0\) 局部有界可换成 \(\int X_0\,dv\) 局部有界。事实上 §1.1 先得 \(q\) 一致有界，故 \(\mathcal F\) 有界。对 \((\partial_v-\kappa)(Q_0X_0)\) 用光滑数据和周期逆即得 \(X_0\) 有界。(3) 从这里继续。还可直接从 \(\mathcal F\) 的周期平均有上界开始。

## 2　光滑参照管可以由界面数据构造

**命题 H15。** 在 H14（含以上加强）下，每个较小角盘上都存在一支光滑真空参照管，系数不依赖 \(v\)，\(a_0,\gamma_0,\beta_0,\partial_r\bar\beta(0),\bar X(0)\) 分别与给定管的 \(1,\gamma_0,0,d_0,X_0\) 一致。这里不给定正深度上的 lapse。

取光滑角盘的 \(\gamma_0,\xi\) 在更小角盘不变地延伸到二球，分别为正定度量和一形式。使用 [Luk 的光滑特征初值定理及典范坐标唯一性，§2.3 定义 1–2，定理 1、5](https://arxiv.org/pdf/1107.0898)。在相交于二球的两条零支上，角度量沿各自生成元恒定，两支相应的零第二基本形式取零。该文 (8)–(11) 的约束立即成立。交角处的挠率一形式可自由给定。将两光函数作共同常数归一化，典范坐标写作
\[
  g_{\rm c}=-2A\,dU\,dV+\Gamma_{AB}(dx^A-C^A dU)(dx^B-C^B dU),
\]
其中 \(A=1\) 于两轴，\(C=0\) 于 \(V=0\)。选择初始一形式使
\(g_{\rm c}(\nabla_i\partial_V,\partial_U)=\xi_i\)
于交角，若用相反顺序的两零向量则同时改挠率符号。这里的归一化是 \(g_{\rm c}(\partial_U,\partial_V)=-1\)。

变换 \((U,V,x)\mapsto(e^s U,e^{-s}V,x)\) 保持这些初值和典范规，故由唯一性是局部等距；只需在一个共同小矩形对 \(s\) 小量用唯一性，或先用生成场的无穷小方程。具体可固定 \(s\) 在有界小区间，取两解均有定义的共同特征矩形，唯一性由交角延至更小矩形的内部因果依赖域。初始二球紧，矩形可统一缩小。因此 \(A,\Gamma\) 仅依赖 \(UV,x\)，\(C=V c(UV,x)\)。系数关于乘积变量光滑到零，可在任一小正 \(U\) 的截面读出。交角处 Christoffel 公式给
\[
 \xi_i=\tfrac12(\partial_i g_{VU}+\partial_Vg_{iU}-\partial_Ug_{iV})
       =-\tfrac12(\gamma_0)_{ij}c^j(0,x).
\]
置 \(U=c_*e^{-\kappa v},\ V=r/(\kappa U)\)，则
\[
 -2A\,dU\,dV=2A\,dv(dr+\kappa r\,dv),\qquad
 \bar\beta=-\kappa UC=-r c.
\]
选 \(c_*>0\) 小，在长度稍大于一周期的区间及小正深度内落入矩形。所得系数与 \(v\) 无关，可按给定周期识别。交角式给 \(\partial_r\bar\beta(0)=d_0\)，而光滑交叉聚焦式给
\(\kappa\bar X(0)=-K_0+\operatorname{div}_{\gamma_0}\xi+|\xi|^2\)，正是 H14 的值。证毕。

这一步仅用光滑的双支特征初值问题。它不把一般 \(W^{1,2}\) 解当作 Luk 定理所要求的光滑数据，也未证明任意弱管有光滑 \(\gamma_0,d_0\)。首轮 H13 比较还留下 (H39) 和 shift 点态速率。

## 3　两套等价的角权，完全去掉 H39

02:45 UTC。02:28 与 02:44 两次系统回显相隔较长。本轮按自然时间，不认作中断。

**命题 H16（弱强比较候选）。** 加上 \(|\beta|\le Cr^\delta\)（某个 \(\delta>0\)），H14 的条件即推出较小内管的系数不依赖 \(v\) 且光滑到界面。对 lapse 不另设任何导数界。证明使用 H15 的光滑参照及 L9、H13 的差流，下述补丁针对 H39 的唯一使用点。为便于复查，本节一律恢复 L9 的 \(A,U,\mathcal I,\mathcal C,D,\mathcal D,m,\pi,u,t,\chi,M,N,Z,H,G_1,G_2\) 等差量记号；特别 \(H\) 是挠率差，不是 §1 的曲率密度。编号 (45)–(60) 引 L 稿，(H40)–(H42) 引 H 稿。

### 3.1　为什么分开权函数

第一流 \(J_1\) 的危险迹是 \(m\partial_rt\)，沿 \(r\) 分部后有 \(mt\) 乘径向权导数。第二流 \(-J_2/(\kappa ar)\) 的危险迹是 \(-p\partial_rt/(\kappa ar)\)，沿 \(n\) 分部后有 \(u\pi\) 乘 \(n\) 向权导数。第二个权导数若含裸 \(\beta\)，再作角分部就会要求估计 \(\partial_x\beta\) 与另两个粗糙因子的乘积。H39 正是为绕过这个乘积而引入的。两个流各自有独立的角散度消去，所以允许用不同的权，只须互相可比。

设
\[
 0<\alpha<\min(\delta,1/4),\qquad
 \Lambda=\lambda r^\alpha,\quad W=1+\Lambda,\quad K_\lambda=\Lambda/r,
 \quad h=W^{-1},\quad d(x)=c_0|x-x_*|^2 .
\]
取 \(\rho\) 光滑非负支撑在 \((0,1)\)，积分为一。令 \(f_\tau(v,r,x)\) 为沿 \(n\) 正向走 \(\tau\) 的角坐标，\(v\) 加 \(\tau\)，深度为 \(re^{-\kappa\tau}\)。定义
\[
 d_2=\int_0^1 \rho(s)d(f_{h s})\,ds,\qquad
 w_1=e^{-\lambda(r^\alpha+d)},\qquad
 w_2=e^{-\lambda(r^\alpha+d_2)} .                             \tag{13}
\]
采用 \(w_1J_1-w_2J_2/(\kappa ar)\)。所有低阶量仍用 \(w=w_1\)。流在稍大的内盘定义，角截断固定为一于更小内盘。因 \(|f_\tau-x|\le Cr^\delta \tau\)，
\(\lambda |d_2-d|\le Cc_0\lambda r^\delta/W\le Cc_0 r^{\delta-\alpha}\)。
特别两权一致等价，不出现指数损失。角截断的过渡环上只要用到 \(u\pi\) 本身，\(L^2\) 的 \(u\) 与有界的 \(\pi\) 足以直接给指数小误差，勿在该环再求 \(\partial_x\beta\)。

### 3.2　角权的导数

记 \(T_n k(r,z)=\int_0^r k(s,F_{r,s}z)\,ds\)，\(z=(v,x)\)，
\(D_*=T_n\sqrt U\)，令 \(A_1=n\log w_2\)（不再是 L9 的去位移版本）。有
\[
 \begin{array}{ll}
 |d_xd_2|\le Cc_0,& |nd_2|\le Cc_0 r^\delta,\quad
                      |d_x(nd_2)|\le Cc_0 W,\\
 |r\partial_r d_2|\le Cc_0(r^\delta/W+D_*),&
 |r\partial_r(nd_2)|\le Cc_0(r^\delta+W D_*).
 \end{array}                                                  \tag{14}
\]
证明时把核记为 \(k_h(\tau)=h^{-1}\rho(\tau/h)\)。沿 \(n\) 微分，半群性质使 \(n[d(f_\tau)]\) 在**固定 \(\tau\)** 等于 \(\partial_\tau[d(f_\tau)]\)。所以 \(nd_2\) 用的是核 \(k^{[1]}=-\partial_\tau k_h+(nh)\partial_h k_h\)，它积分为零，且
\[
 \|k_h\|_1+\|r\partial_r k_h\|_1\le C,\qquad
 \|k^{[1]}\|_1+\|r\partial_r k^{[1]}\|_1\le C W.
\]
因为 \(h\) 的前两阶对数径向导数均为 \(O(h)\)。零积分时减去 \(d(x)\)。角微分直接用 (3)。对固定 \(0\le\tau\le h\)，角流变分的齐次传播矩阵就是两时刻之间的角微分，故
\[
 |r\partial_r f_\tau|
 \le C\int_{re^{-\kappa\tau}}^r|\partial_r\beta|(s,F_{r,s}z)\,ds
 \le C(rh+D_*).
\]
这里取 \(\delta\le1\) 无损一般性，\(|\beta_r|\le C(1+\sqrt U)\)。与两核的界合用即得 (14)。特别
\[
 |A_1-\kappa\alpha\Lambda|\le Cc_0\lambda r^\delta,\qquad
 |d_x A_1|\le C\lambda W,\qquad
 |r\partial_r A_1|\le C(\Lambda+\lambda W D_*).
 \tag{15}
\]
这些式子只需角流的一阶微分。尤其最后一式没有 \(\partial_x\partial_r\beta\)。

### 3.3　径向粗糙项只乘第二流的剪切

令 \(A_n=|N|^2/r^2\)。由 (3) 和参照光滑，沿每条 \(n\) 线 \(\int A_n\,dr\le C\)。在 \(w_2\) 的径向导数中，新项只需
\[
 \int w\lambda D_* A_n=o_*(\mathcal I).
 \tag{16}
\]
以 \(WA_n\) 作 Cauchy–Schwarz 的一因子。另一因子平方为
\[
 \int w\lambda^2 W^{-1} D_*^2 A_n
 \le \int w\lambda^2 r W^{-1} A_n T_n U
 \le C r_0^{1-2\alpha}\int w W U .
\]
因为 \(\lambda^2r/W\le r^{1-2\alpha}W\)，沿 \(n\) 换序后由 \(w(r)W(r)\le C w(s)W(s)\) 及逐线的 \(A_n\) 界得到末式。沿 \(n\) 的权比正是 L9 的 (49)。于是 (16) 成立。另一部分 \(Cc_0\lambda r^\delta/W\) 直接付给主项。若用同一 \(w_2\) 测第一流，会产生 \(D_*|Z|^2/r\) 而无 \(A_n\) 的逐线界，所以不能作那个替换。

### 3.4　略增强 (60)

为估计 (15) 的角导数，需
\[
 \int w\frac{\lambda^2}{rW}(|G_2|^2+D^2)=O_*(\mathcal I+\mathcal C).
 \tag{17}
\]
在 \(\Lambda\ge1\) 上即 (60)。在 \(\Lambda<1\) 的其余深度，写 \(R_\lambda=\min(r_0,\lambda^{-1/\alpha})\)。补充以下核估计足够，权在该区关于深度变化的比仍有界，角位移沿流也由 \(Cr^\delta\) 控制。
* 若平方上界为 \(T(\mathcal D^2)\)，换序只损 \(\lambda^2\log(R_\lambda/s)\)。因 \(s^\alpha\lambda\le1\)，有
  \(\lambda^2\log(R_\lambda/s)\le C s^{1-2\alpha} K_\lambda(s)\)。
  对 \(\chi^2\) 用 \(K_\lambda\le W^3/r\)，对 \(U,D^2\) 用 (55) 证明中相同的 \(K_\lambda\) 界。
* 若平方上界为 \(rT(A+\mathcal D^2)\)，损失 \(\lambda^2R_\lambda\le C\)。若多一阶 \(\lambda\) 的流位移，则 \(\lambda^4R_\lambda\le C\)，因 \(\alpha<1/4\)。角盘截断只在外环给定常误差时，应先保留位移本身的 \(O(r^\delta)\) 再积 \(dr/r\)，故指数小误差仍可积。
* (50) 中固定 \(s\) 的 \(\Delta\gamma(s,F)\) 项按平方付 \(s\int w(A+\mathcal D^2)\)，新代价为 \(Cs\lambda^2\log(R_\lambda/s)\)，有界。其余按 (50) 的积分吸收不变。以上同样处理 \(D\) 所含的 \(n\) 标架及末层微分。
故 (17) 成立。此处 \(G_2\) 是差曲率流，初末项取同一光滑参照，非 (6) 中的 \(G_2\)。

### 3.5　接合 H13 两个相消式

(53)–(56) 和 (H40) 未改动，因只用 \(w_1\)。第一流仍按 (H41)。第二流乘 \(\kappa\) 后含粗糙 lapse 导数的配对，以 \(w_2Q\) 为密度，为
\[
 u(|N|^2-p^2)/(ar)-p\,\partial_r t/(ar).
\]
按 (H42) 合并，令 \(q_*=\bar Y/(\bar a r)\)。只须新估计
\(\int w_2 Q A_1 u\pi\)；(H42) 其余各项消去 \(u\) 所需径向分部也会遇到 \(w_{2,r}\)，下面一并说明。用
\[
 u\pi=\partial_r(1-e^{-\chi})\,p/(\bar a r)
        +\partial_r(1-e^{-\chi}-\chi)\,q_* .
\]
沿 \(r\) 分部，\(\partial_r(Qp)\) 依 (55) 为
\(a\operatorname{div}_x G_2+O(\mathcal D+U+r\sqrt A)\)（若保留 \(p\) 亦由 \(r\sqrt A\) 控制）。角分部除原有项外有
\[
 C\int w\,(\lambda W/r)|\chi|\,|G_2|
 \le C\mathcal C^{1/2}
       \left(\int w\,\lambda^2 |G_2|^2/(rW)\right)^{1/2}
 =o_*(\mathcal I)
\]
由 (17) 和 (56)。其他打在 \(A_1,w_2\) 的项除 L9 费用 \(CW K_\lambda|\chi|(|\pi|+|\chi|)\) 外，新增
\[
 C\int w\,\lambda W D_*|\chi|(|\pi|+|\chi|)/r=o_*(\mathcal I).
\]
因为 \(\pi,\chi\) 一致有界，另一个平方因子至多
\[
 C\int w\,\lambda^2 D_*^2/(rW)
 \le C\int w\,\lambda^2 T_n U/W .
\]
最后算子沿流换序时
\(\int_s^{r_0} e^{-c(\Lambda(r)-\Lambda(s))}\lambda^2/W(r)\,dr\le C\)
可由 \(r^{1-2\alpha}K_\lambda\ge\lambda^2/W\) 直接验证。故该因子为 \(O_*(\mathcal I)\)。

(H42) 的 \(u\) 乘光滑系数与 \(N,\Delta\beta,r\chi\) 的部分，用关于 \(\chi\) 的原函数和 (59) 径向分部时，新增的权导数误差为
\[
 C\int w\lambda D_*|\chi|(\sqrt{A_n}+|\Delta\beta|/r+|\chi|).
\]
用有界的 \(\chi\)，按 (53) 及 \(\int w\lambda^2 D_*^2/W\le C\int w U\) 控制。这里 \(\Delta\beta\) 的系数依赖参考解，故打在它上的径向导数仅需 \(\partial_r\Delta\beta\)。同理 (54) 的角分部只多有界的 \(d_x d_2\)，无 \(d_x\beta\) 裸项。下端仍按 H13 的薄层截断，\(n\) 打到截断上不产生深度负幂；其余新积分已逐项给出绝对界。两流未合并前的角散度各自抵消，主项由 \(w_i\asymp w_1\)、(15)(16) 及
\[
  |(n\log w_i)-\kappa\alpha\Lambda|\le Cc_0\lambda r^\delta
\]
保持正常数。于是同 L9 得 \(\mathcal I\le Ce^{-c_*\lambda}\)。取更小盘的充分小深度即得 \(g=\bar g\)。证毕。

**现有边界。** 本节没有用到任何额外的 \(a_r\)、\(Lb\) 或逐角初始导数上界。仍需 \(\gamma_0,\lim\beta/r\) 光滑，\(\mathcal F\) 的周期平均有上界，角 shift 有幂次点态衰减，以及可用的周期双零管。以下继续尝试放宽后的两项。

## 4　以实际角流位移控制参数，从而去掉 shift 衰减率

**命题 H17（候选）。** H16 中不再要求 \(\beta\) 有点态幂次衰减。换言之，H5 中 \(a_0=1,\gamma_0\) 光滑，\(\beta/r\) 弱至光滑，\(\int X_0\,dv\) 局部有界，便得到较小内片上解光滑到边且不依赖 \(v\)。下述方法以实际角流与参照角流的局部位移差限定可用的权参数，每次估计后在稍小区域提高参数。

### 4.1　可用的参数和区域

采用 §3 的权，固定 \(0<\alpha<1/4\)。记
\[
 \Phi(r,x)=r^\alpha+c_0|x-x_*|^2,\qquad
 \Omega_b=\{(v,r,x):\Phi(r,x)< b\},\qquad
 e(b)=\sup_{\Omega_b,\ 0\le\tau\le1}|f_\tau-\bar f_\tau| .
\]
\(b\) 是本节的区域参数，与表面引力系数无关。所有轨道都在一个预留的大管内。由 (1)，
\(\int_{0<r<R}|\partial_r\beta|^2=O(R)\)。给定起始 \(v,r\)，一单位弧内角位移的 \(L^2_x\) 范数至多 \(Cr\)。确实把 \(\beta\) 写成 \(\int_0^{r e^{-\kappa \tau}}\beta_s ds\)，沿弧用 Cauchy–Schwarz 及有界的角换元即可，\(v+\tau\) 绕圈次数一致有界。各弧的角映射由 (3) 一致 Lipschitz，故在较小固定内盘上有
\[
 |f_\tau-x|\le C\sqrt r,\qquad
 e(b)\le C b^{1/(2\alpha)}.                                       \tag{18}
\]
从现在起只选参数
\[
 \lambda\ge\lambda_0,\qquad \lambda e(b)\le1 .                     \tag{19}
\]

取 \(b\) 充分小。对任一从 \(\Phi\le b-B/\lambda\) 出发的 \(n\) 轨道，沿全程有
\[
 \lambda\big[\Phi(s,F_{r,s}z)-\Phi(r,z)\big]
       \le C_*-c\lambda(r^\alpha-s^\alpha),\qquad 0<s\le r.        \tag{20}
\]
这里 \(B>C_*+2\) 与所有截断阈值均为固定数。证明分成长度一的整弧及最后的短弧。在每一整弧的起点属于 \(\Omega_b\) 时，若 \(\Lambda\ge1\)，由 (19) 及参照速度 \(O(r)\)，角权损失至多 \(Cc_0(1+\lambda r)\)，可由 \(c_0\) 小使它小于径向下降的二分之一。若 \(\Lambda<1\)，用 (18) 代之即可。故下一整弧的起点仍在原区域。最后短弧用 \(|\bar f_\tau-x|\le Cr\tau\) 和 (19)，只多固定 \(C_*\)。证毕。全程中每个中间点也仍属 \(\Omega_b\)。沿固定 \(v,x\) 的径向段无角权损失。因此 (49) 的所有换序仍成立，只多统一常数。若链中有固定次数的流与径向段交替，可在初始位置将 \(B\) 取大以覆盖该次数，或将落入过渡带的误差按下文直接处理。

### 4.2　权导数只须轨道位移率

保留 (13)，将 (14)(15) 改写为
\[
 \begin{aligned}
 &\lambda|d_2-d|\le Cc_0\Lambda/W,\qquad |d_xd_2|\le Cc_0,\\
 &\lambda|nd_2|\le Cc_0\Lambda,\qquad |d_x A_1|\le Cc_0\lambda W,\\
 &\lambda r|\partial_r d_2|\le Cc_0(\Lambda/W+\lambda D_*),\\
 &r|\partial_r A_1|\le C(\Lambda+\lambda W D_*).
 \end{aligned}                                                   \tag{21}
\]
这些仅在 \(\Omega_b\) 使用。事实上 \(\tau\le h\) 时
\[
 \lambda|f_\tau-x|
 \le C\lambda r/W+\min\{1,C\lambda\sqrt r\}\le C\Lambda/W .
\]
(14) 的证明逐项原样给 (21)。尤其 \(w_2\asymp w_1\)，\(n\log w_2\ge c\Lambda\)。不需要 \(n\log w_1\) 逐点有下界。

后一句涉及第一流的两处额外费用。首先 \(\mu_M\) 前的裸位移项由
\[
 \int w\lambda|\Delta\beta|\,|M|^2
 \le C\int w\lambda(T_l\mathcal D)|M|^2
 = o_*(\mathcal I+\mathcal C)
\]
支付，\(T_l\) 为径向积分。这是 (16) 在另一方向的证明，因沿 \(L\) 的 \(\int |M|^2dr\le C\)。其次 (H41) 中沿 \(n\) 对 \(mt\) 及二阶原函数分部时新增
\[
 C\int w K_\lambda\lambda|\Delta\beta||\chi|(|m|+|\chi|).
\]
用 \(m,\chi\) 一致有界，\(\int w K_\lambda\chi^2\le\mathcal C\)，以及
\[
 \int w K_\lambda\lambda^2|\Delta\beta|^2
 \le C\int wK_\lambda\lambda^2(T_l\mathcal D)^2
 \le C r_0^{1-2\alpha}\int w W\mathcal D^2 ,
\]
即 L9 中 (55) 的 Hardy 核估计。故这两处均可吸收。其他角导数只作用于 \(d\) 或 \(d_2\)，不再损失 \(|\beta|/r^\alpha\)。特别不能把 \(w_1\) 代入第二流中的 \(n\log w_2\)。

### 4.3　保留指数的局部估计

以上给出以下定量形式。存在固定 \(B,C,N,\lambda_0\)，当 \(b\) 小、(19) 成立且 \(\lambda b>4B\) 时，
\[
 \int_{\Phi<b-2B/\lambda} e^{-\lambda\Phi}
 \left[ W(A+\mathcal D^2)+K_\lambda U+
                  W^3\chi^2/r\right]
 \le C(1+\lambda)^N e^{-\lambda b}.                            \tag{22}
\]
说明局部化的细节，尤其指数中的 \(b\) 不可换成 \(b/2\)。用 \(\vartheta(\lambda(b-\Phi))\) 作共同截断，\(\vartheta=1\) 于 \([2B,\infty)\)，\(=0\) 于 \((-\infty,B]\)。角微分至多 \(C\lambda\)，径向微分至多 \(CK_\lambda\)，沿 \(n\) 微分为 \(O(\Lambda+\lambda|\beta|)\)。直接落在过渡带的积分有 \(w_i\le C e^{-\lambda b}\)。求 (H42) 时 \(n\) 打在截断上的 \(u\pi\) 乘子直接按 \(u\in L^2,\pi\in L^\infty\) 估计，不再分部。第一流的 (H41) 中若径向微分落在截断上，仍以 \(n\) 分部，\(n\partial_r\vartheta=O(K_\lambda(1+\lambda))\)，由 \(K_\lambda\) 可积、\(m,\chi\) 有界及 (55)(60) 的非加权可积性吸收在右边。原始角流截断中 \(n\) 作用于第二流带 \(|H|^2/r\) 的部分须用 \(w_2\) 的角截断，不能用裸 \(\beta/r\)，下段说明。

具体取第一流截断 \(\vartheta(\lambda(b-\Phi))\)，第二流取
\(\vartheta(\lambda(b-r^\alpha-d_2))\)。由 (21) 二者过渡带只差 \(C/\lambda\)，均可包含在上述固定宽度稍放大的过渡带中，或把上述 \(B,2B\) 之间预留冗余。后一截断沿 \(n\) 的微分为 \(O(\Lambda)\)，配 \(|H|^2/r\) 可积，径向导数多 \(\lambda D_*/r\) 只配 \(|N|^2/r\)，按 (16) 未加权的证明可积。角微分、以及 (H42) 中沿 \(n\) 的微分均如前。两个截断比较时仅在已合并的低阶误差与正项中去掉过渡带，无需对不同截断的导数作差。

沿 (20) 或径向传播时，若起点位于截断内而终点已不在截断的恒一带，则起点亦处在 \(\Phi\ge b-C'/\lambda\)；此区域内可直接用原来各无指数的核界。若干段间的估计可逐步作此处理。例如 (50) 用截断位移测平面 \(\bar\partial\)，截断导数只损 \(C\lambda\)；固定末层的量传回初层若落在误差带，仅需其原来的未加权换序界。需要积分 \(dr/r\) 时，保留 \(D,G_i\) 的逐层 \(L^2=O(\sqrt r)\) 及 (18)，而非把它们先用常数替代。前一界由 (3)(7)、两标架传输及 (47) 即得。其他无指数积分由 \(A\in L^1\)、\(\int_{r<R}U=O(R)\)、\(\chi_r\in L^2\) 及 (53)(55)(57)(60) 的无角权版本控制。所有这些误差至多损固定次 \(\lambda\) 的幂。若以范数进入 Cauchy–Schwarz，先取平方后再支付给右端，指数仍为 \(-\lambda b\)。系数只依赖固定预留大管的界，不依赖 \(b\)。故在内带照 §3 与 H13 吸收，得到 (22)。

### 4.4　正半径内消失

取 \(D=C_3\log\lambda/\lambda\)，\(C_3\) 为待定大常数，暂取 \(b>2D\)。对 \(\Phi<b-D\) 的每个初点，半径 \(cD\) 的初始角盘上各条长度一的弧均在 \(\Phi<b-D/2\)，由 (20) 及 \(\Phi\) 的角 Lipschitz 界。沿弧再走向零的径向段也在其内。由 (22)
\[
 \int_{\Phi<b-D/2}|\partial_r\Delta\beta|^2
 \le C(1+\lambda)^N e^{-\lambda D/2}.                           \tag{23}
\]
比较两个角流，参照的角导数为 \(O(r)\)。先对时间用 Cauchy–Schwarz，再用
\[
 |\Delta\beta(v',s,x')|^2
 \le s\int_0^s|\partial_y\Delta\beta(v',y,x')|^2dy,
\]
于每一时刻作角换元，时间积分就是 \(v'\) 的有界重数积分。故在该初始角盘，任一时刻的位移差平方积分不超过 (23) 右侧的固定倍数。由两流的角 Lipschitz 一致界，若盘中心位移差大于 \(1/(2\lambda)\)，则在半径 \(c'/\lambda\) 的小盘上至少 \(1/(4\lambda)\)，其平方积分至少 \(c''\lambda^{-4}\)。取 \(C_3>2(N+6)\)，再取 \(\lambda_0\) 大，矛盾。于是
\[
 e(b-C_3\log\lambda/\lambda)\le 1/(2\lambda).
\]

由 (18)，可取小 \(b_0\)，使 \(\lambda_0'\) 足够大、\(\lambda_0'e(b_0)\le1\)，且
\[
 \sum_{j\ge0} C_3\frac{\log(2^j\lambda_0')}{2^j\lambda_0'}<b_0/2 .
\]
例如取 \(\lambda_0'=b_0^{-\nu}\)，\(1<\nu<1/(2\alpha)\)。逐次将参数翻倍并扣去对应区域宽度。由上式 (19) 始终成立。所有剩余区域包含 \(\Omega_{b_0/2}\)，由 (22) 知在 \(\Omega_{b_0/4}\) 三个差量 \(\mathcal D,A,\chi\) 均为零。系数在正深度光滑，故等于 H15 给出的光滑参照。证毕。

**局部性。** 这里没有假设 \(\sup|\beta|\) 的 Dini 性，使用的是每单位角弧的无符号位移差，不是速度的绝对值积分。若试图直接对所有 \(\lambda\) 固定同一截断，(20)(21) 未必成立。短弧估计与逐次缩小的区域缺一不可。仍未从一般弱延拓构造该管。

## 5　只用两族面积的连续模

03:01 UTC。继 §4 后，研究 \(X_0\) 平均界的替代。此处把角余标架的估计改成线性的外微分，以免向未知的角 Christoffel 系数付出过强代价。

**命题 H18（候选）。** H17 中删除 \(\int X_0dv\) 的上界。改设在稍大内管，每个充分大的 \(j\) 和 \(r\in[2^{-j-1},2^{-j}]\) 上有
\[
 |Q(r)-Q_0|+|\log\mathcal J_1(r)|\le d_j,\qquad
                        \sum_j\sqrt{d_j}<\infty.                 \tag{24}
\]
\(\mathcal J_1\) 是从深度 \(r\) 沿 \(n\) 走一单位的角面积比，以起末角度量计。则 H17 的结论成立。特别任意正 Hölder 次数的面积模均足够，\(\gamma\) 的各分量和 \(\beta\) 并未另设速率。该条件是端点几何量条件，未从一般 \(C^0\cap W^{1,2}\) 管推出。

### 5.1　逐环的光学积分

取 \(R_j=2^{-j}\)，\(I_j=(R_j/2,R_j]\)。记 \(c_j^2\) 为 \(d_j+R_j\) 及固定次相邻各项之和，所需相邻项数只依赖 \(\kappa\)。允许改变统一常数。H5 给 \(X\) 统一下界、\(Y_+\le Cr\)、\(q=-Y/(ar)\) 沿 \(n\) 非降，且 \(X\) 沿 \(L\) 非增。对固定 \(r\) 用 \(\int_{r/2}^r aX\,ds\) 估计 \(rX_+(r)\)。若 \(q(r)>0\)，则 \(-\log\mathcal J_1(r)\ge cr q(r)\)。因此
\[
 r|X|+|Y|\le C c_j^2,\qquad
 \int_{I_j}|B|^2dr\le C c_j^2/R_j,\qquad
 \int_{I_j}|P|^2\,dr/r^2\le C c_j^2/R_j.                       \tag{25}
\]
后两式沿相应轨道，由 Raychaudhuri 直接得到。这说明
\(\int_{I_j}(|B|\,dr+|P|\,dr/r)\le Cc_j\)
分别在两方向成立。故所有角流及逆的 Lipschitz 常数有统一界，角度量一致趋向 \(\gamma_0\) 的误差及流畸变由 \(C\sum_{k\ge j}c_k\) 控制。仍有 \(P\) 的 \(L^2_{(R)}\) 界 \(O(R)\)，由 H5 取得，且
\[
 \|Y\|_{(R)}=o(R)
\]
因为 \(\sup_{r<R}|Y|\to0,\ \int_{r<R}|Y|=O(R^2)\)。

### 5.2　先从正层向界面控制 \(G_1\)

§1.2 对 \(\eta\) 的第一步只用 \(\int|Y(r)|=O(r)\) 和 \(\|Y\|_{(R)}=O(R)\)，无须 (3)，故 \(\|\eta\|_{(R)}=O(\sqrt R)\) 且平方有同一测度迹。现在还不能对 \(G_1\) 从零积分直接平方。固定大 \(j_0\) 及 \(\rho=R_{j_0}\)，从 \(\rho\) 向小深度积分 (4)，写
\[
 H=H(\rho)+\operatorname{div}_x G_1^\downarrow,\qquad
 G_1^\downarrow(r)=-\int_r^\rho aQ(2B\zeta-X\sigma)^\sharp ds .
\]
设 \(\psi(v,x)\) 为固定光滑紧支截断，取
\[
 T_j=\sup_{j_0\le k\le j}R_k^{-1/2}
                 \|\psi(|\eta|+|\zeta|)\|_{(R_k)}.
\]
每个有限 \(j\) 有限。对 \(j_0\le k\le j\)，有
\[
 \|\psi G_1^\downarrow\|_{(R_k)}
 \le C\sqrt{R_k}\left(\sum_{i\ge j_0}c_i\right) T_j .           \tag{26}
\]
确实从 \(R_k\) 到 \(\rho\) 的每一环按 (25) 支付 \(Cc_iT_j\) 的逐层 \(L^2\) 代价。对 \(s<R_k\) 的部分，即使 \(i>j\)，\(I_i\) 上的原函数仅在 \(r\le R_i\) 出现，在 \(L^2_{(R_k)}\) 中多一个 \(\sqrt{R_i}\)，恰好抵消 (25) 的负幂，故只损
\(Cc_i\|\psi(|\zeta|+|\eta|)\|_{(R_k)}\)。由此得 (26)。

在 \((\mathscr T-\kappa)Q_r=a(H-Q|\zeta|^2)\) 测 \(\psi^2\)，从零积分到 \(R_k\)。左边由 \(\sup_r\|Q_r(r)\|_1\le C\) 得 \(O(R_k)\)。右边固定层的光滑 \(H(\rho)\) 以常数 \(C_\rho R_k\) 估计，角分部的两项分别至多
\(C\sqrt{R_k}\|\psi G_1^\downarrow\|_{(R_k)}\) 与
\(C\sqrt{R_k}T_j\|\psi G_1^\downarrow\|_{(R_k)}\)。
其中第二项 \(C\) 不依赖 \(\rho,j\)。取 \(j_0\) 足够大，(26) 吸收 \(T_j^2\)，得统一 \(T_j\le C_\rho\)。故在所有内片上
\[
 \int_{r<R}(|\zeta|^2+|\eta|^2)\le CR .                         \tag{27}
\]

### 5.3　恢复两个角曲率误差的小量

有了 (27)，从零起算的 \(G_1\) 每环在 \(L^2_{v,x}\) 中只费 \(Cc_i\)，故
\[
 \sup_{r<R_j}\|G_1(r)\|_2\le C\sum_{i\ge j} c_i=o(1).
\]
于是 §1.2 取极限得 (5)。同样，§1.3 的 \(G_2\) 每环只费 \(Cc_i\)，由 (25) 及角双 Lipschitz。现在 (7) 的右端可改为 \(o(1)\)：角流一致趋恒等且对 \(\gamma_0\) 的等距缺陷一致趋零，等温坐标中的 \(\bar\partial\) 估计仍适用。特别 \(D f_{r,s}\) 到末映射的角微分强收敛。为辨认终端角密度，沿 \(s\downarrow0\) 可先选 \(\|\eta(s)\|_2+\|\zeta(s)\|_2\le C\) 的一列，使 \(v\) 的终相位差沿子列收敛。为指定任意终相位（特别是零），可在相位宽度为 \(1/m\) 的圈内用 \(C\sqrt m\) 的界，再选足够晚的圈使角流误差小于 \(1/m\)。由 (27) 及 (7) 的弱化版总可做到。拉回纯平移的分布迹按 §1.3 移除。由此 (6) 保持，右边范数改为 \(o(\sqrt R)\)。

### 5.4　直接用径向平行余标架取欧氏散度

对称平方根标架的角导数现在难以按 H8 (12) 估计。改取径向平行余标架 \(e\)，\(D_L e=0\)，初始值 \(e_0=e^{\lambda_0}I\)；这是一个正交余标架的 \(2\times2\) 分量矩阵，行是余向量。由 (25) 及 \(\sum c_j<\infty\)，\(e\to e_0\) 一致，且
\(\|\partial_r e\|_{(R)}=o(1)\)。以 \(\omega\) 表示其角联络。径向 (47) 给
\[
 \omega-\omega_0=*\zeta-*_0\xi+o_{L^2_{(R)}}(\sqrt R).
 \tag{28}
\]
这里不需预设角微分。将 \(e\) 写成对称平方根标架的旋转，旋角一致趋零，先取其分布角微分。对称平方根标架联络的分布极限沿好列由 H5 的替换系数法得到。再用 (47) 的第一式沿 \(r\) 积分，按 (25)(27) 每环至多 \(Cc_j\) 的 \(L^2_{v,x}\) 代价，得到 (28)。因此旋角有局部平方可积角微分，Cartan 方程 \(d_xe=\omega\wedge Je\) 在弱意义成立。

令 \(A_e=e^{-\lambda_0}(e-e_0)\)，取线性伴随矩阵
\[
 Z=(\operatorname{tr}A_e)I-A_e .
\]
这次不强求 \(Z\) 对称。直接展开外微分，
\[
 \operatorname{div}_{\rm eucl}Z
 =\big(\partial_1 A_e^2{}_2-\partial_2 A_e^2{}_1,\
      -\partial_1 A_e^1{}_2+\partial_2 A_e^1{}_1\big)
 =*_0(\omega-\omega_0)+O(|A_e|(1+|\omega|)).
\]
由 \(A_e=o(1),\ \|A_e\|_{(R)}=o(R)\)，及 (28)，得到 (8) 的第二式，且
\(\|Z\|_{(R)}=o(R),\ \|\partial_r Z\|_{(R)}=o(1)\)。
这里 \(\operatorname{div}\) 的两个分量取第一指标的导数，旋转号与 H8 一致。外微分表达避免乘 \(\partial_x\gamma\)；仅用 \(A_e=o(1)\) 无法从 Christoffel 项直接得到同样精度。

现在 (9)–(10) 原样成立，输入的 \(Z\) 不对称不影响无迹对称乘子输出。验证 (11) 时，\(\|Y\|_{(R)}=o(R)\) 代替 \(Y=O(r)\)，乘 \(b(T)\) 的截断导数用 \(R^{-1}\|b(T)\|_{(2R)}=o(1)\)。含 \(Y\partial_r\log a\) 项直接用 \(b\) 有界，(6) 的弱化版也够用，因为 \(\|\partial_x b(T)\|_{(2R)}=O_h(\sqrt R)\)。下端用 \(\|Y(r)\|_1=O(r)\)。在 (12) 中 \(X,B\) 的 \(L^2\) 尾量是 \(o(1)\)，\(P,Y\) 的尾量为 \(O(R)\)，故各乘积仍为 \(o(R)\)。角框架误差由 (28) 及 \(e\to e_0\) 控制。截断后的测试在正深度可按弱导数分部，或先在紧小环上逼近。由此得到 (1)。

最后由 (5) 及光滑 \(\gamma_0,d_0\)，\(\mathcal F\) 有界，又由周期逆得 \(X_0\) 有界。此时回到 H14–17，推出命题。证毕。

**说明。** (24) 的两项本来就由 (3) 推出 \(O(2^{-j})\)，但 (25) 只给逐环积分并容许 \(\int_0^\rho|B|^2dr\)、\(\int_0^\rho|P|^2dr/r^2\) 在特别轨道上无先验界。反向积分再正向积分使这些逐线界成为结论。

## 6　不要求面积模的全流估计

**命题 H19。** 在 H5 下若 \(\gamma_0\) 光滑，则不论 \(\mathcal F\) 是否有上界，也不作 (24)，从深度 \(r\) 出发的角流到一切深度 \(0<s<r\) 均满足
\[
 \|f_{r,s}-x\|_{L^2_{v,x}}+\|D_x f_{r,s}-I\|_{L^2_{v,x}}\le C\sqrt r
 \tag{29}
\]
于内片。末角标也有此界。另有关于末层角密度的精确畸变估计，以下列出。这里并不推全程双 Lipschitz，(29) 的二次平均不能替代 (3)。

在 H4 §5.2 的标量比较中保留参数。固定一条流，初深度 \(r\)、末深度 \(s\)、流时间 \(t\)，角微分相对于初末角度量的奇异值为 \(l_1\ge l_2>0\)，\(\mathcal J=l_1l_2\)。记 \(q_s^+=\max(0,q(s,F_{r,s}z))\)，\(q=-Y/(ar)\)。选初值 \(h>2Cr\)，\(Y_+(r)\le Cr\)，解
\(\dot\theta=b\theta-\theta^2/2,\ \theta(0)=h\)，这里 \(b=n\log a-\kappa\)。则
\(\theta(t)\le h e^{\int b}\)，
\(\int_0^t\theta\le Ch\)，因 \(e^{\int b}=a(s)s/(a(r)r)\)。用 H4 的 \(D=\theta-Y,\ Z=D\mathcal J e^{-\int b}\)，最大长度增长率的计算给
\[
 \frac{l_1^2}{\mathcal J}
 \le \frac{D(t)e^{-\int b}}{D(0)}e^{\int\theta}
 \le \frac{h+C r q_s^+}{h-Cr}\,e^{Ch}.
\]
这只是逐轨道比较，允许 \(h\) 依赖末点。若 \(\epsilon=r(1+q_s^+)\) 小，取 \(h=C'\sqrt\epsilon\)，得 \(l_1/l_2\le1+C\sqrt\epsilon\)；若 \(\epsilon\) 大，取固定正初值，得 \(l_1/l_2\le C(1+\epsilon)\)。总之
\[
 (l_1-l_2)^2\le C r(1+q_s^+)\mathcal J,\qquad
 l_1^2\le C(1+r q_s^+)\mathcal J .                              \tag{30}
\]
注意第一式比固定比较初值所得的 (2) 多一个 \(r\)。

在 \(\gamma_0\) 等温坐标中估算角微分的欧氏反全纯部分。初末度量差的代价至多
\[
 C l_1\{|\gamma(r)-\gamma_0|+|\gamma(s)-\gamma_0|\circ F_{r,s}\}.
\]
欧氏与初末角度量范数等价，\(\gamma_0\) 的两个标量因子不会影响保向共形性。用 (30) 第二式，\(r q_s^+\mathcal J\) 部分由有界系数和 H5 的逐层 \(L^1\) 上界支付 \(O(r)\) 平方代价。另一部分只含 \(\mathcal J\)，对初层用其统一上界（\(Y_+\le Cr\)），对末层用换元及径向 Poincaré。故
\(\|\bar\partial_x f_{r,s}\|_2^2\le Cr\)。

位移的 \(L^2\) 若无逆 Jacobian 界，要略改 §1.3 的论证。对各段初点应用 H5 的单圈估计，可知总位移一致 \(o(r^{1/4})\)。在固定初层上，
\[
 \int (1-\mathcal J_t)_+\,dv\,dx
 \le\int_0^t\!\int |Y(r_\sigma,F_\sigma)|\mathcal J_\sigma\,dv\,dx\,d\sigma
 \le C\int_0^\infty r e^{-\kappa\sigma}\,d\sigma\le Cr.
\]
因 \(\mathcal J\) 之后最多再增长因子 \(e^{Cr}\)，曾降至 \(1/2\) 的初标签集合也有 \(O(r)\) 体积。坏标签的位移平方积分至多 \(Cr\)。其余标签沿全弧可用有界逆换元，故 \(L^2\) 位移至多
\(C\int_0^r\|\beta(s)\|_2 ds/s\le C\sqrt r\)。
平面 \(\bar\partial\) 估计给 (29)。取末端可用一致位移收敛和 \(L^2\) 弱下半连续性。证毕。

**障碍。** 若欲直接用 (30) 传 \(\bar H\)，角密度右边的散度源需估计反拉矩阵 \(\mathcal J D F^{-1}\) 乘 \(P\eta\)。其模与 \(l_1\) 同阶，(30) 只控制平方的积分，乘积的两因子也仅有 \(L^2\) 信息。即使末标角微分很靠近恒等，仍不能逐轨道使用 (25)。

## 7　任意光滑边界 lapse 的几何版本

**命题 H20（候选）。** H17 或 H18 中，将 \(a_0=1\) 换为任意光滑正 \(a_0(v,x)\)。则较小内片存在光滑到边的真空参照管与给定解一致。在这种参数下不要求系数不依赖 \(v\)，但有局部光滑 Killing 场，在 \(r=0\) 为非零生成方向，表面引力可归一为 \(-\kappa\)。以下给出所需改变，特别是如何匹配可能依赖相位的 \(a_0\)。

### 7.1　迹公式

定义
\[
 \sigma_0=d_x\log a_0,\quad
 \xi=\tfrac12(\gamma_0 d_0/a_0+\sigma_0),\quad
 \nu=\xi-\sigma_0,\quad G_0=Q_0d_0 .
\]
H5 给
\(\mathcal F=(\kappa-\partial_v)(a_0Q_0 X_0)-\operatorname{div}G_0\)
为 \(aQq\) 的测度迹，\(q=-Y/(ar)\)。§1.1 用 \(\mathcal F/(a_0Q_0)\) 的周期平均即可；它非负部分的平均有上界，因为 \(\mathcal F\) 有统一有界的负部，而积分 \(\int a_0 X_0\,dv\) 由 \(X_0\) 的统一下界及平均上界控制。一经 \(q\) 有界，\(X_0\) 的界仍由周期逆得到。采用 (24) 时照 §5。

按 §1.2 分布迹分别为 \(\xi,\nu\)，光滑项改为
\(H_0=Q_0(K_0-\operatorname{div}\xi),\ \bar H_0=Q_0(K_0+\operatorname{div}\nu)\)。
两挠率平方的径向平均在乘 \(Q\) 后分别弱趋于
\[
 H_0+(\mathcal F+\operatorname{div}G_0)/a_0,\qquad
 \bar H_0+\mathcal F/a_0 .
\]
因 \(G_0=a_0Q_0(\xi+\nu)^\sharp\)，两极限之差为
\(Q_0\langle\sigma_0,\xi+\nu\rangle=Q_0(|\xi|^2-|\nu|^2)\)。
在替换 \(a\) 时先用 \(a>0\) 及两平方界吸收，\(\sigma=\zeta-\eta\) 控制角分部如前。故两平方缺陷相同。以 \(\zeta'=\zeta-\xi,\ \eta'=\eta-\nu\) 重做 (8)–(11)，梯度差用 \(d_x\log(a/a_0)\)，相同反射乘子给出两强平均迹。§1.6 现在表明 \(\nu\) 与 \(v\) 无关。最终
\[
 (\partial_v-\kappa)(a_0 X_0)=a_0(K_0-\operatorname{div}\xi-|\xi|^2),
 \qquad \mathcal F/(a_0 Q_0)=-K_0-\operatorname{div}\nu+|\nu|^2. \tag{31}
\]
因而 \(q\) 的末迹仍是与相位无关的光滑函数。

### 7.2　从光滑双支解重新选光函数

用 §2 的规范化双支解，但交角一形式指定为 \(\nu\)。暂记其坐标为 \((\tilde U,V,y)\)。在 \(V=0\) 上取新坐标
\[
 \tilde U=\mathcal U(U,x)=
 \int_0^U a_0\!\left(-\kappa^{-1}\log(s/c_*),x\right)ds,\qquad y=x .
\]
这是 \(U>0\) 的光滑严格递增变换，且
\(\mathcal U(e^{-\kappa\tau}U,x)=e^{-\kappa\tau}\mathcal U(U,x)\)
对周期 \(\tau\) 成立。只在一段相位长度略大于一周期、远离 \(U=0\) 的紧片上作光滑构造。将其逆定义的 \(U\) 延入 \(V>0\)，解
\(g^{-1}(dU,dU)=0\)。初面虽然是零面，关于待求法向导数 \(\partial_V U\) 的方程却非特征，因在 \(V=0\) 有 \(g^{-1}(dU,dV)=-1/\mathcal U_U\ne0\)。普通特征线法给光滑解。保留光函数 \(V\)，沿 \(\nabla U\) 搬运角标 \(x\)，得到
\[
 g=-2A'\,dU\,dV+\Gamma'_{ij}(dx^i-C'^i dU)(dx^j-C'^j dU).
\]
在 \(V=0\)，\(\partial_U=\mathcal U_U\partial_{\tilde U}\)，故 \(C'=0,\ A'=\mathcal U_U=a_0\)。原解的缩放等距和光函数、角标输运的唯一性使周期端的重叠严格一致。再用 \(U=c_* e^{-\kappa v}\)、\(r=\kappa UV\) 即得光滑的周期参照管。

检查混合迹。在 \(V=0\)，原 \(\partial_{\tilde U}\) 仿射，沿角方向的协变导数因该支全测地而等于 \(\nu_i\partial_{\tilde U}\)。新角向量多出 \(\partial_i\mathcal U\) 倍此生成元，不改变联络系数。新 \(n=-\kappa U\partial_U\) 在角方向的法丛系数遂为 \(\nu+d_x\log a_0=\xi\)。由定义 \(\zeta=(\gamma\beta_r/a+\sigma)/2\)，恰得参照的 \(\bar\beta_r(0)=d_0\)。参照光滑交叉聚焦式及周期性再以 (31) 给相同 \(X_0\)。原双支解的连续缩放 Killing 场与离散缩放交换，故在所用管中下降为 Killing 场。乘 \(-\kappa\) 后，其边值为
\(-\kappa\tilde U\partial_{\tilde U}\)，表面引力是 \(-\kappa\)。

### 7.3　差流中变号系数的处理

参照不再预设 \(v\) 无关，仍有 \(\bar P,\bar Y,\bar\beta=O(r)\)，连同角导数成立，故 L8–9 的标架估计、(53)–(57)、(H40) 及 §3–4 的位移估计不变。参照的 \(n\) 微分与 \(\bar n\) 微分只差 \(\Delta\beta\cdot\partial_x\)，\(\bar\sigma=O(1)\) 仍使 \(L(\Delta\beta\cdot\bar\sigma)\) 至多 \(C\mathcal D\)。两标架在边界搬入的是 \(\omega_0-*_0\xi(v)\)、\(\omega_0+*_0\nu\)，只有后一项需要相位不变，已证。

唯一可能变号的主系数是第一流的 \(-\bar b\)，其中 \(\bar b=\bar n\log\bar a-\kappa\)。将 \(w_1J_1\) 改成 \(\bar a w_1J_1\)，则
\[
 -\bar b+n\log\bar a=\kappa+\Delta\beta\cdot d_x\log\bar a .
\]
末项因 \(\Delta\beta=o(1)\) 可吸收。径向及角向打在 \(\bar a\) 的新项为 \(O(U+\sqrt{A U})\)，(H41) 的分部只多光滑乘子，允许用有界的 \(n\bar a\)。第二流仍用 \(w_2/(\kappa ar)\)，(H42) 的迹 \(\pi\) 由 (31) 有零末值。特别没有把 \(-\bar b\) 的点态正性作为条件。以上给出结论。

## 8　不预设混合迹的内禀限制

**命题 H21（候选）。** 取 \(a_0=1\)。本节甚至不要求 \(\gamma_0\) 光滑，只要求在已有角坐标中
\(\gamma_0=e^{2\lambda_0(x)}I,\ \lambda_0\in C^0\cap W^{1,2}_{\rm loc}\)。
这里不主张任意连续界面都能在保留原管正则性的条件下改到这种角坐标。假设 (3) 的前一项 \(|X|+|Y|/r\le C\)，或改用 (24)。不预给 \(d_0\)，则存在角一形式 \(\xi(x)\in L^2_{\rm loc}\)，使
\[
 \frac1R\int_{r<R}(|\zeta-\xi|^2+|\eta-\xi|^2)\longrightarrow0,\qquad
 \beta(R)/R\longrightarrow 2\gamma_0^{-1}\xi \quad\text{局部强 }L^2_{v,x}. \tag{32}
\]
并有以下角分布恒等式（平面散度、范数）
\[
 \kappa Q_0X_0=\Delta\lambda_0+\operatorname{div}\xi+|\xi|^2,\qquad
 \mathcal F=\Delta\lambda_0-\operatorname{div}\xi+|\xi|^2.       \tag{33}
\]
其中 \(X_0,\mathcal F\) 都不依赖 \(v\)。在第一种有界情形，还必有
\[
 \operatorname{div}\xi\in L^\infty,\quad
 \Delta\lambda_0+|\xi|^2\in L^\infty,\quad
 \lim_{t\downarrow0}\ \sup_{x\ {\rm 内片}}
   \int_{B_t(x)}\log(1/|x-y|)\,|\xi(y)|^2\,dy=0.                \tag{34}
\]
特别若 \(\gamma_0\) 光滑，则 \(\xi\in L^\infty\)，而不是只知道 \(L^2\) 挠率。

**证明。** 先辨认分布迹。H5 的径向积分给 \(G_0=\lim Q\beta_r\) 及 \(\lim Q\beta_r/a\) 的存在，二者沿 \(s\|\partial g(s)\|_2^2\to0\) 的列可互换。H9 (16) 使 \(H\) 逐层有分布迹，\(\bar H-H=\operatorname{div}_x(Q\beta_r/a)\) 也如此。在该列上 \(Q\gamma^{-1}\to I\) 的 \(L^2\) 误差为 \(o(\sqrt s)\)，所以
\[
 H_0=-\Delta\lambda_0-\tfrac12\operatorname{div}G_0,\qquad
 \bar H_0=-\Delta\lambda_0+\tfrac12\operatorname{div}G_0.
\]
其中角联络的验证仍是用对称平方根标架式 \(A(\gamma)\partial_x\gamma\)，替到 \(A(\gamma_0)\) 后按分布分部；\(A(\gamma_0)\) 有弱角导数在 \(L^2\)，足够。由 \(\partial_r(QY)/a=\bar H-Q|\eta|^2\) 测固定截断，有 \(\|\eta\|_{(R)}=O(\sqrt R)\)。故 \(G_0/2\) 由 \(L^2\) 一形式表示，暂写作 \(\xi(v,x)\)。例如在每个小环可选 \(\eta(s)\) 有界且 \(s\|\partial g(s)\|_2^2\to0\) 的层，由 \(\eta\) 的分布迹认定弱极限。分布迹的存在还可直接径向求导各一形式：\(\partial_r(d_x\log a)=d_x\partial_r\log a\)，\(\partial_r\zeta\) 由 H5 的方程给可积项加角散度。

接着用 §5.2 的反向积分，因 \(H(\rho)\) 光滑，与 \(H_0\) 的低正则性无关。故 (27) 成立。回到正向积分时 \(H_0\) 中的散度用 \(L^2\) 向量场表示。配 \(a\) 产生的角导数 \(d_xa\) 在径向平均下弱趋零于 \(L^2\)，由 (27) 和 \(a\to1\) 即知。因此 (5) 保持。§5.3 中反拉 \(\bar H_0\) 时写
\(\bar H_0=\operatorname{div}B_0\)，其中 \(B_0=-d\lambda_0+\xi\) 按平面向量理解。反拉向量密度为
\(\det(D f)(D f)^{-1}B_0(v,f)\)。它与 \(B_0\) 的 \(L^2\) 差为 \(o(1)\)：先用角双 Lipschitz 和有界换元近似 \(B_0\) 为光滑场，再用 (7) 的 \(o(1)\) 版。故在 (6) 中可取 \(E_2=0,\ \|G_2\|_{(R)}=o(\sqrt R)\)。选零终相位时，纯平移测试在分布中的极限不要求 \(B_0\) 连续。

采用 §5.4 的线性伴随矩阵。展开外微分时，系数 \(d_x\lambda_0\) 只有 \(L^2\)，但其乘子 \(A_e=o(1)\) 一致，故乘积仍为 \(o(\sqrt R)\) 的管内 \(L^2\) 量。(8)–(10) 不变。在大测试值截断 (11) 中 \(\bar H_0\) 若只在角 \(H^{-1}\)，先将 \(B_0\) 以任意 \(\epsilon\) 作 \(L^2\) 光滑近似，误差配 \(d_x b(T)\) 付 \(C_h\epsilon R\)；固定光滑近似仍用 \(b(T)\) 的小量，再令 \(\epsilon\to0\)。在 (12) 中余标架初值只需有界且一致非退化，角联络平方积分由 (28) 付清。取极限时用了与 \(\xi\) 的 \(L^2\) 配对，由平均弱收敛合法。由此得挠率强平均迹。

沿固定相位弧的角平行搬运如 §1.6，末端粗糙一形式的换元同 \(B_0\) 处理，得 \(\xi\) 与 \(v\) 无关。再积分
\(\partial_r\beta=a\gamma^{-1}(\zeta+\eta)\)，有 (32)。平方迹代回交叉聚焦式给
\((\kappa-\partial_v)(Q_0X_0)=\Delta\lambda_0+\operatorname{div}\xi+|\xi|^2\)。
周期性于是给 (33)。

有界情形下 (34) 前两项立得。写 \(-\Delta\lambda_0=|\xi|^2+f,\ f\in L^\infty\)。圆周均值公式给
\[
 \int_{B_s(x)}\log(s/|x-y|)|\xi(y)|^2\,dy
 \le 2\pi\operatorname{osc}_{B_s(x)}\lambda_0+C s^2 .
\]
对低正则情形，先卷积，用非负核和 Fatou 即可。取 \(s=\sqrt t\)，在 \(B_t(x)\) 上核至少为 \(\tfrac12\log(1/|x-y|)\)，故有一致小量。证毕。

**一个几何判据。** 在有界情形，若角分布 \(Q_0X_0,\mathcal F\) 及 \(d\xi\) 光滑，则不必另设 \(\gamma_0,\beta/r\) 的光滑迹。由 (33) 先得 \(\operatorname{div}\xi\) 光滑，结合旋度光滑及平面椭圆正则性得 \(\xi\) 光滑；再由相加式得 \(\lambda_0\) 光滑。于是 H17 适用。这三个条件是额外角正则条件。尤其 (34) 单独不提供旋度的充分正则性。

### 8.1　连共形因子的 \(W^{1,2}\) 也可后得

上面要求的 \(\lambda_0\in W^{1,2}_{\rm loc}\) 可删去，只需 \(\gamma_0=e^{2\lambda_0(x)}I\) 连续。关键是拆开 \(\gamma=e^{2\lambda}h\)，\(\lambda=\tfrac12\log Q,\det h=1\)，从而 \(h_0=I\)。沿好列有 \(\|h(s)-I\|_2=o(\sqrt s)\)，
\(\|\partial_x(h,\lambda)(s)\|_2=o(1/\sqrt s)\)。
对称平方根标架的角联络为 \(h\) 的标架联络加上共形项。前者是 \(A(h)\partial_x h\)，替换到 \(A(I)\) 后分布趋零；后者为带固定号的 \(*_h d_x\lambda\)，替换到欧氏星算子后分布趋向相同号的 \(*_0 d_x\lambda_0\)。故仍有
\(\bar H_0=-\Delta\lambda_0+\operatorname{div}G_0/2\)
的分布式。§8 最初取得 \(\xi\in L^2\) 的步骤只测光滑截断，仍然成立。由非负平方的测度极限，
\[
 -\Delta\lambda_0=\mu-\operatorname{div}\xi,\qquad
 \mu=\lim_{R\downarrow0}R^{-1}\int_0^R Q|\eta|^2 dr-\mathcal F
\]
为有限测度加 \(L^2\) 场的散度。式中若仍以 \(dv\,dx\) 为变量，取周期平均即可。内片卷积再以 \(\psi^2\lambda_{0,\epsilon}\) 测试，利用 \(\lambda_0\) 有界、\(\mu\) 全变差局部有限及 \(\xi\in L^2\)，Cauchy 不等式给 \(\int\psi^2|d\lambda_{0,\epsilon}|^2\le C_\psi\)。故 \(\lambda_0\in W^{1,2}_{\rm loc}\)，回到 §8。这里仍要求初始角坐标中度量共形于平面；没有调用在弱正则界面上换坐标的额外定理。

## 9　未指定边界 lapse 时的相位约束

**命题 H22（候选）。** 本节取光滑 \(\gamma_0\)，不要求 \(a_0\) 除正、连续以外的先验边界正则性。假设 (3) 的两膨胀界，或 (24)。不预设 \(d_0\)。则有
\[
 d_x\log a_0\in L^2_{v,x},\quad
 \zeta\longrightarrow \xi(v,x),\quad\eta\longrightarrow\nu(x)
 \quad\text{径向平均强 }L^2,
\]
\[
 \beta(R)/R\longrightarrow d_0=a_0\gamma_0^{-1}(\xi+\nu)
 \quad\text{逐层强 }L^2,\qquad
 d_xa_0+2a_0\nu=\gamma_0d_0 .                                  \tag{35}
\]
若 \(d_0\) 实际光滑，且在某一点以下三元组随 \(v\) 张成三维空间，
\[
 \left(\varrho(v,x),\,d_x\varrho(v,x)\right)
      \in T_x^*S\oplus\Lambda^2 T_x^*S,\qquad
                  \varrho=\gamma_0d_0,                          \tag{36}
\]
则该点邻域 \(a_0\) 自动光滑，从而 H20 的局部 Killing 结论成立。\(S\) 指角片。该秩条件是充分条件，未视作普遍成立。若给定光滑 \(d_0\) 且只假定 \(\int X_0\,dv\) 局部有界，则 (3) 由 §7.1 同法先得，亦可用本命题。

### 9.1　低正则迹的乘法顺序

先在固定角面考察 \(\tilde G_0=\lim Q\beta_r/a\) 和 \(G_0=\lim Q\beta_r\)。它们各自有分布迹，暂不把第一项写成 \(G_0/a_0\)。同样 \(\zeta,\eta\) 的角分布迹分别记为 \(\xi,\nu\)，此时 \(\nu\) 暂可依赖 \(v\)。如 §8 径向求导、沿好列认定系数，得到
\[
 \tilde G_0=Q_0(\xi+\nu)^\sharp,\quad
 \xi-\nu=d_x\log a_0,\quad
 H_0=Q_0(K_0-\operatorname{div}\xi),\quad
 \bar H_0=Q_0(K_0+\operatorname{div}\nu).
\]
只替换了光滑的角度量系数。\(QY/(ar)\) 的极限为 \(-\mathcal F/a_0\)，此处因测度的总变差局部一致有界，可乘连续系数。由 §1.2 先得 \(\|\eta\|_{(R)}=O(\sqrt R)\)，再用 §5.2 反向积分得 \(\|\zeta\|_{(R)}=O(\sqrt R)\)。因此 \(\xi,\nu\in L^2_{v,x}\)，\(G_0=a_0\tilde G_0\) 可通过平均弱收敛认定，且 \(d_x a_0=a_0(\xi-\nu)\) 在弱意义成立。

在第一条交叉聚焦式中保留 \(aH\) 作为整体。用 \(H=H_0+\operatorname{div}G_1\)，后者误差按 §5.3；\(aH_0\) 的平均极限为
\[
 a_0Q_0 K_0-\operatorname{div}_x(a_0Q_0\xi^\sharp)
                      +Q_0\langle d_xa_0,\xi\rangle .
\]
这里 \(d_xa\) 在平均下弱收敛到 \(d_xa_0\)，可与固定的 \(L^2\) 一形式配对。从而
\[
 \begin{split}
 \lim {\rm av}_R\, aQ|\zeta|^2
 &=a_0H_0+\mathcal F+\operatorname{div}_xG_0,\\
 \lim {\rm av}_R\, Q|\eta|^2
 &=\bar H_0+\mathcal F/a_0,
 \end{split}
\]
\({\rm av}_R=R^{-1}\int_0^R dr\)。第二式说明 \(\bar H_0\) 是测度。第二式乘连续的 \(a_0\)，再从第一式减去，差为 \(a_0Q_0(|\xi|^2-|\nu|^2)\)。验证乘法时，用角卷积的 \(a_0\) 一致逼近且角导数 \(L^2\) 收敛即可，故测度乘法与散度乘法一致。余下 §8 的反射投影、截断测试和相位传输不变，(9) 处只需
\(\|\log(a/a_0)\|_{(R)}=o(R)\) 及其角弱导数。于是两挠率有强平均迹，\(\nu\) 不依赖 \(v\)，积分 \(\partial_r\beta\) 得 (35)。

### 9.2　秩三时恢复光滑性

假设 \(d_0\) 光滑。取角外微分，由 (35) 得
\[
             2a_0(v,x)d\nu=d\varrho(v,x)+2\nu\wedge\varrho(v,x). \tag{37}
\]
此式不需事先给 \(d\nu\) 乘连续系数。事实上先对几乎每个 \(v\) 用
\(2\nu=\varrho/a_0-d\log a_0\)
求外微分，可见 \(d\nu\in L^2_x\)，并得到 (37)。随后由 \(a_0\) 连续及 (35)(37) 的分布形式，二式延至每个固定相位。

在秩三点选三个相位 \(v_i\)，于小盘仍满秩。令 \(A_i=a_0(v_i,x)\)，\(t_i=A_i/A_1\)，\(t_1=1\)。在定向角坐标中，将三个右端视为三乘三可逆矩阵 \(M(x)\) 作用于列向量 \((1,\nu_1,\nu_2)^T\)，令 \(z=M^{-1}(1,t_2,t_3)^T\)。则
\[
       (1,\nu_1,\nu_2)^T=2A_1(d\nu)_{12}\,z .                  \tag{38}
\]
为排除 \(z_1\) 在例外点为零，注意 (35) 给
\[
             dt_i=(\varrho_i-t_i\varrho_1)/A_1 .
\]
故 \(t_i,z\) 都为 \(C^1\)。若 \(z_1(x_0)=0\)，则 \(|z_1(x)|\le C|x-x_0|\)，而 (38) 第一分量迫使 \(|d\nu(x)|\ge c/|x-x_0|\) 几乎处处，违背二维 \(L^2\) 可积性。于是
\(\nu=(z_2,z_3)/z_1\) 为 \(C^1\)，由 (35) 各 \(A_i\) 为 \(C^2\)。迭代得 \(A_i,\nu\) 及 \(d\nu\) 光滑，(38) 给出 \(d\nu\ne0\)。最后由 (37) 对任意 \(v\) 直接解出 \(a_0(v,x)\)，得到联合光滑性。证毕。

**范围。** (36) 在 \(d\nu=0\) 时显然不成立。例如没有旋转的界面就不能由它正则化。它利用相位方向的信息检验了一个非平凡的局部情形，没有把任意正连续的 \(a_0\) 当作可光滑归一化的坐标自由。

## 10　从入射光函数恢复边界 lapse 的相位光滑性

**命题 H23（候选）。** H22 中若 \(d_0\) 及极限一形式 \(\nu\) 光滑，不必加秩条件 (36)，则 \(a_0\) 自动光滑，仍有 H20 的局部 Killing 结论。这里 \(d_0\) 光滑指两变量 \(v,x\) 的联合光滑性，\(\nu\) 仅依赖 \(x\)。依据 (35)，\(a_0\) 已有任意阶连续角导数；困难是它的 \(v\) 导数不必预先存在。与粗糙相位参照解的比较可用一个附加消去完成。

### 10.1　参照解只损一个相位方向的导数

取 §7.2 的初始截面 \(\mathcal U(U,x)\)，它和所有角导数在 \(U\) 上为 \(C^1\)，但 \(\mathcal U_U=a_0\) 仅连续。对固定的 \(U\)，在原双支光滑解中从角截面 \((\mathcal U(U,x),0,x)\) 发出指向 \(V>0\) 的横向零法线，以 \(V\) 作参数，保持角标签 \(x\)。初速度满足 \(dV=1\)，其余分量由正交条件和零条件唯一确定，只依赖截面位置及一阶角导数。故测地线方程给出的映射
\[
  (U,V,x)\longmapsto(\tilde U,V,y)
\]
在 \(V,x\) 光滑，所有这些导数关于 \(U\) 为 \(C^1\)。初始 Jacobian 非退化，取小管。由构造 \(g_{Vi}=g_{VV}=0\)，令 \(\nabla_{\partial_V}\partial_V=f\partial_V\)。因为坐标交换，
\[
 \partial_V g_{UV}=f g_{UV},\qquad
 A'=-g_{UV}=a_0\,\exp\!\left(\int_0^V f\,dV'\right).
\]
于是回到 \(r,v\) 坐标有
\[
 \bar a=a_0 F,\qquad \bar\gamma,\ F\ \text{在 }v\text{ 上为 }C^1
 \text{，含其全部 }r,x\text{ 导数}.                              \tag{39}
\]
\(\bar\beta\) 及其全部 \(r,x\) 导数关于 \(v\) 连续。更精确地，它们都是上述参数化映射及一次 \(U\) 导数的光滑函数。各 \(\bar P,\bar Y,\bar\eta,\bar\zeta,\bar B,\bar\sigma\) 及其任意 \(r,x\) 导数连续；\(\bar a\bar B,\bar a\bar X,\partial_r\log\bar a\) 的同类导数还关于 \(v\) 为 \(C^1\)。

取 \(a_{0,j}\) 的正光滑周期近似，在角向各阶一致收敛，保持 \(\nu\) 不变，作同一构造。所得光滑参照满足以上所有界且在所述范数收敛，管的大小可统一选取。其 \(L\bar b\) 由曲率式给统一界，尽管 \(\bar b\) 本身无此界。沿 \(n\) 的参照平行角标架也只需沿弧的 \(\bar P,\bar\beta\) 及角导数控制，近端初值恒为 \(e_0\)，\(\bar P,\bar\beta\) 连同全部角导数均 \(O(r)\)。正深度上的 \(D_n\bar e_n=0\) 只按输运意义使用。参照的边值满足 (35)（相应于 \(a_{0,j}\) 的初值随 \(j\) 变），取极限后与给定解匹配。尤其 \(\bar X_0\) 的匹配应先取
\((\partial_v-\kappa)(a_{0,j}\bar X_{0,j})\)
的分布极限，再用周期逆和 §9.1 的乘法规则。\(q\) 末值由 \(-K_0-\operatorname{div}\nu+|\nu|^2\) 确定，光滑且与 \(v\) 无关，故 (3) 即使最初用 (24) 也已成立。

### 10.2　合并后才取相位近似极限

以下先在任意正深度内紧环、带光滑径向截断，使用近似参照。所有涉及 \(t_j=n\log(a/\bar a_j)\) 的导数合并并分部后，先令 \(j\to\infty\)；只有这时才下推截断。这样从不以不匹配的初值去做带 \(dr/r\) 的估计。略去下标 \(j\) 叙述合并式。

第一流用 §7.3 的因子 \(\bar a\)，使
\(-b+n\log\bar a=\kappa-t\)。
写 \(c=\bar a\bar X,\ d=\partial_r\log\bar a,\ e=\bar a^2|\bar B|^2\)，三者及 \(n\) 导数由 (39) 一致有界。把 (H41) 乘 \(\bar a\) 得
\[
 \begin{aligned}
 &\bar a[m\partial_rt-at\mu_M-2at B_*:M+2at\bar X m]\\
 &=Q^{-1}\partial_r(Q\bar a m t)
    +(c e^\chi-d)\bar a m t+ e(e^\chi-1)t .                     \tag{40}
 \end{aligned}
\]
此处 \(\bar a m=e^{-\chi}a m\)，且
\[
 Q n(am)=a\operatorname{div}G_1-Q e^\chi c\,t
       +O(|m|+r\sqrt A+\mathcal D+U).
\]
由真实 \(n(aX)\) 和参照 \(n c\) 的交叉聚焦式相减即得；特别不要把 \(n\bar X\) 单独作为有界量。故分部时 \(am\,t\) 用 \(t=n\chi\)，\(e^{-\chi}am\,t\) 用 \(e^{-\chi}t=n(1-e^{-\chi})\)。余下裸 \(t\) 项的系数含一个消失于零的 \(\chi\) 函数，关于 \(\chi\) 取二阶消失原函数后再沿 \(n\) 分部。径向权和截断打在 (40) 整体导数上后同样处理。此时没有任何未分部的 \(t\)，所有系数仅含上述受控导数，估计与 §3–4 相同。尤其在下端处 \(mt\) 也只用这一种合并形式。

第二流只需 \(\partial_r t=(n-\kappa)u+\beta_r\cdot d_x\chi\)，而 \(u=\partial_r\log(a/\bar a)=\partial_r\log a-\partial_r\log F\) 在正深度上有连续 \(n\) 导数。(H42) 及其后沿 \(r\) 的分部均不需 \(\partial_v a_0\)。所有其它带 \(\bar b\) 的项，除第一流中与 \(t\) 合并的项外，都只用 \(\partial_r\bar b\)。例如第二流中 \(b\) 在 \(n\log(ar)\) 正好消去，迹方程中的差为
\[
 Lb-\bar L\bar b
 =a^{-1}\partial_r t+a^{-1}\partial_r(\Delta\beta\cdot\bar\sigma)
   +(a^{-1}-\bar a^{-1})\partial_r\bar b .
\]
故在上述正环内逐项取极限合法。

### 10.3　低阶差和相位正则性

(H40) 可以完全避开 \(t\) 的函数意义。定义分布
\[
 Qt=\mathscr T(Q\chi)-QY\chi.
\]
\(\partial_r t\) 来自前述连续表达式，(54) 的角分部仍成立。在正深度环内由近似通过
\[
 \partial_r(Qt)=Q\partial_r t+
          (\mathscr T-\kappa)(Q_r\chi)-a\chi(H-Q|\zeta|^2),
\]
此处 \(H\) 为实际角曲率密度。右端从零积分时，\((\mathscr T-\kappa)(Q_r\chi)\) 的径向项按整体分部，底端因 \(rQ_r\chi\to0\) 消失。\(Qt\) 自身沿 \(s\|\partial_r(Q\chi)(s)\|_2^2\to0\) 的列有零分布迹。故仍得 (H40)。其中左边括号是连续密度，右边除可积量外只有角散度。可先在正环上沿实际光滑 \(n\) 流作分布输运，初端项随括号一致趋零，角散度按原来一阶角微分界通过极限。(56) 的所有积分都只需要 \(\chi,\partial_r\chi,d_x\chi\)，没有遗留相位导数。于是 §3–4 的比较给出正内管中的 \(g=\bar g\)。

固定这一管内一个正深度 \(r_*\)，由 (39)
\[
 a_0(v,x)=a(v,r_*,x)/F(v,r_*,x).
\]
真实 \(a\) 在该处光滑，故 \(a_0\) 获得一阶连续相位导数及其全部角导数。于是 \(\mathcal U\) 多一阶相位导数，测地线构造使 \(F\) 多一阶，迭代得联合光滑。可逐步缩小初始角盘以确保测地线构造处于原资料覆盖内；实际上 \(F\) 在标签 \(x\) 只用该截面位置及一阶角导数。再用 §7.2 给 Killing 结论。证毕。

一个无需预给 \(\nu\) 的情形是 \(d\nu=0\) 且 \(\{\varrho(v,x)\}_v\) 张成余切平面。由 (37) 的两个独立相位即可解出光滑 \(\nu\)。又若 \(a_0\) 仅依赖 \(v\)，则 \(\nu=\gamma_0d_0/(2a_0)\)，取任一固定相位也给光滑性。

## 11　用一个展开率的角正则性恢复所有界面系数

**命题 H24（候选）。** 在 H5 的基本管中，\(a_0>0\) 仅连续。若 \(\gamma_0,\lim\beta/r=d_0\) 光滑，且 \(X_0\) 的各阶角导数局部一致有界（不要求任何相位导数），则 \(a_0\) 光滑，H20 结论成立。亦可将最后一项换成 H22 的假设加 \(q\) 的终端标量 \(q_0=\mathcal F/(Q_0a_0)\) 对角变量光滑。这里第一种情形以边界展开率为输入，不需要 (36) 或预给 \(\nu\)。

**证明。** 由 §7.1 及 H22，(35) 成立。取 \(\varrho=\gamma_0d_0\)，定义
\(w=\sqrt{a_0}\)。由挠率平方的强平均迹，
\[
 q_0=-K_0-\operatorname{div}\nu+|\nu|^2,\qquad
 q_0\int a_0\,dv=\kappa\int a_0 X_0\,dv-\int\operatorname{div}\varrho\,dv.
 \tag{41}
\]
其中 \(q_0\) 不依赖 \(v\)，第一种情形已有 \(q_0\) 有界。由
\(\nu=\varrho/(2w^2)-d_x\log w\)
可写为
\[
 \Delta_{\gamma_0} w
      =(q_0+K_0)w+\frac{\operatorname{div}_{\gamma_0}\varrho}{2w}
                      -\frac{|\varrho|^2}{4w^3}.                 \tag{42}
\]
特别地，梯度二次项及 \(\varrho\) 乘一阶梯度的项均未残留。为验证分布运算，对几乎每个 \(v\)，
\(\operatorname{div}\nu\in L^1\)，\(w\) 正连续且角 \(W^{1,2}\)；先把 \(w\) 或 \(\log w\) 在角向卷积，对可积的散度项及弱角导数作极限。等价地从
\(d_x w=\varrho/(2w)-w\nu\) 取散度，用 \(W^{1,2}\cap C^0\) 乘子的近似分部即可。

右边局部有界且对相位一致，故内椭圆估计给所有有限 \(p\) 的一致 \(W^{2,p}_x\) 界。对任一相位可先由几乎处处的界用连续性取极限；由紧嵌入有角一阶导数的连续相位依赖。由 (41) 的平均公式，若 \(X_0\) 具有所述角正则性，\(q_0\) 也获得相应的 \(C^{1,\theta}\) 正则性。用 (42) 和 (41) 交替迭代，得到 \(w\) 的全部角导数连续且局部一致有界。若 \(q_0\) 已光滑则直接对 (42) 迭代。因而 \(\nu\) 光滑，应用 H23 即得结论。证毕。

**一个无平滑假设的推论。** 在 H22 的有界膨胀情形，光滑 \(\gamma_0,d_0\) 已经使 \(a_0\) 有各有限 \(p\) 的一致角 \(W^{2,p}\) 界。即使 \(X_0,q_0\) 仅有界，\(\nu\) 也有各有限 \(p\) 的角 \(W^{1,p}\) 正则性，且由 (37) 其旋度在角向 \(C^{0,\theta}\)（任意 \(\theta<1\)）。这个层次不足以直接代替光滑双支特征数据。

## 12　没有任何面积上界时仍可取相位不变的弱迹

**命题 H25。** 在 H5 基本真空管中只设 \(\gamma_0\) 光滑，\(a_0>0\) 连续。不设 \(X_0,q\) 有界、不设 (24)、不预给 \(\beta/r\) 的分布极限。则 \(\eta\) 有不依赖相位的分布迹 \(\nu(x)\in L^2_{\rm loc}\)，且
\[
 \|\eta\|_{(R)}^2\le CR,\qquad
 G_0=Q_0\big(d_xa_0+2a_0\nu\big)^\sharp,\qquad
 \frac{\mathcal F}{a_0}
  = Q_0(-K_0-\operatorname{div}_{\gamma_0}\nu+|\nu|^2)+\Lambda,\quad
 \Lambda\ge0.                                                  \tag{43}
\]
此式的 \(\Lambda\) 是局部非负测度，第一项中的 \(d_xa_0\) 暂为分布导数。特别，若 \(d_0\) 光滑，则 (35) 的角方程和 (37) 已成立，即使未知任何强迹。因而 (36) 的秩条件仍可推出 \(a_0,\nu\) 光滑；这里不据此推 Killing，因还没有排除 \(\Lambda\)。

**证明。** 如 §9.1 开头，H5 给 \(\eta\) 和 \(\bar H\) 分布迹，且 \(\bar H_0=Q_0(K_0+\operatorname{div}\nu)\)。因 \(\|Y\|_{(R)}\le CR\)，积分 \(\partial_r(QY)/a=\bar H-Q|\eta|^2\) 给第一界和平方的测度极限
\[
 {\rm av}_R\,Q|\eta|^2\rightharpoonup\bar H_0+\mathcal F/a_0 .
\]
故 \(\nu\in L^2\)，弱下半连续性给 \(\Lambda\ge0\)。在 \(Q\beta_r=Q\gamma^{-1}(d_xa+2a\eta)\) 中，先取径向平均。\(d_xa\) 前的系数可换成 \(Q_0\gamma_0^{-1}\)，误差为 \(R^{-1}o(R)\|d_x a\|_{(R)}\)，因为 \(\gamma-\gamma_0\) 的管内 \(L^2\) 范数为 \(o(R)\)。\(\eta\) 项直接用平均弱迹，故得 \(G_0\) 公式。全程没有把未知分布 \(G_0\) 除以连续 \(a_0\)。

剩下需独立验证 \(\nu\) 的相位不变性。只走固定长度 \(t>0\) 的一弧，\(s=re^{-\kappa t}\)，所以全弧的角微分及逆微分有只依赖于固定 \(t\) 的统一界，这由 H5 的单圈估计给出。更重要的是 (29) 给
\(\|D_x f_{r,s}-I\|_2+\|f_{r,s}-x\|_2\le C_t\sqrt r\)。
在小环内选一列 \(r\to0\)，使初末两层都有
\[
 \|\eta\|_2\le C_t,\quad
 \|\partial g\|_2=o(1/\sqrt r).
\]
由径向积分平均，前者去掉一小部分层，后者在其余层中仍能选到。对称平方根余标架 \(e\) 的联络满足 \(\|\omega_e\|_2=o(1/\sqrt r)\)，沿该列分布趋 \(\omega_0\)。

从初层 \(e\) 出发沿 \(n\) 作平行搬运。在初层角坐标中，(47) 的一弧积分误差 \(E\) 满足
\[
 \|E\|_{L^1_{v,x}}
 \le C_t r^{-1}\|P\|_{(r)}
       \big(\|\eta\|_{(r)}+\|\sigma\|_{(r)}\big)=o(1).
\]
因为 \(P=O_{L^2_{(r)}}(r)\)，\(\sigma\in L^2\)。平行标架反拉至初层，与初始标架的 \(L^2\) 差至多
\(C_t r^{-1/2}\|P\|_{(r)}=O(\sqrt r)\)，由有界流微分及其逆、时间积分的 Cauchy–Schwarz 得到。末层 \(e(s)\) 的反拉也在 \(L^2\) 中与初层相差 \(O(\sqrt r)\)，用 (29)、\(\|e(r)-e_0\|_2=o(\sqrt r)\) 和光滑 \(e_0\)。故两套末标架的相对旋转 \(R_\theta\) 满足 \(\|R_\theta-I\|_2=O(\sqrt r)\)。其反拉转角微分 \(d\theta\) 是一个 \(L^2\) 范数 \(o(1/\sqrt r)\) 的项加上 \(L^1\) 范数 \(o(1)\) 的项，前者来自两套角联络及挠率，后者来自 \(E\)。写
\[
 d\theta=d\sin\theta+(1-\cos\theta)d\theta .
\]
第二项由上述两种范数分别配 \(O(\sqrt r)\) 和有界性而在 \(L^1\) 中趋零。第一项在分布中趋零，无需取全局旋角。

最后测试反拉的末联络及挠率时，移回末面后其测试向量密度相对纯相位平移测试的 \(L^2\) 差为 \(O_t(\sqrt r)\)。这是 (29)、单弧双 Lipschitz 及换元的直接推论。故即使末面联络的范数只有 \(o(1/\sqrt r)\)，误差也趋零。于是 (47) 给
\(\omega_0+*_0\nu(v+t)=\omega_0+*_0\nu(v)\)
于分布。任意 \(t\) 成立，故 \(\nu=\nu(x)\)。若 \(d_0\) 光滑，由 \(G_0=Q_0d_0\) 得 \(d_xa_0=\gamma_0d_0-2a_0\nu\in L^2\)，§9.2 此后全部适用。证毕。

**测度的含义。** \(\Lambda=0\) 等价于 \(\eta\) 在径向平均下强趋于 \(\nu\)。若 \(a_0,\gamma_0,d_0\) 都光滑，则
\[
 (\kappa-\partial_v)(a_0Q_0X_0)
   = a_0Q_0(-K_0+\operatorname{div}\xi+|\xi|^2)+a_0\Lambda,
 \qquad \xi=\nu+d_x\log a_0 .
\]
由周期正逆，\(X_0\) 不小于相合光滑参照的展开率。由 H17、H20，只要 \(\Lambda\) 的角投影有局部有界密度，就已经推出 \(\Lambda=0\) 和局部刚性。否则在仍未解决的内片内，其角投影必须在每个无刚性开片上本质无界；由于 \(X_0\in L^1\)，该投影仍绝对连续。

## 13　连续共形角面，无面积条件的必要正则性

**命题 H26。** 在已有角坐标中仅设 \(\gamma_0=e^{2\lambda_0(x)}I\) 连续，\(a_0>0\) 连续，仍取 H5 的真空弱管。则
\[
 \lambda_0\in W^{1,2}_{\rm loc},\qquad
 \nu=\lim^{\mathscr D'}\eta\in L^2_{\rm loc}(dx)
\]
且 \(\nu\) 与 \(v\) 无关。对任意光滑周期函数 \(h\)，记
\(A_h=\int h(v)a_0(v,x)\,dv\)，则 \(A_h\in C^0\cap W^{1,2}_{\rm loc}\)。具体地，有平面分布式
\[
 \begin{aligned}
 G_0 &= d_xa_0+2a_0\nu,\\
 \mathcal F/a_0 &=\Delta\lambda_0-\operatorname{div}\nu+|\nu|^2+\Lambda,\qquad \Lambda\ge0,\\
 \Delta A_h+2\operatorname{div}(A_h\nu)
       &=\int(\kappa h+h') Q_0 a_0 X_0\,dv-\int h\,d_v\mathcal F .
 \end{aligned}                                                  \tag{44}
\]
最后一项表示对 \(v\) 投影并乘 \(h\)，不表示求导。特别若 \(a_0\) 已独立于相位则有完整的 \(a_0\in W^{1,2}_{\rm loc}\)。若角面坐标非共形，不在此结论内。

**证明。** §8.1 认定 \(\bar H_0=-\Delta\lambda_0+\operatorname{div}\nu\) 只用 \(h_{\rm met}=\gamma/Q\) 趋于 \(I\)，与 \(a_0\) 无关，且不需要任何面积条件。按 §12 开头从 \(\partial_r(QY)/a\) 先得到 \(\eta\) 的平均平方界、\(\nu(v,x)\) 的 \(L^2\) 界及 (44) 第二式。这里 \(\mathcal F/a_0\) 为局部有限测度，故对 \(v\) 平均后仍可按 §8.1 以卷积测试法得到 \(\lambda_0\in W^{1,2}_{\rm loc}\)。

H19 推 (29) 时，初末角度量均与欧氏度量只差一个固定标量因子和小的非共形项。该标量因子不影响反全纯估计，且 \(\|\gamma(s)-\gamma_0\|_2=o(\sqrt s)\) 不要求角导数。故 (29) 仍成立。在 §12 的一弧比较中，末面 \(e_0=e^{\lambda_0}I\) 角微分未必有界，但判定相对旋转可完全略去正标量：末面反拉的 \(e(s)\) 距离 \(e^{\lambda_0\circ f_{r,s}}I\) 为 \(O(\sqrt r)\) 于 \(L^2\)，初面搬出标架反拉距 \(e^{\lambda_0}I\) 也为 \(O(\sqrt r)\)。两正标量有固定正下界，且两标架互差旋转，故该旋转距恒等为 \(O(\sqrt r)\) 于 \(L^2\)。例如 \(|tR_\theta-uI|^2=2(t-u)^2+tu|R_\theta-I|^2\)。余下转角及分布换元同 §12，得 \(\nu=\nu(x)\)。

因 \(Q_0\gamma_0^{-1}=I\)，(43) 的第一分布式从其径向平均证明直接得到，不需以连续粗糙系数乘分布。将它代入 H5 的 \(\mathcal F\) 公式，测试 \(h\) 得 (44) 末式。右边是有限测度，\(A_h\nu\in L^2\)。用 §8.1 的内片卷积测试法得 \(A_h\in W^{1,2}\)。整个论证没有将 \(d_x a_0\) 按每个相位假设成函数。证毕。

还可对相位零均值函数 \(h\) 得到额外的消去。记 \(B=A_1>0,\ U_h=A_h/B\)，(44) 末式右边为 \(M_h\)。按连续 \(W^{1,2}\) 乘子分部得
\[
 \operatorname{div}(B^2 dU_h)
 = B M_h-A_hM_1-2 B^2\nu\cdot dU_h .
\]
其中 \(\mathcal F\) 的相位乘积若只由 \(\mathcal F/a_0\) 的相位恒定部分给出，则在差中恰消失。一般剩余 \(\Lambda\) 未知，不能据此把右侧当作光滑量。

## 14　非共形的较粗糙角面

**命题 H27（候选）。** 若 \(\gamma_0\) 在已给坐标中为连续正定且 \(W^{1,2}_{\rm loc}\) 的任意角度量，\(a_0>0\) 连续，假设 (3) 中两膨胀界或 (24)，则 H22 的 (35) 仍成立，不要求预先选等温坐标。

**证明。** 取 \(W^{1,2}\cap C^0\) 正交余标架 \(e_0\)，例如对称平方根。\(Q_0K_0\) 由标架角联络 \(\omega_0\in L^2\) 的外微分定义。好列替换系数时只用 \(\partial_x\gamma_0\in L^2\)。\(\zeta,\eta\) 的逐层分布迹由角方程径向分部给出，\(Q\gamma^{-1}\eta\) 等亦各自先取分布迹；(4) 的第一步和 §5.2 的反向估计完全不需光滑的 \(\gamma_0\)。在得到 (27) 后，按平均弱 \(L^2\) 认定所有极限系数乘法即可。§9.1 对 \(aH_0\) 的乘法仍合法，因 \(\omega_0,\nu,\xi\in L^2\)。故两个平方缺陷相同。

按 §5.3 取 (6) 的弱化形式。此时 \(D f_{r,s}\to I\) 在 \(r\downarrow0,\ 0\le s\le r\) 一致地按局部 \(L^2\) 成立。确实由 (25)，角微分相对两端 \(\gamma_0\) 的等距缺陷一致趋零，又 \(f_{r,s}\to x\) 一致，故对各初点本身的 \(\gamma_0\) 的等距缺陷也趋零。把
\(|D f-I|_{\gamma_0}^2=|D f|_{\gamma_0}^2+2-2\operatorname{tr} D f\)
对角截断积分，第一项趋向 2，迹项由分布收敛亦趋向 2。结合角微分双向有界，这替代等温坐标论证。(28) 由径向标架给出。

为取代 (8)–(10)，固定紧内片和小 \(\epsilon>0\)，分成有限个小盘，各自在保向线性变换及固定标架旋转后有
\[
 |e_0-I|+|\gamma_0-I|\le\epsilon .
\]
变换及其逆一致有界。可用固定半径方格及稍大盘，取角截断 \(\psi_i\) 使 \(\sum_i\psi_i^2=1\) 在目标内片成立，\(\sum_i\psi_i^2\le C\)，较大盘覆盖重数为固定常数。以下先固定这一分割，但仅允许 \(o_\epsilon(\sqrt R)\) 小量中的常数依赖角截断导数。

在该盘用 \(A_e=e-e_0,\ Z=(\operatorname{tr}A_e)I-A_e\) 的欧氏伴随矩阵。外微分公式给
\[
 \operatorname{div}_{\rm eucl}(\psi_i Z)
   =-\psi_i(\zeta-\xi)+E_i,\quad
 \limsup_{R\downarrow0}\frac1R\sum_i\|E_i\|_{(R)}^2\le C\epsilon^2 .
 \tag{45}
\]
因为 \(d_x(e-e_0)=(\omega-\omega_0)\wedge Je_0+\omega\wedge J(e-e_0)\)，第二项是 \(o(\sqrt R)\) 于 \(L^2\)。第一项用 (28)，将 \(e_0,*_0\) 换成平面系数，代价至多 \(C\epsilon\) 乘 \(|\zeta|+|\xi|\)；没有任何 \(\epsilon\,\partial_x\gamma\) 项。截断导数乘 \(e-e_0\) 的代价为 \(o_\epsilon(R)\)。对梯度投影用
\(\operatorname{div}_x(Q(\zeta+\eta)^\sharp-Q_0(\xi+\nu)^\sharp)=\Delta(\bar H-H)\)
，其中 \(\Delta\) 在这行表示与边界量之差。\(Q\gamma^{-1}\) 与 \(I\) 的差同样至多 \(C\epsilon+o(1)\)，以 (6)、(45) 处理散度及截断导数，故 (9) 的误差满足相同的平方和界。另一投影仍用 \(\log(a/a_0)\) 的角梯度。于是反射投影给
\[
 \operatorname{div}_{\rm eucl}T_i=-\psi_i(\eta-\nu)+E_i',
 \quad \limsup_{R\downarrow0}R^{-1}\sum_i\|E_i'\|_{(R)}^2
                  \le C\epsilon^2,\qquad
 \limsup_{R\downarrow0}R^{-1}\sum_i\|\partial_x T_i\|_{(R)}^2\le C.
\]
输入乘子的径向小量按每个固定盘成立，足够逐盘取 (11) 的极限。以截断高度 \(h>0\) 测 (12)，角微分项的内积及系数再冻结到平面所损至多 \(C\epsilon R+o_\epsilon(R)\)，按 Cauchy–Schwarz 及上述平方和。标架联络和二次项用 \(ChR\)，由较大盘有限重叠，常数不依赖分割。先取 \(R\downarrow0\)，再令 \(h,\epsilon\to0\)，得 \(\eta\) 的强平均迹和另一强迹。对固定相位用 §1.6（只需 \(e_0\) 连续，角联络强迹在好列成立），即得 (35)。证毕。

本节不假设角度量可由一个光滑坐标变换等温化。仍留下 \(\gamma_0\) 连续、未给 \(W^{1,2}\) 且不在共形坐标的情形。

## 15　任意连续角面上的相位不变弱迹

**命题 H28。** 在 H5 的周期积管中，不附加其他条件，H25 的全部**弱迹**结论成立。界面的 \(G_0\)、曲率密度及角联络在本节按 \(H^{1/2}\) 迹的配对解释。特别无需 (24)，不要求 \(\gamma_0\) 有 \(L^2\) 角导数，也无需先取等温坐标。强迹及 Killing 结论仍需另外的条件。

### 15.1　分布乘积的定义

取任意光滑代数方式从正定矩阵 \(\gamma\) 选定正交余标架 \(e=e(\gamma)\)。在内片上
\[
 \gamma(r)\longrightarrow\gamma_0\quad
 \text{于 } C^0\cap H^{1/2}_{v,x}
\]
以及所有光滑系数组合的同类收敛，含 \(a\)。这是 \(W^{1,2}\) 的平面迹，先延拓、平移再取固定平面上的迹即可。该范数控制 \(L^2_v H^{1/2}_x\)。因此
\(\omega_e=A(\gamma)\partial_x\gamma\) 在分布中收到 \(\omega_0\)，其定义为以 \(H^{-1/2}_x,H^{1/2}_x\) 对偶配 \(\partial_x\gamma_0\) 和 \(A(\gamma_0)\) 乘测试；所需光滑截断均取在稍大角盘内。以外微分定义 \(Q_0K_0\)，即 \(QK\) 的分布迹。此处不声称有单独的标量曲率函数 \(K_0\)。

H9 (16) 的 \(\partial_r H\) 仍给分布迹，\(\bar H-H\) 的迹由 \(\partial_r(Q\beta_r/a)\) 的径向式取得。故按 §12 有 \(\|\eta\|_{(R)}^2\le CR\)，\(\eta\) 有分布迹 \(\nu(v,x)\in L^2\)，在平均弱收敛下辨认
\(\bar H_0=Q_0K_0+\operatorname{div}_x(Q_0\gamma_0^{-1}\nu)\)。
所以
\[
 \mathcal F/a_0=-Q_0K_0-\operatorname{div}_x(Q_0\gamma_0^{-1}\nu)
                         +Q_0|\nu|_{\gamma_0}^2+\Lambda,\qquad\Lambda\ge0.
\]
同理在 \(Q\beta_r=Q\gamma^{-1}(d_xa+2a\eta)\) 中，首项按上述对偶强收敛，第二项按平均弱收敛认定，得
\[
 G_0=Q_0\gamma_0^{-1}d_xa_0+2a_0Q_0\gamma_0^{-1}\nu.
\]
\(a_0\) 乘 \(\mathcal F\) 或其倒数乘测度时只用连续性。以下证明 \(\nu\) 实际不依赖相位。

### 15.2　一弧的联络误差在负阶空间中消失

固定 \(t>0\)，如 §12 取 \(r,s=re^{-\kappa t}\) 的好列使初末层的 \(\eta\) 有一致 \(L^2\) 界。单弧角流 \(f\) 双向一致 Lipschitz 且趋近恒等。虽不再用 (29) 的幂次界，仍有 \(D f-I\to0\) 于 \(L^2_{v,x}\)。事实上沿一弧
\(\|\int |P|\,dt\|_{L^2_{v,x}}\le C_t r^{-1/2}\|P\|_{(r)}=O(\sqrt r)\)；
由有界换元及逐线一弧畸变界，初末角度量的等距缺陷在 \(L^2\) 趋零。再用 \(\gamma_0\) 连续、§14 的迹展开即可。平行标架的反拉与初始 \(e(r)\) 差 \(O_{L^2}(\sqrt r)\)，末 \(e(s)\) 的反拉亦趋向 \(e_0\)，故 §12 的相对旋转 \(R_\theta\to I\) 于 \(L^2_{v,x}\)。

核心在于反拉的是**角一形式**，故
\[
 F^*\omega_e(s)=A(\gamma(s)\circ F)\,d_x(\gamma(s)\circ F),
 \qquad F(v,x)=(v+t,f_v(x)),
\]
其中先把 \(\gamma(s)\) 的各坐标分量当作标量复合。这不是对反拉度量重新选标架。由角双 Lipschitz，\(L^2_vH_x^{1/2}\) 对该复合一致有界，可直接用差分商范数。复合固定的 \(\gamma_0(x)\) 或 \(A(\gamma_0(x))\) 强趋原函数，先光滑逼近，再用一致的 \(H^1_x\) 界及 \(L^2\) 收敛插值。于是上式两个标量因子在求导前均于 \(L^2_v H_x^{1/2}\) 强趋同一界面系数。对任意 \(\alpha\in(1/2,2/3)\)，乘 \(C^{0,\alpha}_x\) 函数在 \(H_x^{1/2}\) 上有界。因此
\[
 \|F^*\omega_e(s)-\omega_e(r)\|_{L^1_v W^{-1,6/5}_x}=o(1)
 \tag{46}
\]
在任意小固定角球成立；这里用了 \(W^{1,6}_0\hookrightarrow C^{0,\alpha}\) 和两个 \(L^2_v\) 因子的 Cauchy–Schwarz。这一步不以粗糙联络的层 \(L^2\) 范数乘未知速率的 \(D f-I\)。

### 15.3　以切片紧性排除转角绕数残差

平行搬运式 (47) 的一弧积分误差仍如 §12 为 \(o(1)\) 于 \(L^1_{v,x}\)。结合 (46) 得
\[
 d_x\theta=B_r+E_r,\qquad
 \|B_r\|_{L^2_{v,x}}\le C_t,\qquad
 \|E_r\|_{L^1_v W^{-1,6/5}_x}\to0 .                             \tag{47}
\]
这里 \(B_r\) 是两端挠率星算子的差，正负按转角选择。对每个固定 \(v\) 在小角球上取实值转角，减去其球平均用作归一化。下述论证只用其角微分，无须选取随 \(v\) 周期变化的实值提升。

任取一列相位，使 \(\|B_r(v)\|_2\le M\)、\(\|E_r(v)\|_{W^{-1,6/5}}\to0\) 且 \(\|R_\theta(v)-I\|_2\to0\)。角梯度由 (47) 在 \(W^{-1,6/5}\) 预紧，因为 \(L^2\) 紧嵌入该空间。负阶 Poincaré（Nečas）不等式
\(\|u-u_B\|_{6/5}\le C\|d_xu\|_{W^{-1,6/5}}\)
遂使归一化的转角在 \(L^{6/5}\) 预紧；此式亦由球上零平均散度方程的 \(W^{1,6}_0\) 有界右逆对偶得到。任一极限的梯度为 \(L^2\) 函数，故极限属 \(W^{1,2}\)。平均转角模 \(2\pi\) 可再取收敛子列，因 \(R_\theta\to I\)，归一化极限的复指数为常数，Sobolev 链式法则迫使极限梯度为零。由此沿上述任一相位列 \(d_x\theta\to0\) 于 \(W^{-1,6/5}\)。

最后固定 \(M\) 后在好相位上使用这个一致的序列结论。具体可令 \(E_r(v)\) 与旋转误差的阈值随 \(r\) 足够慢趋零，使坏相位测度为 \(o(1)+C/M^2\)。坏相位对 \(L^1_v W^{-1,6/5}_x\) 范数的贡献由 (47) 至多 \(o(1)+C/M\)。令 \(M\to\infty\)，得到转角微分分布趋零。挠率项有逐层 \(L^2\) 界，故只用 \(D f-I\to0\) 的无速率版本即可换元。于是
\(*_0\nu(v+t)=*_0\nu(v)\)，由 \(t\) 任意及 \(\gamma_0\) 与 \(v\) 无关得结论。证毕。

**可逆乘法推论。** 即使只有 H28 的正则性，若 \(G_0\) 是局部 \(L^2\) 向量密度，则 \(d_xa_0\in L^2_{\rm loc}\)，\(\zeta\) 的分布迹也是 \(L^2\) 一形式。事实上 \(M=Q_0\gamma_0^{-1}\) 与 \(M^{-1}\) 都在 \(C^0\cap H^{1/2}\)，而
\(M d_xa_0=G_0-2a_0 M\nu\in L^2\)。该配对等式可扩展到紧支 \(C^0\cap H^{1/2}\) 测试：由分数阶差分商乘积不等式，这个交空间以两范数之和为代数，卷积逼近在两范数下同时收敛。故可测 \((M^{-1})^T\phi\)，推出 \(d_xa_0=M^{-1}(G_0-2a_0 M\nu)\) 为 \(L^2\)。再用 \(\zeta-\eta=d_x\log a\) 的分布迹即得结论。此推论并没有把 \(C^0\cap H^{1/2}\) 当成全部 \(H^{1/2}\) 的乘子空间。

## 16　有光滑界面资料时，缺陷与每相位展开率的双边比较

设 \(\gamma_0,a_0,d_0\) 光滑。由 H25，\(\nu\) 光滑且相位不变。按 §7.2 可先构造参照管，不要求其 \(\bar X(0)\) 已匹配。写 \(p_x\) 为角投影，\(\tau\) 为周期。则
\[
 (\kappa-\partial_v)\,[a_0Q_0(X_0-\bar X(0))]=a_0\Lambda,
 \qquad
 (p_x)_*(a_0\Lambda)=f(x)\,dx,\quad f\ge0,\quad f\in L^1_{\rm loc}.
\]
第二式由第一式对整个周期积分即得。周期逆有正核
\(e^{-\kappa s}/(1-e^{-\kappa\tau})\)，\(0\le s<\tau\)，作用于右边的前向平移。由于这个核有严格正的上下界，作为测度有
\[
 \frac{e^{-\kappa\tau}}{1-e^{-\kappa\tau}} f(x)
 \le a_0 Q_0(X_0-\bar X(0))
 \le \frac{1}{1-e^{-\kappa\tau}} f(x)
\]
几乎处处。理由是对任意非负周期测试，去掉核后的平移积分恰为 \(dv\) 乘角投影，因而不需要条件测度具有相位密度。

故下列三种局部性质在同一角点等价，容许缩小角邻域：
1. \(\operatorname*{ess\,inf}_v X_0(v,x)\) 在角邻域有一致上界。
2. \(f\) 在角邻域本质有界。
3. 解在该点附近的全周期内管光滑到边，具有 §7.2 的 Killing 场，且 \(\Lambda=0\) 于该邻域。

第二项推第三项用 H20；第三项显然推出其余两项。第一项的相位选择甚至可以随 \(x\) 变化，须按本质下确界解释。仍不能因为 \(X_0\) 几乎处处有限就推出第一项。非负 \(L^1\) 函数可在每个开角盘本质无界。

## 17　依赖、复核提示和边界

本稿的三个相对独立检查点如下。

* **H28 的低阶迹。** 只用 H5 的逐层 \(L^1\)、单弧角流，以及 H9 (16)、L8 (47) 的真空恒等式。无需 H14、H16–17 的比较。H28 中 \(W^{-1,6/5}\) 指对 \(W^{1,6}_0\) 的对偶，取严格内球。作用于负阶空间的是反拉一形式的系数复合公式，不是直接对任意负阶分布作 Sobolev 变换。
* **H14 的强迹。** 在 (12) 中以 \(Q\) 而非 \(aQ\) 积分，对 \(D_L\) 作径向分部会另有
  \(C h\|\partial_r a\|_{(2R)}\|P\|_{(2R)}=o(R)\)，故同样通过。选择这一密度才使角分部不出现额外的 \(\sigma\) 项。若沿用 \(aQ\)，则该项可用 \(Ch\|\sigma\|_{(2R)}\|\eta\|_{(2R)}\le ChR\) 处理。投影之前的矩阵不需要无迹或对称，投影后的测试两者都要，否则 \(K\) 项未被去掉。§5.4 的线性伴随矩阵也可直接替代 §1.4 的标架选法。
* **H17 的刚性。** 使用 L8 的交叉标架、L9 的两个曲率表示及加权计算、H13 的 (H40)–(H42)。若复核，宜先在正深度带核算三个整体导数，再让厚度趋零。角权分离针对不同危险导数，(16) 仅在第二流使用 \(n\) 方向的剪切积分，在第一流使用其 \(L\) 版本。(22) 的过渡带原始通量必须按各自的角权截断。§10 的低相位正则性进一步要求先固定正深度、令光滑参照近似收敛，再取底端极限。不能对每个不匹配边值的近似解套用 (56)。

标准双支特征初值结果按 §2 所引 Luk 原文的初值定义、约束及典范规唯一性使用。双支产生对称性的原理已有前例，见 [Rácz 的工作](https://arxiv.org/abs/1307.1683)；本稿没有把该原理、标准的零结构方程或双零规范本身列为新颖性主张。本轮独立推导集中于低阶角流、反射投影与大值截断、分流角权和局部位移迭代。未作全领域优先权断言，亦未另启终审。

对于原题，最早的外部缺口是从任意 \(C^0\cap W^{1,2}\) 延拓图得到这种回归周期双零管；即使有管，也没有从弱迹自动得到全部光滑初始资料和 §16 的有界性。对非回归情形和 AF 数据的稠密开集或剩余集量词，这一局部证明没有结论。

### 17.1　H28 在归一化情形的另一个后果

设 \(a_0=1\)，仍不要求角坐标共形或有 \(W^{1,2}\) 角导数。以尖括号表示关于相位的平均，\(J=Q_0\gamma_0^{-1}\nu\in L^2\)。H28 与 H5 联立得
\[
 2\operatorname{div}_x J=\kappa Q_0\langle X_0\rangle-\langle\mathcal F\rangle,
 \qquad
 Q_0 K_0=Q_0|\nu|^2+\langle\Lambda\rangle
       -\tfrac12(\kappa Q_0\langle X_0\rangle+\langle\mathcal F\rangle).
\]
故按 §15.1 定义的曲率密度本身是局部有限符号测度。第一式使 \(\langle\mathcal F\rangle\) 无角点原子，因二维 \(L^2\) 向量场的散度若为测度，用 Dirichlet 能量趋零的点对数截断即可排除各原子。因此曲率密度的任何点原子必须非负，且与 \(\langle\Lambda\rangle\) 的对应原子相等。这不排除连续奇异部分。若 \(\gamma_0\) 恰已写成连续共形度量，§13 给 \(d\lambda_0\in L^2\)，同一对数截断于是连 \(\langle\Lambda\rangle\) 的全部角点原子也排除。

对任意内片光滑紧支 \(u\)，也可写成无导数挠率的纯标量比较式
\[
 \begin{aligned}
 \int u^2 d\langle\Lambda\rangle+
 \int Q_0|u\nu-du|_{\gamma_0}^2\,dx
  &=\int u^2\,d(Q_0 K_0)
       +\int Q_0\left[\kappa\langle X_0\rangle u^2
                       +|du|_{\gamma_0}^2\right]dx .
 \end{aligned}
\]
确实 \(\kappa Q_0\langle X_0\rangle=-Q_0K_0+\operatorname{div}J+Q_0|\nu|^2+\langle\Lambda\rangle\)，测 \(u^2\) 即得。右边因此为非负二次型。若有一列紧支光滑测试在某内片上绝对值统一下界为正，而该二次型趋零，则该片上 \(\langle\Lambda\rangle=0\)。对光滑 \(\gamma_0,d_0\) 可再用 §16 推出该片刚性。此处只给局部条件，没有假定 AF 情形中存在闭的类空周期管切片。

**R2 收卷。** 领题并开始 02:18:31 UTC，主攻至 03:18:42 UTC，按自然时间约 60 分 11 秒。没有可核实的断线阻塞，按新调度不因回显读数间隔另作补时。此稿仅提交 R2 候选，等负责人分派以后轮次。首要停点为 §16 的非负密度在各邻域本质无界的可能性，以及 §15 到所需角正则性的差距。
