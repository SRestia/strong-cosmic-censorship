# OP56-025 第二轮 G 席｜极小无界过去集与无光滑末态假设的通量

准备读表于 2026-12-27 02:18:36 UTC。主攻从 02:19 UTC 起按负责人自然时间口径。型号未见可核实回显。本轮仅研究 [R2 总表](R2-全局审视.md) 的 G 分工，以 [R1-G](R1-G.md) 的定理 10、12 及体积引理 18 为起点，继续以完整原题为判据。

## 1. 极小源在延拓中的两侧面积不等式

在时空 \(M\) 中写 \(\rho=d(\Sigma,\cdot)\)。取开过去集 \(Q\)，初影相对紧，\(\rho\) 无界，且对此性质关于包含极小。R1-G 定理 10、12 给
\[
 Q=I^-(\gamma),\quad d(\gamma(0),\gamma(s))=s,\qquad
 \rho(z)-C_x\le d(x,z)\quad(z\in\bar Q\cap J^+(\Sigma),\ x\in Q).
\]
在连续非退化延拓的未来图卡 \(V=\{t<f(x)\}\) 局部支上，记 \(P_x\) 为该竖线过去，\(Q\cap V=\{t<l(x)\}\)，无竖线时令 \(l\) 取底壁。取内小域避开底壁，图的共法向 \(w_h=(1,-Dh)\)，\(G^{ab}=\sqrt{|\det g|}\,g^{ab}\)，空间流 \(X_h^i=-G^{ia}(h,x)(w_h)_a\)。考虑
\[
 E_Q=\{x:l(x)=f(x),\ \lim_{t\uparrow f(x)}\rho(t,x)=\infty\}
     =\{x:P_x=Q\}.
\]
最后等号来自极小性。其余接触点若有，只可能是 \(\rho\) 有界的较小过去集。

**命题 1.** 分布意义下，
\[
 \operatorname{div}_x X_l\ \ge0,\qquad
 \operatorname{div}_x(1_{E_Q} X_l)\ \le0 .
\tag{1}
\]
两式在 \(E_Q\) 的开内部给零散度；若 \(l=f\) 且 \(\rho\) 发散 a.e. 于某开片，同样有零散度。第一式只需 \(Q=I^-(\gamma)\) 且 \(\gamma\) 固有时无穷。第二式是 [R1-L 定理 L2](R1-L.md) 取开过去集 \(\mathcal D=Q\) 的结论。此处不把两式相减而声称在任意正测无内点集上散度消失。

证明第一式。\(z_j=\gamma(j)\)，令 \(b_j=j-d(\cdot,z_j)\)，\(U_j=-\nabla b_j\) 于 \(b_j<j\) 为未来单位向量场。固定 \(T\) 后取 \(j>4T\)。\(0\le\phi\in C^\infty_c(1,2),\,\int\phi=1\)，
\[
 F_T(r)=T^{-1}\phi(r/T),\quad H_T(r)=\int_r^\infty F_T,\quad
 Y_{j,T}=F_T(b_j)U_j=\nabla H_T(b_j).
\]
过去距离比较含割迹，给
\[
 \operatorname{div}_g Y_{j,T}\ \ge\ -C/T^2 .
\]
详见 [R1-G 式 (25)](R1-G.md)。关键是每个固定 \(j,T\)，\(H_T(b_j)\) 的非零集在 \(J^-(z_j)\) 内，靠图的部分限制在固定紧底块的因果未来，故对图上方没有通量损失。将 \(H_T(b_j)\) 延零至顶图之外，在坐标中用非负测试对上式分部。向未来时间单调不增和光锥界给这些函数一致局部 BV 界，直至跨过顶图。先令 \(j\to\infty\) 再令 \(T\to\infty\)，在 \(Q\cap V\) 上趋 1，外面趋 0。梯度测度弱星趋 \(-w_l\delta_{t=l}dx\)，可乘连续 \(G\)，故
\(\partial_a[-G^{ab}(w_l)_b\,\delta_{t=l}dx]\ge0\)。在避开底壁的区域用近图与时间无关的测试给第一式。亦见该四维散度是非负测度，因此在图可微点 a.e. 光锥流切于图（法分量若不为零会在放大后给法导数分布；或直接用过去集的零生成元）。∎

这允许初始面和极小集都无对称，不要求 \(\partial Q\) 在图上的强因果性。若 \(P_x\supsetneq Q\)，(1) 的第二式没有给该点任何信息，故真正分离的隐藏外域不能用这种相反号不等式直接消掉。

### 1.1 去掉开片要求，并允许未来剩余固有时有限

更强的结论如下。任意目标集 \(Z\subset M\)，令
\[
 d_Z(y)=\sup_{z\in Z} d(y,z),\qquad
 D_Z(x)=\lim_{t\uparrow f(x)} d_Z(t,x)\in[0,\infty].
\]
上极值非负且沿未来单调不增；用可数稠密子集不改。记 \(E=\{\rho(t,x)\to\infty\}\)。

**定理 2.** 对每个 \(a\ge0\)，
\[
 \operatorname{div}_x\!\left(1_{E\cap\{D_Z>a\}} X_f\right)=0.
\tag{2}
\]
特别地，命题 1 的第二式在任意 \(E_Q\) 上均为等号，取 \(Z=\gamma\)，因为 \(\gamma\) 长度无限使 \(d_Z\) 在 \(Q\) 内处处无限，外面恒零。更一般地，各集合的可数并、交、差在有相应包含关系可作线性差的情况下均可移用；并不由散度为零自动给两任意集合之交。

证明。先证明 \(\ge0\)。取有限子集 \(Z_j\uparrow Z_*\) 穷竭一个可数稠密子集，\(d_j=\max_{z\in Z_j} d(\cdot,z)\)。取光滑单调 \(0\le H\le1\)，在 0 附近为零，导数紧支于 \((0,\infty)\)。令 \(U_j=\nabla H(d_j)\)。有
\[
 \operatorname{div}_g U_j\ge -C_H.
\tag{3}
\]
这是过去距离比较，光滑时下界 \(-H''(d_j)-3H'(d_j)/d_j\)；割迹和取最大值时的梯度跳跃只给非负奇异散度（未来单位类时协向量之差为类空，见 R1-G §5）。\(U_j\) 未来因果，靠图支集在 \(M\) 内相对紧，因只用有限多个 \(z\)。取 \(0\le\Psi\le1\) 光滑单调，1 以下为零、2 以上为一。乘 \(w_S=\Psi(\rho/S)\)，则
\[
 \operatorname{div}_g(w_SU_j)\ge-C_H w_S,
\]
因为 \(\rho\) 沿未来非减。局部测试的右边总量在 \(S\to\infty\) 时趋零。

在图上方将 \(H(d_j)\) 延零。图卡内总变差一致有界，沿竖线单调，故 \(U_j dV_g\) 弱星趋于 \(G^{ab}\partial_b u\)，其中 \(u=H(d_Z)\) 在图下，在图上方取零。图上的部分为 \(H(D_Z)X_f^a\,dx\)，这里 \(X_f^a=-G^{ab}(w_f)_b\) 包含时间分量。可直接按竖线取时间分量的界面导数，横向分量由 BV 图迹公式给出。对固定 \(S\) 取 \(w_SU_j dV_g\) 子列极限，图下就是 \(w_S G^{ab}\partial_b u\)，再 \(S\to\infty\) 时消失。图上的部分由未来因果锥的次序夹在零与未乘时的测度之间，且在 \(E\) 上未乘时是零向极射线（L2 给 \(E\) 处切面 a.e. 类光）。系数可由原协向量的竖分量逐线确定。具体说，有限 \(j\) 的 \(-\partial_t H(d_j)\) 沿几乎每条竖线是总量 \(\le1\) 的正测度，逐线弱极限含顶点原子 \(H(D_Z)\)，而 \(w_S\) 在该线连续延至顶点，值在 \(E\) 上为一，在补集上随 \(S\to\infty\) 趋零。按 \(x\) 作有界收敛即可；图上非零未来因果向量必与竖方向配对非零。故最终极限为 \(1_E H(D_Z)X_f^a\,dx\)。在 (3) 的乘权式中取与时间无关的高处测试，得 \(\operatorname{div}_x(1_E H(D_Z)X_f)\ge0\)。令 \(H\) 从右连续逼近 \(1_{(a,\infty]}\) 即得。

反号对过去集 \(\mathcal D=\{d_Z>b\}\) 用 L2 即给出，其中 \(b>a\) 可选不使 \(\{D_Z=b\}\) 有正测度，再令 \(b\downarrow a\)。∎

**边界。** \(Z=M\) 时，尚未覆盖的无界年龄点正是 \(\rho\to\infty\) 而未来剩余固有时 \(d_M\to0\) 的点。典型次极端双零内视界正可能有这个性质。即便等式成立，零膨胀本身不等于联络平方发散。

**补充。** 式 (2) 可用有延迟的目标族。给任意集合 \(\mathcal A\subset M\times[0,\infty)\)，以
\(d_{\mathcal A}=\sup_{(z,c)\in\mathcal A}(d(\cdot,z)-c)_+\)
代 \(d_Z\)。有限最大值的活动分支仍有同样的一阶单位范数，且所用距离不小于相应的延迟值。特别地两个阈值集 \(\{D_{Z_i}>a_i\}\) 的并等于有延迟族 \(Z_1\times\{a_1\}\cup Z_2\times\{a_2\}\) 给出的 \(D_\mathcal A>0\)。由并与容斥得到交，再由单调类定理，式 (2) 对 \(E\cap\{D_M>0\}\) 上这些阈值集生成的所有可测子集成立。

## 2. 任意观察点的有限时距体积上界

以下定理不要求初影紧，仅需光滑四维、全局双曲及类时 \(\mathrm{Ric}\ge0\)。

**定理 3.** 给定 \(o\ll y,\ L=d(o,y)\)，则
\[
 \operatorname{Vol}\{z\in J^+(y):d(o,z)\le R\}
 \le 4\pi R^6/L^2.
\tag{4}
\]
尤其，任何开过去集 \(P\) 满足
\[
 \operatorname{int}\{x:d(x,P)=\infty\}
   =\operatorname{int}\{x:\operatorname{Vol}(I^+(x)\cap P)=\infty\}.
\tag{5}
\]
左侧 \(d(x,P)\) 指上确界。

证明。若 \(R<L\) 空。令 \(a\) 为由 \(o\) 到 \(y\) 的单位速最大类时线。对每个左侧的 \(z\)，函数 \(r(s)=d(a(s),z)\) 在 \(0<s<L\) 局部 Lipschitz 且严格递减，\(\int_0^L(-r')\,ds\le R\)。故在至少半数 \(s\) 上，\(-r'(s)\le 2R/L\)。一变分给从 \(a(s)\) 到 \(z\) 的最大线初始单位向量相对 \(a'(s)\) 的洛伦兹因子正是 \(-r'(s)\)。可对几乎处处的对使用割迹零测。在固定 \(s\) 上用类时极坐标，\(\mathrm{Ric}\ge0\) 保证在割时之前体积元至多 \(r^3\,dr\,d\mathrm{vol}_{\mathbb H^3}\)。令 \(B=2R/L\)，双曲球 \(\cosh\theta\le B\) 的体积
\(4\pi\int_1^B\sqrt{u^2-1}\,du\le 2\pi B^2\)。故该截面体积至多 \(\pi R^4B^2/2\)。用 Fubini 及半数下界得 (4)。

若 \(y\) 处右式体积无穷，则每个 \(o\ll y\) 处 \(d(o,P)=\infty\)，由 (4)。反过来，若 \(d(y,z_i)\to\infty,\ z_i\in P\)，对 \(o\ll y\) 取定 \(E\Subset I^+(o)\cap I^-(y)\) 正体积，沿从 \(e\in E\) 到 \(z_i\) 的最大线取中点。由 R1-G (21)，中点像体积至少 \(|E|/16\)，而其 \(d(o,\cdot)\ge d(y,z_i)/2\) 在像上一致发散，故不可能全落在有限体积集合 \(I^+(o)\cap P\) 内。内点版 (5) 即得。∎


**推论 3.1.** 给定开过去集 \(P\)，\(o\ll y\)，若有 \(z_i\in P\)，
\[
 d(y,z_i)\to\infty,\qquad d(o,z_i)-d(y,z_i)\le C,
\tag{6}
\]
则对 \(I^+(o)\cap I^-(y)\) 内几乎处处 \(e\)，存在从 \(e\) 出发的完整最大化类时射线 \(\eta\subset P\)，且 \(d(o,\eta(s))\le s+C\)。可兼取 R1-G (23) 的所有积分界。

证明。取 \(E\Subset I^+(y')\cap I^-(y)\)，其中 \(o\ll y'\ll y\)。将 R1-G 定理 10 中的 \(\rho\) 换为 \(d(o,\cdot)\)、\(T_i\) 换为 \(d(o,z_i)\)、\(b\) 换为 \(C\)，全部插值像在 \(I^+(y')\cap P\)，固定 \(d(o,\cdot)\) 低带有限体积由 (4) 给出。由可数个这样的 \(E\) 覆盖即得。∎

**推论 3.2.** 若在某开块 \(O\subset P\) 上找不到任何出发的完整最大化类时射线，则每个紧块 \(K\Subset O\) 上，所有到 \(z_i\in P\) 长度趋无穷的最大化类时线初始洛伦兹因子相对任意固定光滑未来单位场均一致趋无穷。否则可取起点及初向量收敛的子列，在小正时间得到留在 \(O\) 内的极限类时线。于线上依次选 \(o,y,v\)，令 \(v_i\to v\) 为相应近似线的点，\(y\ll v_i\) 且 \(o\) 取在首点的严格未来。则 \(d(o,z_i)\) 至多为全长，\(d(y,z_i)\) 至少为全长减小常数，矛盾于推论 3.1。

**反检。** (6) 的有界差不能直接取消。取平直时空 \(P=\{t-x^1<0\}\)，每点到 \(P\) 的时距无界而 \(P\) 不含完整未来类时测地线。此例初影不紧，对原题仅用于否定过强的一般推断。

02:26 UTC 左右一次上下文压缩，正常接续，无断线补时。02:27 UTC 收负责人新提示，转攻高斯区。

## 3. 高斯条带需要的末端量可以换成膨胀负部

本节用负责人 [R2-L 推论 L2.3](R2-L.md) 的候选估计。条件结论。沿用 R1-G 定理 16 的符号，仅设 \(T\le u=\rho\le 2T\) 上视界段与 \(\rho\) 光滑，各截面是单支无脊的紧球面族。去掉原文 (33)，记末端量
\[
 D_T=T\sup_{\mathscr H,\ T\le \rho\le2T}(-\Theta)_+,\qquad
 n=-\nabla\rho,\quad \Theta=\operatorname{div}n,\quad
 \beta=(\sqrt3-1)/2.
\]
**命题 4.** 若 L2.3 成立，则 \(e(T)=Z_Q(T/4)-Z_Q(2T)\) 满足
\[
 e(T)\ \ge\ c(1+D_T)^{-3\beta}.
\tag{7}
\]
证明。在每个到达视界的最大化法线上，将 \(B=K^\sharp\) 在末端 \(u\) 以后换成人工矩阵 \(\Theta I/3\)，其中 \(\Theta\) 由末值按 \(\Theta'=-\Theta^2/3\) 延长。可延到 \(u+T/(1+D_T)\) 而迹连续，\(\Theta'=-|B|^2\) a.e. 保持。因 R1-G 式 (8) 只用这一式和 Jacobi 传输 \(J'=BJ\)，得
\[
 |du(X)|\le |J_X(u)|\le C(1+D_T)^\beta |J_X(T/2)|.
\]
标签带宽 \(W=cT(1+D_T)^{-\beta}\)，\(V\le C T^3e(T)\) 由 R1-G §14，无端点曲率或其导数控制。L2.3 在时间半长 \(T/4\) 上给 \(V\ge cW^3\)，即所求。∎

特别是若 \(-\Theta\le C/m(T)\)，\(m(T)^2=\operatorname{Area}(S_T)\) 非减，则 (7) 给
\(\int^\infty (m(t)/t)^{3\beta}d\log t<\infty\)。只能从上方控制 \(\Theta\) 时不满足这个假设。还不能让 (7) 通过法线割迹。

## 4. 双距离流提供紧支小周长区域与高斯标签

本节不再使用 L2.3。取全局双曲四维光滑 \(\mathrm{Ric}_{\rm timelike}\ge0\)，给定 Cauchy 面 \(\Sigma\)，初面法向平均曲率上界 \(3/a\)。开过去集 \(P\)，\(P\cap\Sigma\Subset\Sigma\)。假定 \(P\) 含未来完整类时射线；按 R1-G 定理 10，只要求 \(\rho\) 在 \(P\) 无界即可。小周长构造发生在 \(P\) 内部，完全不要求 \(H=\partial P\) 光滑。


在未来域取
\[
 z\in P,\quad Z=\rho(z),\quad t=\rho,\quad r=d(\cdot,z),\quad
 n=-\nabla t,\quad v=\nabla r,\quad W=-g(n,v)\ge1 .
\]
以下凡含 \(v\) 均只在 \(r>0\) 使用。固定 \(L>0,\ R\gg L\)，选光滑非减截断 \(0\le\chi\le1\)，在 1 以下为零、2 以上为一。用
\[
 f=e^{(t+r-Z)/L}\chi(r/R),\qquad
 A(t)=\int_{\rho=t} f,\quad B(t)=\int_{\rho=t} f(W-1),\quad F=A+B.
\tag{8}
\]
层积分用诱导三维体积。每层 \(\rho=t>0\) 局部是类空 Lipschitz 图，局部统一类空，因为半凸距离函数的可达梯度均为有界的单位类时协向量。按 coarea，\(dV_g=dt\,d\mu_t\)，此后所有层断言默认于几乎处处时间。\(f\le1\) 且支集相对 \(J^+(\Sigma)\) 紧，因为 \(J^+(\Sigma)\cap J^-(z)\) 紧。设两个非负 Radon 测度
\[
 \mu=(3/(a+t))dV-\operatorname{div}n,\qquad
 \nu=(3/r)dV+\operatorname{div}v .
\]
在各自自然开域作分布解释，含割迹，理由见 R1-G §5 和 §11。

**定理 5.** 对 \(L\le s\le R/2\)，\(s\) 是相应积分的 Lebesgue 点，有
\[
\begin{split}
 A(u)&\le A(s)((a+u)/(a+s))^3\quad (u\ge s),\\
 B(s)&\le C L A(s)/s,\\
 \int_{s<\rho<s+L}\! f\,d(\mu+\nu)&\le C L A(s)/s.
\end{split}
\tag{9}
\]
此外若 \(\widetilde A\) 为把 \(R\) 换成 \(R/2\) 后的积分，则
\[
 \int_{\rho=s} |D_{\rho=s} f|\le
 C\widetilde A(s)/\sqrt{Ls},\quad
 0\le\widetilde A(s)-A(s)\le e^{(s+2R-Z)/L}\operatorname{Vol}_3(P_s),
\tag{10}
\]
其中 \(P_s=P\cap\{\rho=s\}\)。

证明。\(dt(n)=1,\ dr(n)=-W,\ dt(v)=W,\ dr(v)=-1\)，故 \(nf\le0\) 且
\[
 (v-n)f=(W-1)(2f/L+e^{(t+r-Z)/L}\chi'(r/R)/R).
\]
以 \(\rho\) 推前测度，记 \(\rho_\#\)；用仅依赖 \(\rho\) 的测试和散度公式得
\[
\begin{split}
 A'&\le 3A/(a+t)-B/L-\rho_\#(f\mu),\\
 B'&\ge 2B/L-3\left(1/(a+t)+1/R\right)A+\rho_\#(f(\mu+\nu)).
\end{split}
\tag{11}
\]
测试 Lipschitz 即可，因散度为测度、向量局部有界，光滑逼近可同时取一致收敛及几乎处处梯度收敛。两式左侧均局部 BV 导数。第一式即给 (9) 首行。第二式乘 \(e^{-2(t-s)/L}\) 从 \(s\) 积到支集末端，得
\[
 B(s)+\int_{\rho>s}e^{-2(\rho-s)/L} f\,d(\mu+\nu)
 \le 3A(s)\int_0^\infty e^{-2y/L}
 \left(\frac1{a+s+y}+\frac1R\right)
 (1+y/(a+s))^3\,dy\le C L A(s)/s.
\]
更换截断 \(R\mapsto R/2\) 仍然成立。于是
\[
 |D_{\rho=s}f|\le C\widetilde f\,\sqrt{W^2-1}/L,\qquad
 \int_{\rho=s}\widetilde f\sqrt{W^2-1}
 \le(\widetilde B(\widetilde B+2\widetilde A))^{1/2}.
\]
相减的支集在 \(r\le2R\)，得 (10)。∎


**推论 5.1（空间层存在紧支低周长域）。** 对几乎处处充分大 \(s\)，\(P_s\) 的内在 Cheeger 常数至多 \(C/s\)。明确地，有非负紧支 Lipschitz 函数 \(f\) 使
\[
 \int_{P_s}|Df|\le (C/s)\int_{P_s}f,\qquad \int_{P_s}f>0 .
\tag{12}
\]
可由水平集 coarea 得到相对紧低周长域。在 \(\rho\) 非光滑的层上用参数图的诱导度量，或直接保留 (12) 的不等式。

证明。取 \(z_j=\gamma(j)\)，\(\gamma\) 为 R1-G 定理 10 给出的亏损有界最大化射线，\(Z_j=j+O(1)\)，\(R_j=Z_j/8\)。给定 \(s\)，用二进有理尺度 \(s/2<L\le s\)，所有估计只有可数族例外。\(A_j(s)\) 有严格正下限，因为 \(P_s\) 内有射线经过点，其一个紧邻域严格先于某个固定 \(\gamma(k)\)，于是其上 \(r_j\ge j-k\)，\(f_j\) 一致正。另一方面 (10) 末项趋零，由 R1-G (19) 的逐层形式 \(\operatorname{Vol}_3(P_s)\le C_P (a+s)^3\)。取大 \(j\) 即得。∎

**推论 5.2（多数权重享有长高斯时间）。** 固定 \(0<L\le s\) 如上，令 \(s<u\le 2s\)。从 \(P_s\) 沿 \(n\) 向未来输运到 \(\rho=u\)，定义开集 \(\Omega_j(s,u)\) 为出发时 \(\rho\) 正则、对应的初始最大化法线割时严格大于 \(u\)，且终点 \(r_j>R_j\) 的标签。则
\[
 \limsup_{j\to\infty}
 \frac{\int_{P_s\setminus\Omega_j(s,u)} f_j\,d\mu_s}{A_j(s)}
 \le C\frac{u-s+L}{s}.
\tag{13}
\]


在该开标签集上存在光滑高斯区 \(g=-dt^2+h_t\)，\(s/2<t<u\)，其像在 \(P\) 内。给定小 \(\epsilon>0\)，取 \(L\sim \epsilon s,\ u=(1+\epsilon)s\)，则 (12) 右侧系数换为 \(C/(\sqrt\epsilon\,s)\)，而高斯区含至少 \(1-C\epsilon\) 的这份权重。**未得**开标签集边界的内在距离、周长或容量控制。

证明。另由
\[
 vf=f(W-1)/L-e^{(t+r-Z)/L}\chi'(r/R)/R
\]
可知
\[
 F'(t)\ge B(t)/L-3A(t)/R-C e^{(t+2R-Z)/L}\operatorname{Vol}_3(P_t)/R.
\tag{14}
\]
故固定 \(s,u\) 有 \(F_j(u)\ge F_j(s)-o_j(1)\)，结合 (9) 得
\(A_j(u)\ge(A_j(s)-o_j(1))/(1+C L/u)\)。
每个 \(u\) 层上有正 \(f_j\) 的正则点都从 \(\Omega_j(s,u)\) 最大法线输来。割点及首焦点对几乎处处层为零测，体积 Jacobian 比值至多 \(((a+u)/(a+s))^3\)，且 \(f_j\) 沿线非增，故
\[
 A_j(u)\le ((a+u)/(a+s))^3
   \int_{\Omega_j(s,u)}f_j\,d\mu_s .
\]
即得 (13)。零测例外可先取几乎处处 \(s,u\)，再用对 \(u\) 单调的标签事件（\(u\) 增大只会失点）略大逼近。∎


## 5. 一条内点校准线给出的局部控制

给定未来最大化完整射线 \(\gamma\)，取 \(e=\gamma(0)\)，\(p=\gamma(s_0)\)，\(q=\gamma(s_1)\)，\(0<s_0<s_1\)。对 \(j>s_1\)，在 \(p\) 附近写
\[
 b_j(x)=j-d(x,\gamma(j)),\qquad
 t(x)=d(e,x),\qquad
 \delta_j=b_j-t .
\]
这些局部函数不要求初影紧。以下常数可依赖固定射线及上述两段。

**命题 6.** 在 \(p\) 的某个固定邻域中，所有从 \(x\) 到 \(\gamma(j)\) 的最大化线的初始单位切向 \(v\) 一致有界，并有
\[
 0\le\delta_j(x)\le C\,{\rm dist}_{\rm aux}(x,p)^2,\qquad
 |v-(-\nabla t)(x)|_{\rm aux}
 \le C\sqrt{\delta_j(x)} .
\tag{15}
\]
\(b_j\) 在该邻域一致 Lipschitz、半凹；\(b=\lim b_j\) 亦然。每个内点的未来支撑方向趋于 \(p\) 时至多线性偏离校准向量，未证明邻域无割点。

证明。由 \(p\) 是长最大化线的严格内点，\(t,d(\cdot,q)\) 在足够小的邻域光滑，且
\[
 t\le b_j\le s_1-d(\cdot,q).
\]
上下同值同微分于 \(p\)，故得首式。选小紧坐标盒，在其较小内部从任意点沿任一未来因果方向可先行固定正的辅助弧长 \(\ell\)，仍在盒内。原因是将因果速度归一到辅助单位球后测地流光滑，球束在紧块上紧。盒子选得与 \(q\) 的严格未来不交，故上述最大化线必经过这段。


在此段上，\(b_j\) 的增加等于固有时增加，\(t\) 的增加至少为固有时增加。因此
\[
 \delta_j(x)\ \ge\ \int_0^\ell
   [dt(\dot c)-\sqrt{-g(\dot c,\dot c)}]\,du
 \quad (|\dot c|_{\rm aux}=1).
\]
被积函数在归一化未来因果球上非负，仅在与 \(n=-\nabla t\) 同向时消失，在该方向有严格二次下界。球束中的归一化 \(n\) 图对测地流不变，故由流在此小段上的双 Lipschitz 性，积分至少为初方向到该图的平方距离乘一固定正数。缩小出发邻域后归一化初方向统一远离类光，再换回类时单位速即得 (15)。于是可统一截短最大化线至初段，取光滑距离上支撑 \(b_j\)，其 Hessian 上界统一，给出所述半凹性。∎

特别有 \(v\) 在一张**固定**局部起片上一致有界的开域，供从未来向过去的第二套高斯时间使用。可能有稠密弱跳跃集，不能把半凹直接改成 \(C^{1,1}\)。


## 6. 两个距离的中间切片有内在可测的宽度

结合 (11) 与 R1-G 引理 1，可选比 \(\rho\) 层更适合测量横向宽度的切片。在 \(I^+(\Sigma)\cap I^-(z)\) 令
\[
 s=(\rho+Z-r)/2,\qquad c=(Z-r-\rho)/2\ge0.
\]
\(s,c\) 均局部 Lipschitz，\(s\) 是局部一致的类时时间函数，因两项梯度均朝过去单位类时。以下 \(\sigma\) 是一个 \(s\) 值，\(\mathcal S_\sigma=\{s=\sigma\}\)，\(h\) 其诱导度量，\(m\) 其未来单位法向。改记本节的 \(W\) 为 \(\sqrt{1+|Dc|_h^2}\)，\(D\) 只对切片微分。取
\[
 \bar h=h+dc^2,\qquad d\bar V=W\,dV_h.
\]
**命题 7.** 几乎处处有
\[
 \nabla s\perp\nabla c,\quad -\nabla s=Wm,\quad
 n=Wm+Dc,\quad v=Wm-Dc,\quad |dc|_{\bar h}\le1 .
\tag{16}
\]
因而 \(\bar h\) 同时是切片切向量投到 \(n^\perp\) 或 \(v^\perp\) 后的 Gram 度量。对 \(0<b<\sigma\)、\(\sigma+b<Z\)，\(\Omega_{\sigma,b}=\mathcal S_\sigma\cap\{c\le b\}\) 紧，含 \(c=0\) 的点，且几乎处处参数有
\[
 \bar V(\Omega_{\sigma,b})\le
 \left(\frac{a+\sigma}{a+\sigma-b}\right)^3
 \operatorname{Vol}_3(P_{\sigma-b}).
\tag{17}
\]
在此取 \(z\in P\)。上述 \(P_{\sigma-b}\) 仍是 \(\rho\) 层。\(\Omega_{\sigma,b}\) 内从 \(c=0\) 到 \(c=b\) 的横向宽度至少 \(b\)。更准确地，用切片图参数，绝对连续曲线的长度积分按 \(\sqrt{g(\dot x,\dot x)+((c\circ x)')^2}\) 定义，这样即使曲线落在不可微集也适用。若 \(P\cap\Sigma\) 相对紧且母片 \(\Sigma\) 连通非紧，\(\Omega_{\sigma,b}\) 内含 \(c=0\) 的分量必须与 \(c=b\) 相交。


证明。先将两个类时梯度相加减，\(|\nabla s|_g^2+|\nabla c|_g^2=-1\)，正交与 (16) 即得。\(\rho=\sigma-c\ge\sigma-b\)，\(r=Z-\sigma-c\)。这里 (17) 及紧性用到
\[
 \boxed{\sigma+b<Z},
\]
以下均取此范围。于是集合在紧钻 \(J^+(\Sigma)\cap J^-(z)\) 内闭，且含从 \(\Sigma\) 到 \(z\) 最大法线的 \(\rho=\sigma\) 点。每个 \(\mathcal S_\sigma\) 分量都不紧，否则沿完全类时场投到 \(\Sigma\) 的像开且紧，矛盾。此处 \(s\) 定义域因果凸，图层无时序相关点。由路径连通，从零点可到相应分量中 \(\Omega_{\sigma,b}\) 之外。曲线长度下界即由定义。最后 \(-g(n,m)=W\)，故左侧是 \(n\) 穿过切片的流量。几乎处处切片上，除去切片零集，\(\rho\) 正则，沿其最大化法线回溯至 \(\rho=\sigma-b\) 无重复。流量 Jacobian 至多为 (17) 的倍率，由 Raychaudhuri 得 (17)。∎

**命题 8.** 几乎处处 \(\sigma\) 上有切片分布式
\[
 J=\operatorname{div}_h(Dc/W)\ \le\
 \frac{3}{2W}\left(\frac1{a+\rho}+\frac1r\right).
\tag{18}
\]
切片在某区域光滑时，令 \(K\) 为其第二形式，\(k=\bar h^{-1}:K\)。若两距离也光滑，则
\[
 J+k\le\frac{3}{(a+\rho)W},\qquad
 J-k\le \frac{3}{rW}.
\tag{19}
\]



证明。四维散度 \(\operatorname{div}(n-v)\le3/(a+\rho)+3/r\)，而 \(n-v=2Dc\) 切于 \(s\) 各层。用非负测试 \(\phi(x)\eta(s)\)，\(dV_g=W^{-1}ds\,dV_h\)，即得 (18)，包含割迹。确切地，在可数个竖图上取可数稠密空间测试函数，再由局部一致椭圆性传给任意测试。光滑时投影 Hessian 如 R1-G 引理 1，\(\operatorname{div}_g n=W(J+k)\)，\(\operatorname{div}_g v=W(-J+k)\)，得 (19)。∎

例如 \(\sigma+b\le Z-\sigma,\ b\le\sigma/2\)，(18) 给 a.e. \(b\)
\[
 \int_{c=b}|Dc|/W\,dA_h\ \le\
 \frac{C}{\sigma}\int_{c\le b}\frac{d\bar V}{W^2}.
\tag{20}
\]
用截断逼近 \(\{c\le b\}\) 即可，取水平集按图参数的面积公式解释。在两距离光滑处积分 (19)，若整个域光滑则
\[
 \int_{\Omega_{\sigma,b}}(|k|+|J|)\,dV_h
 \le \frac{C}{\sigma}\int_{\Omega_{\sigma,b}} W^{-2}\,d\bar V .
\]
事实上 \(|k|\le C/(\sigma W)-J\)，而 \(\int J\ge0\)。光滑局部沿 \(-\nabla s/W^2\) 输运标签使 \(c_s=0\)，有
\[
 g=-W^{-2}ds^2+\bar h_s-dc^2,\qquad W^{-2}=1-|dc|^2_{\bar h_s}.
\tag{21}
\]
由此在 \(\mu_P=0\) 时，取 \(b=\sigma/2\) 可得横向宽度至少 \(\sigma/2\)、体积 \(o(\sigma^3)\) 的图区域。这里只算穿越宽度，未证明无支球带拓扑，也不能将 (21) 当作高斯时间。若 \(W\) 大，\(\bar h\) 与 \(h\) 不均匀可比。


## 7. 对称地找到两种短余量或大体积

这里采用 [R2-L 推论 L2.3](R2-L.md) 的候选结论。只在此节假设存在如下**一张**光滑球带，不对整个 \(\partial P\) 加假设。取 \(Z\ge 10\sigma\)，在 \(\mathcal S_\sigma\) 的开正则集内有紧带 \(B\simeq S^2\times[0,1]\)，\(\rho,r\) 在其邻域光滑，\(c\) 给球面叶状化，取值从 \(\sigma/4\) 到 \(\sigma/2\)。取
\[
 E_P(\sigma)=\sigma^{-4}\operatorname{Vol}_4(P\cap\{0<\rho<3\sigma\}).
\]
若 R1-G 式 (27) 的归一化体积极限 \(\mu_P=0\)，则 \(E_P(\sigma)\to0\)。从 \(p\in B\) 沿 \(n\) 向未来直到其对 \(\Sigma\) 的首割点，余量用固有时，若先离开时空则按现有长度。沿 \(v\) 向过去直到其对 \(z\) 的首割点，同样计量。分别把这两个函数在 \(B\) 上的下确界记为 \(D_n,D_v\)，并令 \(d_i=\min(1,D_i/\sigma)\)。

**命题 9.** 在这些假设下
\[
 E_P(\sigma)\ \ge\ c_0\,\max\{d_n,d_v\}^{3\beta},
 \qquad \beta=(\sqrt3-1)/2 .
\tag{22}
\]
常数普适。若以末端平均曲率计，可分别把两个 \(d_i\) 换成
\[
 \big(1+\sigma\sup_B(-\operatorname{div}n)_+\big)^{-1},
 \qquad
 \big(1+\sigma\sup_B(\operatorname{div}v)_+\big)^{-1}.
\]


证明。先沿 \(n\) 倒带到 \(\rho=\sigma/4\)。各点的标签无重复，因为 \(B\) 是无时序相关图且所有开段均在正则区。投影微分即把 \(B\) 切向量正交投到 \(n^\perp\)，再按 Jacobi 方程传到 \(\rho=\sigma/4\)，因而浸入。此标签带在中片前后至少各有 \(\sigma/8\) 的光滑高斯区。其像在 \(P\) 内，\(\rho\le3\sigma\)，所以中片体积至多 \(C\sigma^3 E_P(\sigma)\)，这里将高斯区再缩至前后各 \(\sigma/16\)，切片度量由 R1-G 式 (8) 一致可比。由同一式，取终到时间 \(\rho(p)\in[\sigma/2,3\sigma/4]\)，继续到其后 \(\sigma d_n/2\) 为止未割。故从中片变分 \(X\) 到 \(p\) 的横向 Jacobi 向量 \(J_X\) 满足
\[
 |dc(X)|\le |J_X|\le C d_n^{-\beta}|X|.
\]
第一式来自投影正好是 \(\bar h\)。因此球带宽至少 \(c'\sigma d_n^\beta\)。应用 L2.3 得 (22) 中 \(d_n\) 项。

再沿 \(v\) 向未来推到 \(Z-r=2\sigma\)，可用高斯区 \(2\sigma\pm\sigma/8\)。这次看作从 \(z\) 出发、时间向过去，取 \(r\) 为高斯参数。初段至中片长 \(Z-2\sigma\ge8\sigma\)，回到 \(B\) 再走长度不超过 \(3\sigma/4\)，在此期间 R1-G 式 (8) 的前端比值为 \(O(1)\)。整个高斯区仍在 \(I^-(z)\subset P\)，且 \(0<\rho\le Z-r<3\sigma\)。其余论证一样。末端平均曲率版本由命题 4 的人工延长，两套参数分别使用 \(\rho,r\)。∎


**推论 9.1.** 若上述带还可在 \(s\in[\sigma-\sigma/16,\sigma+\sigma/16]\)、\(c\in[\sigma/4,9\sigma/16]\) 连续光滑使用（例如对应两距离均光滑，整段在同一紧正则域内），则分别存在一条向未来的 \(n\) 线和一条向过去的 \(v\) 线，均从 \(B\) 出发，\(s\) 变化 \(\sigma/16\)，其固有时分别满足
\[
 \int W^{-2}\,|ds|\le C\sigma E_P(\sigma)^{1/(3\beta)} .
\tag{23}
\]
这是因为 (21) 中 \(n=W^2(\partial_s+\bar D c)\)，\(v=W^2(\partial_s-\bar D c)\)。在所选方向 \(c\) 非减，增速 \(1-W^{-2}\le1\)，所以该段不出坐标域。几何余量至少为这段固有时，再用 (22) 即得。若 \(E_P\to0\)，则这些段上
\[
 |\Delta c|=(1-o(1))\sigma/16,\qquad
 \fint \log[-g(n,v)]\,|ds|\ge \frac1{3\beta}\log(1/E_P)-C .
\]
后一式由 \(-g(n,v)=2W^2-1\) 和 Jensen。两条线不保证从同一点出发，也不保证不同 \(\sigma\) 时能接在一起；没有把这条几何偏离解释为实际波能蓝移。

**附记。** 对 \(E_P\) 不趋零的情形，可只用两套拉回带在中间高斯区的实际四体积除以 \(\sigma^4\) 代替 \(E_P\)。终局仍需解决怎样避免正则球带被割迹割开，或怎样把 (22) 改为允许割迹的内蕴版本。


### 7.1 真空图上的标量恒等式

在 (21) 的光滑区，以下空间微分均相对 \(\bar h\)。令
\[
 \lambda=W^{-2},\quad Z_c=\bar D c,\quad
 L=\tfrac12\partial_s\bar h,\quad C=\bar D^2c,\quad
 \vartheta=\operatorname{tr}_{\bar h}L,\quad d=\bar\Delta c,\quad
 j=(\det\bar h)^{1/2}.
\]
有
\[
 \boxed{\quad
 \lambda R_{\bar h}=-\frac{\partial_s^2 j}{j}
 +\overline{\operatorname{div}}(d Z_c+\bar D\lambda)
 +\frac{|\partial_s Z_c|^2-|\bar D\lambda|^2}{2\lambda}.
 \quad}
\tag{24}
\]
时间微分在 \(c_s=0\) 的无移位空间标签中作，\(Z_c\) 作为逆变向量微分。\(c\) 恒定时此式还原为高斯体积二阶式。证明如下。

令 \(A=\nabla_h^2c/W\)，则图度量的 Hessian 变换给 \(A=WC\)，\(K=W L\)。把 \(n,v\) 的第二形式沿 (16) 投影回来分别是
\[
 W(K\pm A)=W^2(L\pm C).
\]
计算时可先将切片向量直接代入 \(\nabla n,\nabla v\)，两场均为单位测地场，沿各自投影增加的项为零。由 \(n,v=W^2(\partial_s\pm Z_c)\) 与两式 Raychaudhuri 相加，
\[
 \partial_s(W^2\vartheta)+Z_c(W^2 d)
 =-W^2(|L|^2+|C|^2).
\tag{25}
\]
又 \(\partial_s\lambda=2L(Z_c,Z_c)\)，\(\bar D\lambda=-2 C(Z_c,\cdot)^\sharp\)，\(\partial_s Z_c=-2L(Z_c,\cdot)^\sharp\)。


图 \(c\) 嵌在 \(h+dy^2\) 中，取单位法向 \((-u,1/W)\)，其中 \(u=D_h c/W=W Z_c\)。Gauss 与竖直平移 Jacobi 恒等式给
\[
 R_{\bar h}=R_h-2\operatorname{Ric}_h(u,u)+J^2-|A|^2,\quad
 \bar\Delta(1/W)+(\operatorname{Ric}_h(u,u)+|A|^2)/W+Z_c(J)=0,
 \quad J=Wd.
\]
第二式也可直接以 \(1/W\) 为法速、\(Z_c\) 为切速微分平移不变的图平均曲率。真空约束 \(R_h=|K|_h^2-(\operatorname{tr}_h K)^2\)，\(h^{-1}=\bar h^{-1}+u\otimes u\)。代入得
\[
\begin{aligned}
 \lambda R_{\bar h}
 &= |L|^2+|C|^2-\vartheta^2+d^2+2 Z_c(d)+\bar\Delta\lambda\\
 &\quad+2W^2\{ |L(Z_c)|^2-|C(Z_c)|^2
 -\vartheta L(Z_c,Z_c)+d C(Z_c,Z_c)\}.
\end{aligned}
\]
用 (25) 消去前两平方及最后两项，\(\partial_s\vartheta+\vartheta^2=j^{-1}\partial_s^2 j\)，即 (24)。∎

因有 \(|\partial_s Z_c|^2\) 正项及可能很小的 \(\lambda\)，尚不能将 (24) 当作 \(\bar h\) 的一致曲率上界。


## 8. 正则双距离球面的 Euler 项与不可消失的曲率积分

本节不依赖 L2.3，使用真空。仍在 (21) 中，假定 \((s,c)\) 是一片紧球面叶族的两个光滑参数，取
\[
 q=|Z_c|_{\bar h}=\sqrt{1-\lambda}>0,\quad N=\sqrt\lambda,\quad M=N/q .
\]
取 \(m\) 为 \(s\) 层未来法向，\(\nu\) 为层内朝 \(c\) 增大方向的单位法向。两个正交推进向量
\[
 \partial_s=N m,\qquad \partial_c^\perp=M\nu=q^{-2} Z_c .
\]
后者可有角移位，以下不假设二者对易。球面单位二标架中，设 \(k,\ell\) 是相对 \(m,\nu\) 的第二形式，\(\tau,H\) 是各自迹，\(\xi_A=g(\nabla_A m,\nu)\)。用 \(K_S\) 表示球面内蕴高斯曲率。先给一条不涉及高斯流割时的恒等式。

**引理 10.** 在球面密度的 Lie 导数意义下，
\[
 \frac{\mathcal L_{\partial_s}(M\tau\,dA)
       -\mathcal L_{\partial_c^\perp}(NH\,dA)}{NM}
 =
 \left(-2K_S+2|\xi|^2+
 \frac{\Delta_S N}{N}+\frac{\Delta_S M}{M}\right)dA .
\tag{26}
\]
不需要紧球面的坐标平凡化，Lie 导数在沿各自向量输运的局部坐标读即可。

证明。记 \(z_0=K(\nu,\nu)\)，\(a_0=\nu\log N\)。因 \([\partial_s,\partial_c^\perp]\) 纯切向，\(m\log M=z_0\)。在 \(s\) 切片中对球面作速度 \(M\nu\) 的空间变分，
\[
 M^{-1}\partial_c^\perp H
 =K_S+\det\ell+\det k-|\xi|^2+\tau z_0-H^2-\Delta_S M/M .
\]
确切地，Jacobi 零阶项是 \(-\operatorname{Ric}_h(\nu,\nu)-|\ell|^2\)，用 Gauss 及真空约束 \(R_h/2=-\det k+|\xi|^2-\tau z_0\) 得上式。


同理时间变分为
\[
 N^{-1}\partial_s\tau
 = -K_S+\det\ell+\det k+|\xi|^2-\tau^2
    +H a_0+\Delta_S N/N .
\]
由 R1-G 式 (31) 的逐点式加上 lapse 变化即可。直接检验时取
\(N^{-1}\partial_s K=-\operatorname{Ric}_h-(\operatorname{tr}K) K+2K^2+N^{-1}\nabla_h^2 N\)，求切向迹并微分诱导逆度量；最后一项贡献 \((\Delta_S N+H\nu N)/N\)。两式相减，\(\mathcal L_{\partial_s}dA=N\tau\,dA\)，\(\mathcal L_{\partial_c^\perp}dA=MH\,dA\)，正得 (26)。∎

把 \(n,v\) 的正交第二形式分别写成 \(B_+,B_-\)，按 \(\bar h\) 的球面切平面与单位径向 \(q^{-1}Z_c\) 分块，记
\[
 B_\pm=\begin{pmatrix} P_\pm&b_\pm\\ b_\pm^\top& z_\pm\end{pmatrix},
 \quad x_\pm=\operatorname{tr}P_\pm.
\]
则
\[
 x_\pm=N^{-1}(\tau\pm qH),\qquad
 b_\pm=\xi\mp q^{-1}D_S\log N,\qquad
 z_\pm=q^{-2}\partial_s\log N\mp\partial_c^\perp\log N.
\tag{27}
\]
第一式来自 \(n,v=N^{-1}(m\pm q\nu)\)。混合项在 boosted 标架下是 \(\xi\pm d(\operatorname{arctanh}q)\)，也可直接算。第三式由 §7.1 的 \(W^2(L\pm C)\) 及 \(\lambda_s=2L(Z_c,Z_c)\)。


**定理 11.** 对每张光滑双距离球，
\[
\begin{aligned}
 \partial_s\int \frac{x_++x_-}{2}\,dA
 -\partial_c\int\frac{x_+-x_-}{2}\,dA
 &=-8\pi+\int \mathcal E\,dA,\\
 \mathcal E
 &=|b_+|^2+|b_-|^2+(1-q^{-2})^2|D_S\log N|^2\\
 &\quad-\tfrac{1+q^2}{4}(x_++x_-)(z_++z_-)\\
 &\quad-\tfrac{1+q^{-2}}4(x_+-x_-)(z_+-z_-).
\end{aligned}
\tag{28}
\]
证明。将 (26) 分母收进各 Lie 导数，左边额外出现
\((\tau/N)\partial_s\log(NM)-(H/M)\partial_c^\perp\log(NM)\)。因 \(d\log M=q^{-2}d\log N\)，代入 (27)，把这两项移到右即得最后两项。再对球面分部，\(\int\Delta_S N/N=\int |D_S\log N|^2\)，\(M\) 类似。余下即由 (27) 及 Gauss–Bonnet 成立。∎

**推论 11.1.** 在 \((s,c)\) 平面边长 \(D\) 的正方形 \(\mathcal R\) 上有整族上述球面，\(q\ge q_0>0\)。则
\[
 \fint_{\mathcal R}\int_{S_{s,c}}
 (|B_+|^2+|B_-|^2+D^{-2})\,dA\,ds\,dc
 \ \ge c(q_0)>0 .
\tag{29}
\]
在 (28) 乘紧支非负截断，内部中半为一、导数 \(O(1/D)\)。分部及 Young，不等式 \(|D_S\log N|\le (|b_+|+|b_-|)/2\) 给 (29)。


**定理 12（无需球面度量预紧的尺度界）。** 取正方形 \(\mathcal R\) 如上，且 \(\rho,r\ge D\) 在此域成立。令
\[
 \lambda_*=\inf_{\mathcal R}\lambda,\qquad
 m_{\rm av}^2=\fint_{\mathcal R}\operatorname{Area}(S_{s,c})\,ds\,dc .
\]
在中间 \(3/4\) 边长的同心正方形，令 \(R_*\) 是所有点的 \(n\) 向未来、\(v\) 向过去的余量（定义如命题 9）的下确界，再与 \(D\) 取小。则
\[
 \boxed{\quad
 \lambda_* R_* D\ \le\ C(q_0)m_{\rm av}^2,\qquad
 \lambda_* \ \le\ C(q_0)\,m_{\rm av}/D .
 \quad}
\tag{30}
\]
第二式意谓，若球面面积尺度远小于双距离窗口，必在某处有
\(-g(n,v)\ge c D/m_{\rm av}\)。不需要归一化曲率上界、截面振荡界或视界末态，也无需 (7) 的高斯调和估计。这里只保留整块正则双距离球面族及 \(q\) 下界。

证明。在中间 \(3/4\) 上，
\[
 |\Theta_\pm|=|\operatorname{tr} B_\pm|\le C/R_*,\qquad R_*\ge c\lambda_*D .
\tag{31}
\]
第一式由两个方向上的 Raychaudhuri，利用 \(\rho,r\ge D\) 给另外两侧的余量。第二式沿 \(n\) 向未来或 \(v\) 向过去走 \(s\) 参数长度 \(D/10\)，该方向的 \(c\) 速度至多 1，固有时 \(\int \lambda\,|ds|\)，故得。若参数域有多分支，应取一个紧的球面丛，要求在内参数域无额外角边界。


还有不损失 \(\lambda_*^{-1}\) 的一阶界。记 \(dY=dA\,ds\,dc\)，则 \(dV_g=(\lambda/q)dY\)。由 (18)、(19) 或 \(\Theta_\pm=\lambda^{-1}(\vartheta\pm d)\) 的单侧迹界，
\[
 \lambda(|\Theta_+|+|\Theta_-|)\le C\lambda/D -2d,
 \quad d=\bar\Delta c .
\]
在固定的 \(s\) 上，\(\bar h\) 的体积元为 \(q^{-1}dA\,dc\)，故在 \(\mathcal R\) 内乘中间 \(3/4\) 为一的非负截断，用此体积元对 \(d\) 分部，得
\[
 \int_{(3/4)\mathcal R}\lambda(|\Theta_+|+|\Theta_-|)\,dY
 \le (C/D)\int_\mathcal R dY.
\tag{32}
\]
这里 \(q\ge q_0\)，且截断关于 \(c\) 的导数至多 \(C/D\)，不需 \(q\) 的导数。

取 \(X=n,v\) 分别使用
\(\operatorname{div}_g(\Theta_\pm X)=\Theta_\pm^2-|B_\pm|^2\)。
用支在中间 \(3/4\) 且在中半为一的截断 \(\eta(s,c)\)。因 \(|X\eta|\le C/(\lambda D)\)，(31)、(32) 给
\[
 \int_{(1/2)\mathcal R}\lambda |B_\pm|^2\,dY
 \le C\int_{(3/4)\mathcal R}
  \left(\lambda\Theta_\pm^2+D^{-1}|\Theta_\pm|\right)dY
 \le \frac{C}{R_*D}\int_\mathcal R dY.
\]
最后将 (29) 用于中半正方形，得 \(D^2\le C(\lambda_* R_* D)^{-1}\int_\mathcal R dY\)。再用 (31)，即得 (30)。∎


## 9. 有割迹时的另一种 Euler 估计

(28) 的二次部分有额外消去。代入 \(b_--b_+=2q^{-1}D_S\log N\)，得
\[
 \mathcal E=\frac{(1+q^2)^2}{4q^2}
 \sum_{\pm}(|b_\pm|^2-x_\pm z_\pm)
 -\frac{(1-q^2)^2}{2q^2}\langle b_+,b_-\rangle
 +\frac{1-q^4}{4q^2}(x_+z_-+x_-z_+).
\]
自乘项中的 \(|b|^2-xz\) 是带符号二阶子式之和，因此秩一爆发的平方不出现。不过不能直接卷积后使用 (28)，因为卷积破坏单位 eikonal。下面给一般两个光滑函数的办法。

**命题 13.** 在四维真空中，令 \(u,w\) 为两个光滑函数，\(A=\nabla u,\ B=\nabla w\)，\(H=\nabla^2 u,\ K=\nabla^2 w\)，
\(\Delta=g(A,B)^2-g(A,A)g(B,B)\)。在非负紧支测试 \(\psi\) 的支集上，假设 \(\Delta\ge\delta>0\)，且 \(A,B,g,g^{-1}\) 关于某个辅助正定标尺均有界。令 \(\mathcal K\) 为双等值面的内蕴高斯曲率。则
\[
 \left|\int\psi\sqrt\Delta\,\mathcal K\,dV_g\right|
 \le C\int\left\{|d\psi|(|H|+|K|)
 +\psi\left(|H\wedge H|+|H\wedge K|+|K\wedge K|\right)\right\}\,dV_g .
\tag{33}
\]
此处 \(H\wedge K\) 指仅在**第一对微分指标**反对称化的量，
\((H\wedge K)_{ijab}=H_{ia}K_{jb}-H_{ja}K_{ib}\)；
常数只依赖上述代数界。无需标尺的导数。


证明。Gauss 方程中，第二形式项是两法向上的 Hessian 切向限制的二阶子式组合，系数有界。真空使切平面的环境截曲率等于正交法平面截曲率（若以未除负 Gram 行列式的曲率分量记则异号），在正交四标架下由四个对角 Ricci 相加减可直接核对。因此余下的积分至多差一个符号为
\[
 \int (\psi/\sqrt\Delta)
   (A^iB^j-B^iA^j) B^k\nabla_i H_{jk}\,dV_g ,
\]
这里用协变导数交换。分部后，落到 \(\psi\) 的项给首项。落到 \(\Delta,B^k\) 的项保留 \(i,j\) 反对称，所以只用到二阶子式。落到 \(A^i B^j-B^i A^j\) 时，仍有同一反对称性。具体地 \(\nabla_i(A^i B^j-B^i A^j)=\nabla_i[(\delta^i_a\delta^j_b-\delta^i_b\delta^j_a)A^aB^b]\)，先保留 Kronecker 张量再与 \(H_{jk}\) 缩并即可。∎

**一侧割迹的用法。** 若一侧 \(w\) 光滑且 \(K\) 一致有界，而 \(u\) 在紧块上仅半凸且 Lipschitz，则 \(u\) 的坐标卷积在稍小块上有统一的一阶导数界、二阶导数的 \(L^1\) 界和二阶自乘子式的 \(L^1\) 界。最后一条可先对 \(u+C|x|^2\) 作凸化，其欧氏 Hessian 为半正定，全部二阶子式的绝对值由主二阶子式之和控制。这个和等于
\(\operatorname{div}((\Delta f)Df-D^2f\,Df)/2\)
（本段 \(\Delta\) 为欧氏 Laplace），故乘内截断后由前两条控制。换成协变 Hessian 的附加项也受控。


故若卷积后在给定参数域上仍一致横截，(33) 可对近似族使用，右侧不会随单侧割迹的平滑厚度发散。对紧支于参数域的 \(\eta\ge0\) 取 \(\psi=\eta(u,w)\)，假定其原像紧且无额外边缘，左侧由 coarea 和 Gauss–Bonnet 正是
\[
 2\pi\left|\int\eta(\alpha,\beta)
   \,\chi(\{u=\alpha,w=\beta\})\,d\alpha\,d\beta\right| .
\]
若原族在此域有球面丛拓扑，且每个紧子块有横向流使 \(u\) 在 \(w\) 层内沿流严格单调并有统一正导数下界，则可在稍小域沿该流将近似等值面表示为原等值面上的图。严格性在足够小的卷积下保持（流场光滑，导数分布有界），此时拓扑不变。流不存在时不作该推断。

**限定。** 两侧同时有割迹时，(33) 的混合项未必可由同一凸化论证控制。秩一 \(H=aa^\top,K=bb^\top\) 时该项对夹角只消去一次正弦，凸函数之和的二阶主子式之和却含正弦平方。这里不声称跨过全部割迹。只有局部半凸常数的定性界时，(33) 也不给宏观 \(D\) 一致的定量界。


### 9.1 只求局部拓扑积分时可同时过两侧卷积

若愿意付出固定紧块上辅助度量的曲率界，上一段的混合项困难可以避开。取任意光滑正定度量 \(g_0\)，双等值面的 Euler 数在 \(g_0\) 下计算不变。假定卷积后仍一致横截、等值面紧且无边，\(u,w\) 均分别局部半凸或半凹且 Lipschitz。则在固定内紧参数块 \(K_0\) 上
\[
 \sup_\epsilon\int_{K_0}
  |\chi(\{u_\epsilon=\alpha,w_\epsilon=\beta\})|\,d\alpha\,d\beta <\infty
\]
（假设全部相应原像落在同一内紧时空块，横截常数一致）。事实上对 \(g_0\) 用 Gauss 方程、coarea 和 Gauss–Bonnet，环境曲率由紧块界控制，第二形式项只涉及两 Hessian **在两对指标中均反对称化**的混合子式。把两函数各自换号并加二次项使欧氏 Hessian \(S,T\) 非负；混合二阶子式由
\(\bigwedge^2(S+T)-\bigwedge^2 S-\bigwedge^2 T\)
控制，三项均有刚证的局部 \(L^1\) 界。换联络与内外基只损失有界系数和已控低阶项。按有限坐标覆盖作局部估计即可，光滑单位分解拼成的全局卷积仍有统一半凸下界。这一步不涉及真空，也不产生跨时段的统一尺度常数。


## 10. 两个距离接近相切时保留损失

把定理 12 的 \(q_0\) 依赖显式化。设
\[
 q_*=\inf_{\mathcal R}q>0,\qquad
 M_1^2=D^{-2}\int_{\mathcal R} q^{-1}\,dY .
\]
在正则球面族上有
\[
 q_*\,\lambda_* R_*D\le C M_1^2,\qquad
 q_*\,\lambda_*\le C m_{\rm av}/D.
\tag{34}
\]
事实上 (32) 两边把 \(dY\) 同时换为 \(q^{-1}dY\) 后常数为绝对常数，因为这才是 \(ds\,d\bar V\)，对 \(c\) 的截断分部只花费 \(|\bar D c|^2\le1\)。故
\[
 \int_{(1/2)\mathcal R}\lambda q^{-1}(|B_+|^2+|B_-|^2)dY
 \le \frac{C}{R_*D}\int_{\mathcal R}q^{-1}dY .
\]
由 §9 化简的 (28)，\(|\mathcal E|\le C q^{-2}(|B_+|^2+|B_-|^2)\)，从而
\[
 D^2\le C\int_{(1/2)\mathcal R}(D^{-2}+q^{-2}(|B_+|^2+|B_-|^2))\,dY
 \le \frac{C}{q_*\lambda_* R_*D}\int_{\mathcal R}q^{-1}dY.
\]
再用 \(R_*\ge c\lambda_*D\)，\(M_1^2\le m_{\rm av}^2/q_*\) 即得。故对于球面面积尺度 \(o(D)\) 的族，要么两侧时间梯度在某些点近乎同向，要么在另一些点相对洛伦兹因子大。两个极端的点不能互相替代。


### 10.1 单侧高斯投影可容许另一侧有割迹

(22) 的单独 \(d_n\) 项只要求 \(\rho\) 在所用带上光滑，另一侧可以不光滑。具体而言，若 \(B\) 是紧的无时序相关 Lipschitz 图，\(\rho\) 在其上正则且从 \(\sigma/2\) 变化到 \(3\sigma/4\)，沿 \(n\) 倒至 \(\rho=\sigma/4\) 后成为一条拓扑球带。在其标签上设 \(u\) 为到达时刻。再假定在中间固定宽度的 \(u\) 取值段上有光滑场 \(Y\) 与某个 \(\delta>0\)，使
\(Y u\ge\delta\) a.e.，且各水平为拓扑球。这里 \(\delta\) 可依赖具体带，不进入估计。则 (22) 的 \(d_n\) 项成立。沿 \(v\) 的一项可对偶使用。

事实上无时序性给 \(|du(X)|\le |J_X(u)|\) a.e.，到 (22) 所需的 Jacobi 上界仍然一样。把 \(u\) 在标签空间内作局部光滑近似和单位分解；在中间略小取值段上，近似的 \(Y\) 导数仍 \(\ge\delta/2\)，一阶范数上界至多变为两倍，因为固定带上标签度量光滑。沿 \(Y\) 的各条轨道靠原水平严格递增，故新水平同胚于原水平，光滑后即二球。截出固定比例的中带即可用 L2.3。对 \(\mathcal S_\sigma\) 的应用取 \(u=\sigma-c\)。若 \(B\) 取自 \(\partial P\)，即便边界 Lipschitz，也能用同一投影法得到 (7)；到达时间沿某个场严格单调及球面截面的条件仍需核实。


### 10.2 有限余量的归一化体积差代替总量

即使 \(\mu_P>0\)，在 (34) 中仍可在下列情况下得到可求和界。设 \(\mathcal R\) 长度 \(D\) 的各点 \(\rho\in[D,C D]\)。若所有经过这族球面点的 \(\Sigma\) 最大法线，在 \(\rho=C' D\) 以前或退出 \(P\)、或不再最大、或在 \(M\) 内终止（\(C'>C\) 固定），则
\[
 M_1^2\le C'' D^2\,[Z_P(D/2)-Z_P(2C'D)] .
\tag{35}
\]
这里 \(Z_P\) 是 R1-G 式 (27) 的归一化三体积，取单调代表，必要时对端层从外侧取迹。事实上，在每个固定 \(s\) 层上把整个所用的 \(c\)-带向过去投影到 \(\rho=D/2\)。如 (17)，其 \(\bar h\) 三体积至多为这批标签在 \(\rho=D/2\) 层的三体积乘常数。按逐线 \(j/(a+\rho)^3\) 非增、出界或失去最大性后贡献取零，标签的归一化三体积至多为 (35) 的括号。乘 \(O(D^3)\)，再沿 \(s\) 积分后除以 \(D^2\) 即得。取 \(D\) 大于初始 \(a\)。

结合 (31)、(34)，在 \(D=2^k\) 各有上述一块时，
\[
 \sum_k q_{*,k}\lambda_{*,k}^2<\infty .
\]
这是有出界条件的动力学估计；没有从正则球带本身推出出界。若大批标签永远向未来留在 \(P\)，则不能直接以归一化体积差替代总量。


### 10.3 图度量与角度的能量

仍用 (34) 的符号。设 \(\bar G=ds^2+\bar h_s,\ \alpha=\arcsin q\in(0,\pi/2)\)，则在中间半块还有**常数不含 \(q_*\) 或 \(\lambda_*\)** 的估计
\[
 \int_{(1/2)\mathcal R}
 \left[
 |d\alpha|_{\bar G}^2+
 \lambda^{-1}\left(|\partial_s\bar h|_{\bar h}^2+
                  |\bar D^2 c|_{\bar h}^2\right)
 \right]dV_{\bar G}
 \le C\frac{D}{R_*}\,M_1^2.
\tag{36}
\]
事实上 \(dV_{\bar G}=q^{-1}dY\)，\(B_\pm=\lambda^{-1}(L\pm C)\)，故 §10 首个积分不等式给后两项。前一项直接由
\[
 \partial_s\alpha=-Nq(z_++z_-)/2,\quad
 q\partial_c^\perp\alpha=N(z_+-z_-)/2,\quad
 D_S\alpha=N(b_+-b_-)/2
\]
及 (27)。因此可在距离相切或接近类光的两端同时使用同一角度的 Dirichlet 能量。该界仍含余量 \(R_*\)。即使小尺度平均能量很小，四维 \(L^2\) 本身不给角度振荡的上界。


### 10.4 不要余量时的分布估计

还有不带 \(R_*\) 的截断式。记 \(\mathcal V=\int_{\mathcal R}dV_{\bar G}\)，在中间半块对任意 \(k\ge1\) 有
\[
 \int_{\{D|B_\pm|>k\}}\lambda\,dV_{\bar G}\le C\mathcal V/k .
\tag{37}
\]
事实上 (32) 在 \(q^{-1}dY\) 测度中给
\(\int_{(3/4)\mathcal R} \lambda D|\Theta_\pm|\,dV_{\bar G}\le C\mathcal V\)。
将定理 12 最后一段的散度改为
\(\operatorname{div}_g(F_k(D\Theta_\pm)X)\)，其中 \(F_k\) 单调，\(|F_k|\le 2k\)，在 \([-k,k]\) 上为恒等。散度等于
\[
 F_k(D\Theta_\pm)\Theta_\pm-D F_k'(D\Theta_\pm)|B_\pm|^2.
\]
仍以同一截断分部，\(|X\eta|\le C/(\lambda D)\)，\(dV_g=\lambda\,dV_{\bar G}\)，故中半块
\[
 \int_{\{D|\Theta_\pm|\le k\}}\lambda D^2|B_\pm|^2 dV_{\bar G}\le C k\mathcal V.
\]
另一区域用迹的一阶界直接估计，得 (37)。特别地每个 \(0<p<1\) 有
\[
 \int_{(1/2)\mathcal R}
 \lambda^{1-p}
 \big(D|\partial_s\bar h|+D|\bar D^2 c|\big)^p\,dV_{\bar G}
 \le C_p\mathcal V .
\]
此式两端的常数都不依赖余量和相对快度。弱 \(L^1\) 无法代替 (29) 所需的二次项。


### 10.5 直接对任意开过去集的年龄带使用

(37) 的原理还给出不需双距离球带的结论。取初影紧的开过去集 \(P\)，\(T>0\)，在 \(\rho\) 正则处记 \(B_n\) 为 \(n=-\nabla\rho\) 的正交第二形式。取几乎处处的 \(T\) 层。对一切 \(k\ge1\)，有
\[
 \operatorname{Vol}_4
 \{p\in P:T\le\rho\le 2T,\ T|B_n|>k\}
 \le C k^{-1} T\,\operatorname{Vol}_3(P_T).
\tag{38}
\]
**无需**余量、截面拓扑、视界正则或末态控制。正则处以外的集合为四维零测；该结论只计通常的函数部分，不将割迹处的分布 Hessian 当作函数。

证明。对每个 \(\rho=T\) 的正则标签，沿最大化法线至 \(2T\)、离开 \(P\)、终止或割焦以前，令 \(j(T)=1\) 为相对 Jacobian，\(\Theta=j'/j\)。有 \(j\le8\)，\(\Theta\le3/T\)，\(j\) 先增后减，故
\(\int |\Theta|j\,dt\le16\)。在任意内子段用
\[
 (j F_k(T\Theta))'
 \le j\Theta F_k(T\Theta)-j T F_k'(T\Theta)|B_n|^2 .
\]
两端项各绝对值至多 \(16k\)，故
\(\int_{\{T|\Theta|\le k\}}T |B_n|^2j\,dt\le Ck\)。
取极限至实际终止时，切出迹大于 \(k/T\) 的时段再用一阶界。由最大化法线参数化得 (38)。∎


**对数加强。** 可把弱一阶控制加强为对每个 \(\epsilon>0\)
\[
 \int_{P\cap\{T<\rho<2T\}}
 \frac{|B_n|}{\log^{1/2+\epsilon}(2+T|B_n|)}\,dV
 \le C_\epsilon\operatorname{Vol}_3(P_T).
\tag{39}
\]
事实上按上一证明逐线取实际终止参数 \(b\le2T\)。在 \(T<t<b\) 有 \((b-t)|\Theta|\le3\)，正部用初值比较，负部用无焦至 \(b\)。将 \(-\Theta'\ge|B_n|^2\) 乘 \((b-t)j\) 分部，得到
\[
 \int_T^b (b-t)|B_n|^2 j\,dt\le C+C\int_T^b|\Theta|j\,dt\le C .
\]
在 \(T|B_n|\le \sqrt{T/(b-t)}\) 的部分直接积分，在余下部分
\(\log(2+T|B_n|)\gtrsim 1+\log(T/(b-t))\)。
用 Cauchy–Schwarz，第二因子的平方积分至多
\[
 C\int_0^T \frac{du}{u(1+\log(T/u))^{1+2\epsilon}}<\infty ,
\]
即可。相同论证给
\(\int_{\{T|B_n|\le k\}}|B_n|\,dV\le C\sqrt{1+\log k}\operatorname{Vol}_3(P_T)\)
（截去 \(b-t<T/k\) 后用同一加权平方界）。


### 10.6 回到正则球带

(39) 的逐线证明也加强了 (37)。取
\(\mathcal B=|\partial_s\bar h|_{\bar h}+|\bar D^2c|_{\bar h}\)，则
\[
 \int_{(1/2)\mathcal R}
 \frac{D\mathcal B}{\log^{1/2+\epsilon}(2+D\mathcal B/\lambda)}
 \,dV_{\bar G}
 \le C_\epsilon\,\mathcal V .
\tag{40}
\]
说明边界通量的控制。对 \(n\) 向未来和 \(v\) 向过去分别输运。二者的 \(s\) 速度分别为 \(\lambda^{-1},-\lambda^{-1}\)，\(c\) 速度均为 \(q^2/\lambda\)，而 \(dV_g=\lambda\,dV_{\bar G}\)。故在外正方形与中半之间选定一条入流 \(s\) 边和一条入流 \(c\) 边，通量之和至多 \(C\mathcal V/D\)，只需对边的位置平均。另两条边可取稍内的出流边，仍包住中半。流线不会重复进入，且每段固有时至多 \(D\)。入流时的未来 \(n\) 或过去 \(-v\) 膨胀至多 \(3/D\)，因 \(\rho,r\ge D\)。以入流通量为分解测度，沿流 \(j'=\Theta j\) 且 \(j\le e^3\)，重复 (39) 的证明，得两项
\(\lambda D |B_\pm|/\log^{1/2+\epsilon}(2+D|B_\pm|)\)
关于 \(dV_{\bar G}\) 的积分界。再用 \(B_\pm=\lambda^{-1}(L\pm C)\)，即得 (40)。该式在 \(q\to0\) 或 \(R_*/D\to0\) 时无常数损失。若 \(\lambda\) 极小，分母仍可能很大。


## 11. 反向模型和符号核对

取双曲闭三流形 \((F,h_{-1})\)，平直 Milne 商
\[
 g=-dt^2+t^2 h_{-1},\quad t>0,
 \qquad\Sigma=\{t=a\}.
\]
在 \(F\) 的注入半径内以某个 \(p\) 为中心取测地极距 \(d\)。对 \(z=(T,p)\)，
\(r=(T^2+t^2-2Tt\cosh d)^{1/2}\)
于时间相关域内，取 \(T\to\infty\) 则 \(Z-r\to t\cosh d-a\)。因此 \(S=s+a=t\cosh^2(d/2)\)，\(c=t\sinh^2(d/2)\)，\(t=S-c\)，\(q^2=c/S\)，面积为 \(16\pi Sc\)。极限中 \(B_+=I/t\)，\(B_-=0\)。代入 (28)，左侧为
\[
 (\partial_S-\partial_c)\frac{16\pi Sc}{S-c}
 =-16\pi\frac{S^2+c^2}{(S-c)^2},
\]
右侧为 \(-8\pi-8\pi(S+c)^2/(S-c)^2\)，一致。此模型有无穷长的隐藏宇宙型观察者，归一化体积极限正。对照地，平直静态三环面乘时间有归一化体积极限零，但同类极限 \(c\equiv0\)。二者的 Cauchy 片都紧，与原题非紧 AF 片不同；它们只说明局部真空和距离比较尚容许不同的整体晚期行为，未给 AF 反例。


**对 R2-L §11 的适用范围。** (38)、(39) 的逐线形式不使用初始 Cauchy 片或极大化，只需一张光滑局部类空图的法指数、统一的初始膨胀上界，以及考察时段尚未遇到首焦。换作有限长度尺度 \(D\)，从首次入流起计到不超过 \(D\) 的终点，按 \(j\) 加权，每个标签的 (39) 左端逐线积分为 \(O_\epsilon(1)\)，常数还依赖 \(D\Theta_{\rm entry}^+\) 上界。故即便坏标签稠密，其尚未焦聚部分在带重数的时空体积积分中的该项贡献至多为标签测度乘常数。该推论不去掉权 \(j\)，不穿过首焦，也不给每个小圆球以无孔的光滑坐标。由此不能直接补齐 R2-L (59) 与 L2.4 之间的缺口。


## 12. 停点

**完整原题未证，未否定。** 主要无条件进展是 (2) 的终端零散度、(4) 的时距体积、(9)–(14) 的年龄层小周长和多数权重长高斯标签，以及 (38)、(39) 的弱一阶和对数积分。首次出现大块隐藏域时，还不能由权重大推出内在宽的无焦球带。若能在双距离正则区取得球面族，(26)–(34) 以真空方程和 Euler 数得到角度或大相对快度的定量要求，且无需截面几何光滑预紧；(7)、(22) 另用了负责人候选 L2.3。后续要克服切片的拓扑和割迹，且大相对快度与实际波的弱延拓障碍之间仍需新的动力学论证。反向模型仅用于排错，都不满足 AF 构造要求。未据这些结果判断泛型性或优先权。

**时间。** 主攻 2026-12-27 02:19 UTC 起，03:17:53 后一次工具时间回显至 03:23:06 UTC，已越过 03:19 停点，随即收尾。自然经过约 64 分钟，无可核实的断线补时，不因读数间隔追加。待负责人另派 R3。
