# R05-C　开 CMC 域的侧界通量与无散

接[有限法流稿](R05-C-有限法流域的体积归一和正频访问.md) §3，去掉闭片，先不用 lapse 的起伏假设，只在一层初标过渡带测侧界通量。给真实竖返、秩一费用和强终量的三个不同门槛。证明也说明该稿推论 3 在真空情形其实自动有满竖返。

## 1　固定的初标截断

设 \(s=1/\tau,\ \lambda=\log(s_0/s),\ g=-N^2ds^2+h_s\)，闭片条件全部去掉，只设开物理法标号 \(y\in Y\) 上有单射法流乘积，且
\[
 \begin{gathered}
   0<N_-\le N\le N_+<\infty,\quad
   \operatorname{tr}B=1,\quad q=1-|B|^2=-s^2R(h_s)\ge0,\quad B=sk^\sharp,\\
   \bar h=s^{-2}h_s,\qquad (1-\Delta_{\bar h})(N-1)=Nq,\qquad
   \bar w\,dy=s^{-1}dV_{h_s},\quad
                     \partial_\lambda\bar w=(1-N)\bar w .
 \end{gathered}                                                     \tag{1}
\]
dy 为初片体积，lapse 方程由真空 CMC 变分。取非负光滑 \(\chi\in C_c^\infty(Y)\)，被测弱图在稍宽内底盘上的整片充分晚真尾所涉及的所有法标号均在 \(\chi=1\) 处，各处趋顶时 \(s\to0\)。允许反复进出该真图。

令 \(\mathcal U\) 为法流标号微分，在初始正交架和沿 M 投影平行架读取，\(\mathcal A=(\det\mathcal U)\mathcal U^{-t}\)。同[固定快线稿](R05-C-闭CMC端的固定快线.md) (5)，
\[
    \mathcal U'=-NB\mathcal U,\qquad
    \mathcal A'=-N(I-B)\mathcal A,\qquad
        \mathcal A^t\mathcal A\ \text{单调非增},\qquad
       \bar w|\nabla_{\bar h}\chi|=|\mathcal A\,d\chi| .          \tag{2}
\]
末式用 \(\det\mathcal U=s\bar w\) 及初架升降指标。故以下两项均可用固定初标带上的未加权 lapse 梯度过估，
\[
    b=|\nabla_{\bar h}N|,\qquad
    B_\chi=\int_Y b|\mathcal A\,d\chi|\,dy,\qquad
    B^-_\chi=\int_{\{N<1\}} b|\mathcal A\,d\chi|\,dy .             \tag{3}
\]
只在 \(d\chi\ne0\) 处测量，不看被测弱图内任何 lapse 梯度。

## 2　满竖返的费用

**定理 1。** 若沿任一列 \(L\to\infty\) 有
\[
                          \int_0^L B^-_\chi\,d\lambda=o(L),       \tag{4}
\]
则被测弱顶有满竖返。反过来，正量非竖返要求该积分在所有充分大的 L 有共同正的线性下界。特别 \(N\ge1\) 在所选过渡带上即足够，内部可有 \(N<1\)。

证明。由 \(q\ge0\) 和 Kato 正部，
\((1-\Delta_{\bar h})(1-N)_+\le0\)。以 \(\chi\) 测，并以 \(\bar w\,dy\) 积分（只是片体积 \(dV_{\bar h}\) 的常倍），
\[
             \int\chi(1-N)_+\bar w\,dy\le B^-_\chi .
\]
由 (1)，
\[
        \int \chi\sup_{0\le\lambda\le L}\bar w\,dy
                  \le \int\chi\bar w(0)\,dy+\int_0^L B^-_\chi d\lambda .
                                                                    \tag{5}
\]
用 \(N\ge N_-\) 和[首访稿](R05-C-首访预算与满竖返.md) (4) 即证，因所有实际所涉标签都满足 \(\chi=1\)。逆向取逆否即可。并由旧 R16-L 定理 11 得 \(\operatorname{div} F=0\)，F 是未按图时归一的顶通量。

## 3　有限侧界费用下的局部积分

**定理 2。** 若 \(\int_0^\infty B_\chi d\lambda<\infty\)，则
\[
 \begin{split}
    &\int\chi\sup_{\lambda\ge0}\bar w\,dy<\infty,\\
    &\int_0^\infty\!\int\chi\big(|N-1|+q+b^2\big)\bar w\,dy\,d\lambda<\infty .
 \end{split}                                                       \tag{6}
\]
特别 \(\chi\bar w\) 逐点几乎处处和强一次趋向 \(\chi\bar w_*\)，终量容许为零。在图底，记 \(s^{-1}dV_{h_s}=\rho\,dx,\ T=\partial_t/\sqrt{-g_{tt}},\ v=T/\Lambda-M,\ \Lambda=-g(T,M),\ D=1-B(v,v)\)，则
\[
       \int_0^\infty\!\int_A
        \rho\big[D+\Lambda^{-2}+|B-v^\flat\otimes v^\flat|^2\big]dx\,d\lambda
                                                          <\infty, \tag{7}
\]
而且[物理 CMC 稿](R05-C-物理CMC收缩与正标曲率费用.md) (6)、(11)–(13) 的局部式全数成立，N 的偏差项取绝对值。

证明。由 (5) 已有首式和 \(\int\chi(1-N)_+\bar w<\infty\)，用 (1) 非负的终体积知相反变差也有限。再用 lapse 方程依次测 \(\chi,\chi(N-1)\)，
\[
  \int\chi Nq\bar w\le \int\chi|N-1|\bar w+B_\chi,\qquad
  \int\chi b^2\bar w\le C\int\chi q\bar w+CB_\chi .
\]
这里空间积分对 dy，误差仅用 (2)、(3)。这给 (6)。

在图内每片 \(\int\rho\le C,\ f-f_s=O(s)\) 分别用 (5)、\(N\le N_+\)。故物理稿 (8) 由无散和同一迹估计得到。该稿 (9) 逐片测试，沿 \(\lambda\) 积分，吸收 \(O(sE/\Lambda)\) 误差的代价为 \(\int s^2 E^2\rho\)，由真图 \(E=|\partial g_X|\) 平方可积及 \(N\ge N_-\) 控制，得 (7)。其它所引各式只用这些积分、逐点真空方程及同一迹估计，闭片上用的 lapse 积分已由 (6) 替换。

**推论 3。** 若再有 \(\int^\infty\int_{\rm 图} b\,\rho\,dx\,d\lambda<\infty\)，则 \(\rho\) 逐点几乎处处和局部强一次收敛，有物理稿 (14)、(15) 的终量和二次深度。充分条件为 \(\int^\infty\sup_{\rm 图} b\,d\lambda<\infty\)。这是因为该稿 (13) 的 \(\rho |U|\le\rho b\)，而其余项已一次可积。

## 4　与起伏控制合并

设整个 Y 初体积有限，且
\[
       \int^\infty \big(\operatorname{osc}_Y N+\sup_Y b\big)d\lambda<\infty .
                                                                    \tag{8}
\]
则 (3) 由 \(\|\mathcal A\|\le1\) 保证有限，故定理 1 至推论 3 均成立。以 \(V=\int_Y dV_{h_s}\)，\(W=V/s,\ m=\int_Y N\,dV_{h_s}/V\)。\(w/V\) 对初片体积有统一正双向界，故 \(W\) 有界，且
\[
           \int_0^\infty |W'|\,d\lambda
                 =\int_0^\infty W|1-m|\,d\lambda<\infty .         \tag{9}
\]
事实上用固定 \(\chi\ne0\) 的 \(\int\chi\bar w\asymp W\)，在该区域比较 \(|1-m|\le |1-N|+\operatorname{osc}N\)，再用 (6)。如不具备包含全图的单一截断，本段的 (9) 和 \(W\) 有界只须任取一个非零内支 \(\chi\) 使用 (5)、(6) 的纯物理部分即可。因此即使图使用了 Y 的全部标号，在 (8) 下仍有 \(V\le Cs\) 及[有限法流稿](R05-C-有限法流域的体积归一和正频访问.md)推论 3 的满竖返。也可由 \(w/V\) 统一可比、(9) 和 \(\int\sup b<\infty\) 将 (6) 中的 lapse 偏差及梯度直接推广到全 Y，图底结论相同。

此时 \(\rho\) 的图内极限与物理 \(W\) 有共同判别。由有限法流稿 (9) 及 (4)，几乎处处
\[
          \lim \rho= \frac{J_0\,W(\infty)}{\lim(V\Lambda)} .
\]
因此或者几乎处处严格正，或者恒为零。若另有 \(\int^\infty\sup_Y q<\infty\)，则
\[
           W(\infty)=0\quad\Longrightarrow\quad
                   W(L)\le C_\chi\int_L^\infty B_\chi\,d\lambda .
                                                                    \tag{10}
\]
事实上 \(W_\chi=\int\chi\bar w\) 满足 \(-W_\chi'\le N_+\sup q\,W_\chi+B_\chi\)，乘积分因子并从 L 积至无穷即可。在 (8) 下取任一非零内支截断。若有一这样的截断满足 \(\int_L^\infty B_\chi=o(W(L))\) 沿某列成立，则终量严格正。

## 5　开域中的固定快线

这个附加项只用 (6) 的纯物理部分，不需要一根竖线通过整个端。设 \(\operatorname{supp}\chi\) 上有光滑未来单位轴 T，\(E_T=|\nabla T|_{g+2T^\flat\otimes T^\flat}\)，
\[
       \int_0^\infty\!\int \chi s^2 E_T^2\bar w\,dy\,d\lambda<\infty,
      \qquad
           \int_0^\infty\!\int|\mathcal A\,d\chi|\,dy\,d\lambda<\infty .
                                                                    \tag{11}
\]
则对几乎每个 \(\chi(y)>0,\ \bar w_*(y)>0\) 的固定标签，成立[固定快线稿](R05-C-闭CMC端的固定快线.md)定理 1 的全部结论，包括 \(\lim\mathcal A^t\mathcal A\) 非零秩一及其像为唯一固定快线。这是有侧界的版本。

证明。用片散度恒等式 \(s\operatorname{div}_h v=D+O(s E_T/\Lambda)\)，乘 \(\chi\bar w\) 积分，分部只产生至多 \(\int |\mathcal A\,d\chi|\) 的额外项，故 \(\int\chi D\bar w<\infty\)。与 (6)、(11) 及固定快线稿法导公式合用，即有该稿 (4) 的带 \(\chi\) 版本，\(N-1\) 取绝对值。在 \(\bar w_*>0\) 的固定 y 上最终 \(\bar w\) 有正下界，这里不要求单调。于是同稿 (5)–(7) 的线性方程及论证适用。

以上结论均有物理输入。单图未给 (1) 的整个法流、(4) 的侧界小量或 (11) 的覆盖。尤其过渡带上的积分在真图仅覆盖局部时不能直接由图的一阶平方界代替。
