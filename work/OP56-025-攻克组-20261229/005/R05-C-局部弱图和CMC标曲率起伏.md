# R05-C　局部弱图和 CMC 标曲率起伏

接[物理 CMC 稿](R05-C-物理CMC收缩与正标曲率费用.md)的 (5)。本篇只要**一张局部真弱图**。保留晚时闭真空 CMC 收缩片、片标量曲率非正，以及弱图的整片真尾处在该收缩域、趋图顶时 \(s=1/\tau\to0\)。不设整个物理晚端有同一弱延拓，不用[固定快线稿](R05-C-闭CMC端的固定快线.md)的整体轴要求。得到归一体积退零必须支付的空间起伏，并给不退零时带正访问频率的一批实际物理标号。后者的快方向暂只沿访问确定。

## 1　精确的竖线必要条件

用 \(\lambda=\log(\tau/\tau_0),\ \bar h=\tau^2 h_\tau\)，将片量写为
\[
 \begin{gathered}
    q=-R(h_\tau)/\tau^2=1-|B|^2,\qquad 0\le q\le 2/3,\qquad
            (-\Delta_{\bar h}+1-q)N=1,\quad 1\le N\le3,\\
    d\bar\mu=\tau dV_{h_\tau}=\bar w(\lambda,y)dy,\qquad
    W=\int d\bar\mu,\qquad
    c(\lambda)=\frac{\int(N-1)d\bar\mu}{W}
                 =\frac{\int N q\,d\bar\mu}{W},\\
    C(L)=\int_0^L c(\lambda)d\lambda=\log\frac{W(0)}{W(L)}.
 \end{gathered}                                                    \tag{1}
\]
这里 y 是实际初片法流固定标号，\(\bar w'=(1-N)\bar w\)。在弱图 \(t=f_s(x)\) 处沿固定 x 读取 \(d\bar\mu=\rho\,dx,\ v=T/\Lambda-M,\ \Lambda=-g(T,M)\)，其中 T 是真图单位竖轴、M 是片未来法。置 \(D=1-B(v,v)\ge q/2,\ U=-s v(N)\)，有 \(|U|\le|\nabla_{\bar h}N|_{\bar h}\)。

**引理 1。** 任一内底小盘 A 有只依所取真图、起始截口的常数 \(K_A\)，使
\[
   C(L)\le K_A+\int_0^L\fint_A [N-1-ND+U]\,dx\,d\lambda.          \tag{2}
\]
可取 A 为较大内盘上的任一固定正测子集，常数相应改变。特别得到全片纯物理必要条件
\[
 C(L)\le K_A+\int_0^L
       \sup_{\Sigma_\tau}\left[N-1-\tfrac12 Nq+
                                      |\nabla_{\bar h}N|_{\bar h}\right]d\lambda.
                                                                     \tag{3}
\]
时间原点选在图截已完整之后，无关紧要。

证明。物理稿 §3.3 的微分给
\[
        \partial_\lambda\log(s\Lambda)
                   =N-1-ND+U+e,\qquad |e|\le C s E/\Lambda,
                    \quad E=|\partial g_X|_X .                   \tag{4}
\]
事实上 \(dx/d\lambda=0\) 的竖线切向为 \(sNT/\Lambda\)。在图底面积乘时间上，\(\int |e|dx\,d\lambda<\infty\) 由沿这根竖线换元、图上一阶平方可积得出。又
\[
             (s\Lambda)\rho=\frac{\sqrt{|\det g_X|}}{\sqrt{-g_{tt}}}
                         \asymp1,\qquad \int_A\rho\,dx\le W .
\]
故 \(\fint_A\log(s\Lambda)dx\ge-\log W+\log |A|-K\)，用 (4) 即得 (2)。这只在当前真片上换一次元，A 上物理标号允许反复更换。证毕。

## 2　起伏小的片族不能完全退零

记 \(\delta(\lambda)=\sup q-\inf q\)，\(b(\lambda)=\sup|\nabla_{\bar h}N|_{\bar h}\)，以上上下确界均在全物理片。由最大值原理，
\[
   \frac1{1-\inf q}\le N\le\frac1{1-\sup q},
                \qquad\operatorname{osc}N\le9\delta .
\]
由于 \(N-1\) 和 \(Nq\) 的片平均都为 c，且 \(\operatorname{osc}(Nq)\le9\delta\)，(3) 给
\[
                  \tfrac12 C(L)\le K_A+\int_0^L(14\delta+b)d\lambda.
                                                                     \tag{5}
\]
第一项 14 可改进，这里只用有限常数。

**定理 2。** 若沿某一列 \(L\to\infty\)，有固定 \(\epsilon>0,K<\infty\) 使
\[
           \int_0^L(14\delta+b)d\lambda
                             \le K+(1/2-\epsilon)C(L),          \tag{6}
\]
则 \(W(\infty)>0\) 且
\[
            \int_0^\infty \sup_{\Sigma_\tau}
                            \big(q+N-1+|\nabla_{\bar h}N|\big)d\lambda<\infty.
                                                                     \tag{7}
\]
特别当归一标量曲率在每片上空间常数时，无需其它曲率界，结论成立。

若 \(\operatorname{Ric}(\bar h)\ge-K_0\bar h\)，可把左边的 \(14\delta+b\) 全部换成 \(K_1(K_0)\delta\)，其中 \(K_1\) 是只依下界和维数的有限常数。因此只要 \(\int\delta<\infty\)，或 \(\delta\le\epsilon_0(K_0)\sup q\) 在尾部成立且 \(\epsilon_0\) 足够小，都得到 (7)。反过来，在此 Ricci 下界、且 \(\int\sup q=\infty\) 时，弱出口要求
\[
                   \int_0^L\delta\,d\lambda
                         \ge c_{K_0}\int_0^L\sup q\,d\lambda-K_A'
                                                                     \tag{8}
\]
在所有晚截口成立。

证明。由 (5)、(6) 及非负性即得 \(C(\infty)<\infty,\ \int(\delta+b)<\infty\)。而 \(\sup q\le c+\delta,\ \sup(N-1)\le c+9\delta\)，故得 (7)。各片空间常数时 N 也空间常数，由 (5) 即可。

在 Ricci 下界下有 \(b\le C_{K_0}\operatorname{osc}(Nq)\)。确实
\((1-\Delta_{\bar h})(N-1)=Nq\)，用热半群积分表示，将右边减去一个常数不改梯度。标准 Bochner 热梯度界
\(\|\nabla P_t f\|_\infty\le C_{K_0}(1+t^{-1/2})\|f\|_\infty\)
即可。简证是用 Bochner 公式得到
\(|\nabla P_t f|^2\le e^{2K_0 r}P_r|\nabla P_{t-r} f|^2\)，再对 \(0<r<\min(t,1)\) 积分，用 \(\partial_r P_r(P_{t-r} f)^2=2P_r|\nabla P_{t-r} f|^2\)。最后 \(\operatorname{osc}(Nq)\le9\delta\)。由 (5) 及 \(\sup q\le c+\delta\) 即得 (8) 和所列特例。证毕。

## 3　竖线上的非零极限，固定物理标签上的正频率

在 (7) 下，几乎每个竖线有
\[
 \begin{split}
            0<\rho_*(x)=\lim_{\lambda\to\infty}\rho(\lambda,x)&<\infty,\\
  \int_0^\infty \left[D+|B-v^\flat\otimes v^\flat|^2+
                                             \Lambda^{-2}\right]d\lambda&<\infty,\\
                   \lim_{s\downarrow0}\frac{f(x)-f_s(x)}{s^2}
                 &=\frac{\rho_*(x)}{2\sqrt{|\det g_X(f(x),x)|}} . \tag{9}
 \end{split}
\]
首末式均局部强一次。不需 Ricci 下界。

证明。(4) 中除 \(-ND\) 外各项绝对可积，故 \(s\Lambda\) 有有限非负极限。若极限在一批正量竖线上为零，则 \(\rho\) 在其上趋无穷，与 \(\int\rho\,dx\le W(0)\) 及 Fatou 矛盾。于是 (4) 给 D 的逐线可积性。其余平方量同物理稿 (6)。物理稿 (13) 的 \(\rho U\) 绝对可积，因为 \(|U|\le b\)，故 \(\partial_\lambda\rho\) 绝对可积，\(\sup_\lambda\rho\) 局部一次可积。末式用物理稿 (15) 的积分表达和 (7) 即证。

现在取任一固定内底盘 A，令 \(I_A(y)\) 为固定法标号 y 落在该图 A 上的真实时刻集，按 \(\lambda\) 测。记 \(\mathcal P\) 是该片切空间所有单位秩一正交投影的集合。则有**正初片测度的一批固定 y** 满足
\[
   \limsup_{L\to\infty}\frac{|I_A(y)\cap[0,L]|}{L}>0,\qquad
         \int_{I_A(y)}\operatorname{dist}(B,\mathcal P)^2d\lambda<\infty .
                                                                     \tag{10}
\]
特别任意固定小的秩一邻域对这些 y 都有正上访问频率。若几乎每个固定 y 的形算子谱有极限，则在正初片测度的标签上其极限必须为 \((1,0,0)\)，按大小排序。若几乎每个 y 分别都有某个秩一邻域的停留时间占比趋零，本域不存在此弱图。

事实上由 (7)，\(\bar w(\lambda,y)\) 对初片体积有一致正的双向界。由 (9) 在所有充分晚片都有
\[
         \int\mathbf1_{\{\lambda\in I_A(y)\}}\bar w(\lambda,y)dy
                               =\int_A\rho\,dx\ge c_A>0.
\]
时间平均用反向 Fatou 给第一项的正测标号。第二项由物理稿 (6) 及 \(D\ge\Lambda^{-2}\) 换回固定标签，用 Fubini 即得。最后用 Chebyshev，谱结论用连续性。若同时有[固定快线稿](R05-C-闭CMC端的固定快线.md)的整体轴，则 (7) 已给每个标签 \(\bar w_*>0\)，该稿定理 1 提供几乎每个固定 y 的实际快线。

**限度。** (2)、(5) 无需 (6)。从局部弱图推出正终量及 (10) 用了起伏条件或 (7)，未从一般真空弱出口证明该起伏界。闭片在 AF 问题中是额外物理模型，不能由单图自动补上。第一节及 (5) 在有完整法乘积、有限初体积、同样 lapse 比较且 \(\int(N-1)d\bar\mu=\int Nq\,d\bar\mu\) 的物理子域也适用，末一恒等式例如可由零法通量边界得到。
