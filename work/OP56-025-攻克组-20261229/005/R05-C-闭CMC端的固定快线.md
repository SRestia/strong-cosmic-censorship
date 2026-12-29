# R05-C　闭 CMC 端的固定快线

接[物理 CMC 稿](R05-C-物理CMC收缩与正标曲率费用.md)。在其 (5) 下，归一物理三体积单调。以下辨认不退化部分的两面积和最快收缩的**固定初标方向**。结论逐物理标签，不假设方向场光滑、齐次或有幂展开。哪一部分必有这种标号，另给逆快度矩判据。

## 1　覆盖条件及能量

仍是四维真空闭物理片、\(\tau=-\operatorname{div}M>0\) 的整个 CMC 收缩端。取足够晚的初片后，假设其上所有片的三维标量曲率非正。\(s=1/\tau,\ \lambda=\log(\tau/\tau_0)\)，lapse 对 s 为 N。令 B 为 \(s k\) 升一指标后的对称算子，\(k(P,Q)=-g(\nabla_P M,Q)\)，以及
\[
      1\le N\le3,\quad \operatorname{tr}B=1,\quad |B|^2\le1,
      \qquad
      d\bar\mu_\lambda=\tau dV_{h_\tau}
                        =\bar w(\lambda,y)dy,\quad
                   \partial_\lambda \bar w=(1-N)\bar w .         \tag{1}
\]
y 是固定初片法流标号，dy 取其初始 Riemann 体积。

本稿再假定**整个晚端**有一根光滑未来单位类时轴 T 满足
\[
                     \int E^2\,dV_g<\infty,\qquad
                      E=|\nabla T|_{g+2T^\flat\otimes T^\flat}.   \tag{2}
\]
若整个尾部被同一延拓的有限个相对紧弱图覆盖，且闭包相对紧于该延拓中，此条件自动成立。取辅助光滑未来类时轴再按真实 g 归一，或先按一致时向作有限个局部类时向量的凸组合。局部一阶界与原题真图界相同。单独一块局部弱出口没有保证 (2)。

定义
\[
         \Lambda=-g(T,M),\quad v=T/\Lambda-M,\quad
         D=1-B(v,v),\qquad W(\lambda)=\int d\bar\mu_\lambda .
\]
令 \(\mathcal E(\lambda)=s^2\int E^2 d\bar\mu_\lambda\)。由 (1)、(2)，\(\int^\infty\mathcal E\,d\lambda<\infty\)。有
\[
\begin{split}
     0\le -W' &\le 6\int D\,d\bar\mu_\lambda
          \le C\sqrt{\mathcal E(\lambda)}
                  \left(\int \Lambda^{-2}\,d\bar\mu_\lambda\right)^{1/2},
                                                        \tag{3}\\
     \int^\infty\!\int
       \big[D+\Lambda^{-2}+|B-v\otimes v^\flat|^2+
                 (N-1)+s^2|\nabla^h N|^2+|\mathcal D_\lambda v|^2\big]
                                      d\bar\mu_\lambda\,d\lambda&<\infty .
                                                        \tag{4}
\end{split}
\]
这里 \(\mathcal D_\lambda\) 是沿法流对空间向量先协变微分再取其 M 正交投影，\(\partial_\lambda=sNM\)。

证明。由前稿的片散度式，
\[
             \operatorname{div}_h v=D/s+O(E/\Lambda).
\]
在整个闭片上无边界，故得 (3) 的末项界。又 \(D\ge\Lambda^{-2}\)，
\(1-|B|^2\le2D\)，而 lapse 方程给
\(-W'=\int (N-1)d\bar\mu=\int N(1-|B|^2)d\bar\mu\)。
于是 \(\int D\le C\mathcal E\)，其余至 \(\nabla^h N\) 项同前稿定理 2。最后对任一片正交架 \(e_i\) 直接微分有
\[
 g(\nabla_M v,e_i)=
  \Lambda^{-1}g(\nabla_M T,e_i+v_i M)
          -g(\nabla_M M,e_i)+v_i g(\nabla_M M,v).
\]
相对 T 的正定范数中，\(|M|\le C\Lambda\)，\(|e_i+v_iM|\le1\)；\(\nabla_M M=\nabla^h\log N\)。即得 (4)。

## 2　不退化物理标号上的单一快线

记 \(\bar w_*=\lim_\lambda\bar w\)。对 y 的初始切向量，记 U 为沿法流的标号微分，初片固定正交架，晚片用 \(\mathcal D_\lambda\) 平行正交架读取。则
\[
         U'=-N B U,\qquad
           {\cal A}=\operatorname{cof}U=(\det U)U^{-t},\qquad
                   {\cal A}'=-N(I-B){\cal A}.                   \tag{5}
\]
三维中余子式阵以 Hodge 星读的就是二阶外幂。第一式由标签列与 \(sNM\) 对易，取其导数的空间投影。由 \(I-B\ge0\)，\({\cal A}^t{\cal A}\) 在初始空间上单调非增。

**定理 1。** 对几乎每个满足 \(\bar w_*(y)>0\) 的 y，有一条唯一的固定初始直线 \(E_y\)，使

* \(\lim{\cal A}^t{\cal A}\) 非零且秩一，其像正是 \(E_y\)。也就是说，含快线的初始二平面真面积趋零，其余固定初始二平面的真面积有严格正极限。
* 任一 \(0\ne \xi\in E_y\) 有 \(\lim |U\xi|/s\in(0,\infty)\)。在晚片 \(\widehat v=v/|v|\) 与 \(U\xi/|U\xi|\) 的夹角趋零或趋 \(\pi\)。
* 另两个奇异长度是 \(\exp(o(\lambda))\)，最小奇异长度与 s 之比趋有限严格正。任何不在 \(E_y\) 内的固定向量均有 \(\lambda^{-1}\log |U\xi|\to0\)。

**证明。** 由 \(\bar w_\lambda\ge\bar w_*\) 和 (4)，在几乎所有这样的固定 y 上，各项关于 \(\lambda\) 可积。尤其 \(|v|\to1\)，因为 \(1-|v|^2\) 可积而 v 的一阶导二次可积，故有统一连续模。令 \(e=v/|v|\)，只在晚尾使用。则
\[
 \int^\infty (N-1)+[1-B(e,e)]+|B-e\otimes e|^2+|e'|^2\,d\lambda<\infty .
                                                                    \tag{6}
\]
上式积分作用于四项之和。第二项由 \(D\) 及 \(1-|v|^2\) 控制。

在平行三架中把首向转到 e，余两向可取球面沿 e 平行，转动系数二次可积。对任一 \(U\xi\) 的新架分量乘 \(e^\lambda\)，记作 \((X,Z)\)（一纵、二横），则由 (5)、(6)
\[
          X'=aX+bZ,\qquad Z'=(I+H)Z+cX,\qquad
                  a\in L^1,\quad b,c,H\in L^2 .                \tag{7}
\]
在充分晚起点 L，解以下末条件问题：\(X(L)=1\)，Z 用未来消去增长解。具体设 \(P(\lambda,\sigma)\) 为 \(Z'=(I+H)Z\) 的反向基本解，\(\sigma\ge\lambda\ge L\) 时
\(\|P(\lambda,\sigma)\|\le C e^{-(\sigma-\lambda)/2}\)，
由对数范数和 Cauchy 即得。取
\[
         Z(\lambda)=-\int_\lambda^\infty P(\lambda,\sigma)c(\sigma)
                                                  X(\sigma)d\sigma .
\]
则 \(\|Z\|_\infty+\|Z\|_2\le C\|c\|_2\|X\|_\infty\)，且 \(Z\to0\)。代入 \(X=1+\int_L^\lambda(aX+bZ)\)，在有界连续函数空间为压缩，因为 \(L^1\) 及 \(L^2\) 尾都可任意小。于是 X 有极限且在 \((1/2,3/2)\) 内。这给一个固定非零初始向量 \(\xi\) 有定理所述快行为。

设奇异长度 \(\sigma_1\le\sigma_2\le\sigma_3\)。由 (6) 有 \(\det U\sim c_y s\)，\(\sigma_3\le \exp(o(\lambda))\)，后一项用 \(-\lambda_{\min}(B)\le|B-e\otimes e|\) 和 Cauchy。又 \(\sigma_1\le C_y s\)，故 \(\sigma_2\sigma_3\ge c'_y>0\)。而该积由 (5) 非增。遂 \(\sigma_1/s\) 有严格正极限，\(\log\sigma_{2,3}=o(\lambda)\)，另两个二阶奇异长度趋零。每个包含 \(\xi\) 的固定二面面积至多 \(C s\sigma_3\to0\)，故极限余子式平方阵的像恰为 \(\mathbb R\xi\)。每个与 \(\xi\) 独立的向量，取一张通过它而不含 \(\xi\) 的初始二面，用面积正下界和最大奇异长度得其长度指数为零。证毕。

这里的快线是**固定的标号切向量方向**，没有先取时间依赖的快本征向量再无根据地传到初片。所得线场至多先有可测性，并未据此得到 Killing 场。

## 3　非零标号量的一个判据

**推论 2。** 若 (1)、(2) 外另有
\[
             \int \Lambda^{-2}\,d\bar\mu_\lambda
                                      \le C s^2 W(\lambda),       \tag{8}
\]
则 \(W(\infty)>0\)。特别 \(\Lambda\ge c/s\) 一致即足够。若归一体积完全退零，令
\[
                   b(\lambda)^2=
                   \frac{\int\Lambda^{-2}d\bar\mu_\lambda}
                                       {s^2 W(\lambda)}.
\]
则每个足够晚的 L 都有
\[
       \int_L^\infty e^{-2(\lambda-L)}b(\lambda)^2\,d\lambda
                         \ \ge\ \frac{c}{\int_L^\infty\mathcal E\,d\lambda}.
                                                                    \tag{9}
\]
证明。由 \(N\le3\)，\(W(L)\ge c s(L)^2\)。若 \(W(\infty)=0\)，把 (3) 除以 \(\sqrt W\) 并积分，得
\[
       c s(L)\le\sqrt{W(L)}
               \le C\int_L^\infty s(\lambda)b(\lambda)
                                              \sqrt{\mathcal E(\lambda)}\,d\lambda .
\]
Cauchy 即得 (9)，物理能量尾趋零，故 (8) 不可能。由单调收敛的有界初值，\(W(\infty)=\int\bar w_*\,dy\)。于是 (8) 时定理 1 给出正测度的真实标号。

尚未去掉 (8)。这是一项逆快度二次矩要求，不能把弱图截面的三体积 \(O(s)\) 直接认作它。

## 4　四次临界，以及平均收缩率

**推论 3。** 不用 (8)，若 (2) 的轴还满足
\[
             \int E^4\,dV_g<\infty ,
\]
则 \(W(\infty)>0\)。更一般地，若对某个 \(p>2\) 有 \(\int E^p\,dV_g<\infty\)，并且沿某一列时刻 \(L\to\infty\) 有
\[
                    W(L)\ge c\,s(L)^{p-2},                       \tag{10}
\]
结论仍成立。因此 \(N\le C_0\) 时可取 \(p\ge C_0+1,\ p>2\)。若 \(\sup|\mathcal R|\to0\)，则每个 \(p>2\) 都够。

证明。记 \(\mathcal E_p=s^2\int E^p\,d\bar\mu_\lambda\)。由闭片散度比较和 Hölder，
\[
        -W' \le C s\int E\,d\bar\mu_\lambda
                  \le C s^{1-2/p}\mathcal E_p^{1/p} W^{1-1/p}.
\]
若 \(W(\infty)=0\)，积分 \(-\partial_\lambda W^{1/p}\) 并用 Hölder，得
\[
       W(L)\le C_p s(L)^{p-2} \int_L^\infty \mathcal E_p(\lambda)d\lambda ,
\]
与 (10) 矛盾。四次由 \(N\le3\)，最后一句用 (1) 及由 lapse 方程最大值原理给出的 \(N\to1\) 一致。实际只需满足
\[
          \liminf_{L\to\infty}\left\{
           \int_0^L\frac{\int(N-1)d\bar\mu_\lambda}{W(\lambda)}
                              \,d\lambda-(p-2)L\right\}<\infty ,
\]
这是 (10) 的等价写法。特别无需在所有片取同一个严格的上界余量。

四次判据亦适用于[上轮外微分稿](R04-C-外微分与连续换图.md)所得连续 \(W^{1,4}\) 图覆盖整个紧尾、且各图与同一光滑延拓的过渡在闭覆盖上的导数可控的情形。这一额外整体性不能由单一局部图代替。
