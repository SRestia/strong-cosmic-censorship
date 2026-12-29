# R05-C　开 CMC 域的截断单调式

**本轮物理路线主稿。** 这条单调式消除了[侧界通量稿](R05-C-开CMC域的侧界通量与无散.md)定理 1 的整个通量条件，也排除了[初标流稿](R05-C-非竖返迫出实际初标快线流.md)定理 2 的非竖返前提。关键是用 lapse 方程的**有号**版本，把侧界项也写成时间导数和非正项。不需要控制侧界 lapse 的值、梯度、归一化 Ricci 下界、闭片或整个晚端延拓。

## 1　设置和恒等式

物理真空开域上有光滑单射法流乘积
\[
       g=-N^2ds^2+h_s,\quad M=-N^{-1}\partial_s,\quad
    \tau=-\operatorname{div}M=1/s,\qquad
           0<s\le s_0,\quad y\in Y,\qquad \lambda=\log(s_0/s).
\]
M 未来，每个 y 保持在 Y，Y 可有侧界，N 严格正。\(dy=dV_{h_{s_0}}\)，
\[
 \begin{gathered}
    k(X,Z)=-g(\nabla_X M,Z),\qquad B=sk^\sharp,\qquad
    q=1-|B|^2=-s^2 R(h_s),\qquad \bar h=s^{-2}h_s,\\
    \bar w\,dy=s^{-1}dV_{h_s},\qquad H=\log\bar w,\qquad
    \mathcal U=\text{物理法流的初标微分},\qquad
       \mathcal A=(\det\mathcal U)\mathcal U^{-t},\quad C=\mathcal A^t\mathcal A .
 \end{gathered}
\]
沿法流作投影平行正交架，初始片按自身度量识别余向量与向量，撇号为固定 y 的 \(\partial_\lambda\)。由真空 CMC 变分及二阶外幂的微分，
\[
 \begin{split}
     H'&=1-N,\qquad (-\Delta_{\bar h}+1-q)N=1,\\
     \mathcal U'&=-NB\mathcal U,\qquad
          C'=-2N\mathcal A^t(I-B)\mathcal A,\\
      \bar w'&=\operatorname{div}_{dy}\left(\bar w^{-1} C\,d H'\right)
                                                         -Nq\bar w . \tag{1}
 \end{split}
\]
末式来自 \((1-\Delta_{\bar h})H'=-Nq\) 及 \(\bar w^2\bar h^{-1}=C\)，因为 \(\det\mathcal U=s\bar w\)；\(\bar w\,dy\) 只差常倍即归一片体积。

任取**固定初片** \(\chi\in C_c^\infty(Y)\)，不要求整片完备或紧。置
\[
        P=\chi\,dH+2d\chi,\qquad
          E_\chi=\int_Y \left[\chi^2\bar w^2+P^t C P\right]dy .
\]
则有精确恒等式
\[
 \boxed{\quad
       \tfrac12 E_\chi'
        =-\int_Y N\left[q\chi^2\bar w^2+
                       \langle (I-B)\mathcal A P,\mathcal A P\rangle\right]dy .
       \quad}                                                       \tag{2}
\]
证明。以 \(\chi^2\bar w\) 乘 (1) 末式，散度分部只给
\(-\int\chi(\chi dH+2d\chi)^t C\,dH'=-\int P^t C P'\)。
其余用 \(C'\) 即证。分部始终在固定紧支内，时间先取任意有限段。

## 2　不设边界条件的满竖返

假设 \(R(h_s)\le0\)，则 \(q\ge0,\ I-B\ge0\)，故 \(E_\chi\) 单调非增。特别对任一 \(K\Subset Y\)，取 \(\chi=1\) 在 K 附近，
\[
        \sup_\lambda\int_K\big(\bar w^2+|\mathcal A\,dH|^2\big)dy
                    +\int_0^\infty\!\int_K Nq\bar w^2dy\,d\lambda<\infty .
                                                                    \tag{3}
\]
初始量仅为 \(\int[\chi^2/s_0^2+4|d\chi|^2]dy\)。又 \(\bar w'\le\bar w\)，故
\[
          \int_K\sup_{0\le\lambda\le L}\bar w^2\,dy\le C_K(1+L),
       \qquad
          \int_K\sup_{0\le\lambda\le L}\bar w\,dy\le C_K\sqrt{1+L}. \tag{4}
\]
直接用 \(\bar w^2(\lambda)\le\bar w^2(0)+2\int_0^L\bar w^2d\lambda\)，再取 Cauchy。

**定理 1。** 若一个真实弱出口的内底盘稍宽真尾处在此法流域内，趋顶时 \(s\to0\) 在内底盘一致，且全尾所涉物理标号在同一 \(K\Subset Y\) 内，若 \(N\ge c>0\) 在**图所涉点**上成立，则该盘几乎每根固定竖线都有真实竖返，可沿同一物理法流线多次出盒再回。同一条段的起终点趋向所给顶，末点固定在原竖线上。这里法流线标号可依段变化。

证明。[首访稿](R05-C-首访预算与满竖返.md) (4) 中的 \(e^\lambda w/N\) 在实际访问点至多为 \(C\bar w\)，故 (4) 已是所需次线性上界。证毕。

同样可把共同正下界换成 \(\inf_{\rm 图,\ L/2<\lambda<L}N\gg L^{-1/2}\) 沿任一列，符号 \(\gg\) 在此指比值趋无穷。本定理不需 N 上界或 \(g\) 导数预算。合旧 R16-L 定理 11 即得所有真实过去标记的加权无散式，特别顶通量 F 无散。还可接 [002 的实际闭带](../002/R04-满返弱盒上的实际闭带.md)。

## 3　允许正标量曲率的临界累积

保持 (1)、(2)，不再假设 \(q\ge0\)。在固定 \(\operatorname{supp}\chi\) 上令
\[
        r(\lambda)=\sup N q_-,\qquad A(L)=\int_0^L r(\lambda)d\lambda,\qquad
             q_-=\max(0,-q).
\]
因 \(\lambda_{\max}(B)-1\le q_-/2\)，(2) 给 \(E_\chi'\le2r E_\chi\)。故 \(\widetilde w=e^{-A}\bar w\) 在 K 上有一致二次界，且 \(\widetilde w'\le\widetilde w\)。若图所涉点 \(N\ge c>0\)，
\[
                      \int^\infty e^{-2A(L)}dL=\infty             \tag{5}
\]
仍给满竖返。特别 \(A(L)\le\frac12\log(1+L)+C\) 足够。

证明。对任意晚区间 \([a,b]\) 以 \(e^{-2A}d\lambda\) 归一作测量。令 \(Z=e^{-2A}\bar w\)，则 \(Z'\le Z,\ \int_K Z^2\le C e^{-2A}\)。故
\[
        \int_K\sup_{a<\lambda<b} Z\,dy
                \le C_K\left(1+\int_a^b e^{-2A}d\lambda\right)^{1/2}.
\]
右边除以归一常数 \(\int_a^b e^{-2A}d\lambda\) 趋零，正是首访稿 (1)。证毕。

## 4　附带的逆 lapse 均值

在 \(q\ge0\) 下还精确有
\[
   \int \frac{\chi^2\bar w^2}{N}dy+
    \int\left|\mathcal A\left(\chi d\log N-\tfrac12 P\right)\right|^2dy
       =\int(1-q)\chi^2\bar w^2dy+\tfrac14\int|\mathcal A P|^2dy
       \le E_\chi(0).                                             \tag{6}
\]
以 \(\chi^2\bar w/N\) 测 lapse 方程，片体积取 \(\bar w\,dy\) 并配平方即得。这里 N 仅需严格正。这是逐片积分，尚未给出时间上确界，不能据此直接删去定理 1 的图中 lapse 条件。

## 5　不用 lapse 下界的逆向判据

现在只取 \(q\ge0\)，不预设 N 的任何上下界。若有正量非竖返，则存在一个固定正底量可测集 D 和一个有限起点 \(j_0\)，使
\[
  n_j=\int_j^{j+1}\!\int_D N\,dx\,d\lambda,\qquad
       \sum_{j\ge j_0} n_j^2<\infty,\qquad
  \lim_{L\to\infty}\frac1{L^{3/2}}\int_{j_0}^L\!\int_D
                      N|\nabla_{\bar h}\log N|^2dx\,d\lambda=+\infty .
                                                                    \tag{7}
\]
因此若图中有统一归一化对数梯度界，或者上式的梯度积分在稍宽全盘沿一列为 \(O(L^{3/2})\)，都有满竖返。只用第一式也已允许图中 \(N\ge c/\sqrt{\lambda\log\lambda}\) 的临界下界，或任意下界在各单位窗积分的平方和发散。

证明。用首访稿 §3 的逆向构造，在一固定小盘中取正量 D，使 D 上所有足够晚的竖点都在各自法流线的头次指定访问内。对非负有限列 \(a_j\)，将首访估计 (2) 左边的逐点权改为 \(a_j N(\lambda,x)d\lambda\)，右边换到真实标号时 N 抵消，于是
\[
    \sum_j a_j n_j
      \le C\int_K\sup_j\left(a_j\sup_{j\le\lambda\le j+1}\bar w\right)dy
      \le C'\left(\sum_j a_j^2\right)^{1/2}.
\]
最后一步由 (3) 和 \(\bar w'\le\bar w\) 给每个单位窗上确界在 K 上的统一二次界。取 \(a_j=n_j\) 截短即得平方和。因此 \(\int_{j_0}^L\int_D N=o(\sqrt L)\)，先去固定首段再用 Cauchy。

沿图中固定 x 用[有限法流稿](R05-C-有限法流域的体积归一和正频访问.md) (5) 的未归一版，
\[
       \partial_\lambda\log\Lambda
                  =N B(v,v)-s v(N)+e,\qquad
                          \int |e|dx\,d\lambda<\infty .
\]
由图中真实片 \(\int_D\Lambda^{-1}dx\le C s\int_K\bar w\,dy\le Cs\)，Jensen 给 \(\int_D\log\Lambda(L)\,dx\ge |D|L-C_D\)。而 \(B(v,v)\le1\)，故 \(\int_{j_0}^L\int_D |s v(N)|\ge c_D L\) 对所有晚 L 成立。用 \(|s v(N)|\le N|\nabla_{\bar h}\log N|\) 和加权 Cauchy 即得 (7) 末式。此梯度结论用真实弱图一阶平方积分，单纯的平方和不用。

## 6　同一盒的定量多次回返

在定理 1 的条件下，设 \(L_j=2^j\)，取 \(\alpha,\beta>0,\ 3\alpha+\beta<1/2\)。则几乎每个内底标 x，在所有充分晚的窗 \([L_j/2,L_j]\) 中，除去相对长度趋零的一批时刻，当前 x 竖点所属物理法流线在同一窗较早时已至少有 \(\lfloor L_j^\beta\rfloor\) 次不同访问，在底上距 x 不超过 \(C L_j^{-\alpha}\)。不同访问中间要离开同一固定工作盒。这里的次数计算按法流的实际不同访问，不按提升的副本。

证明。对 \(L=L_j\) 以 \(O(L^{3\alpha})\) 个半径 \(L^{-\alpha}\) 的小盘覆盖固定内底盘。每盘在同一固定工作盒上使用首访稿 (2)，只数 \(\lambda\in[L/2,L]\) 内经过该盘的头 \(\lfloor L^\beta\rfloor\) 次访问。由 (4) 和 N 下界，把该窗以 \(d\lambda\) 归一后，每盘坏集的时间平均底量至多 \(C L^{\beta-1/2}\)，常数不依小盘半径。求和得 \(C L^{3\alpha+\beta-1/2}\)，在 j 上可和。Fubini 即给逐 x 结论。再结合 \(s\to0\) 时弱图等值片一致趋顶，即是向同一顶点收缩的实际回返。

**适用界限。** 该单调式只需光滑真空物理 CMC 流。一般弱出口未必有此流、标号紧包含或所需 lapse 控制，因此仍不是原题的全称结论。无边紧类空三片不能嵌于非紧 AF Cauchy 发展的事实不阻碍本稿，因为所有测试只在固定开初标域内。
