# R05-C　物理 CMC 收缩与正标曲率费用

使用[首访与满竖返](R05-C-首访预算与满竖返.md)。本稿的 CMC 片是物理收缩端的一族真实片，不是只在弱图小盒里用边值问题造出的局部盘。无需 CMC 片本身在弱图中有预定倾角。

## 1　最大值版本

设真空中有光滑 CMC 收缩域，未来单位法 M，\(\tau=-\operatorname{div}M>0\) 向未来严格增加至无穷。所测弱图的整片尾部在此域中，且趋顶时 \(\tau\to\infty\)。法标号 y 选择在一初片上，沿 M 固定，真实坐标为
\[
                      g=-l^2 d\tau^2+h_\tau .
\]
初片有限体积。以下先设这些物理片闭且法流给出单射乘积。若为有边界的物理子域，只要法标号持续且关于 lapse 的比较在边界成立，最大值版本原样适用。写
\[
  \lambda=\log(\tau/\tau_0),\quad s=1/\tau,\quad N=\tau^2 l,\qquad
  \mathcal R=R(h_\tau)/\tau^2,\qquad
  dV_{h_\tau}=w(\tau,y)\,dy .
\]
令 \(r(\lambda)\ge0\) 是 \(\sup_y\mathcal R_+(\lambda,y)\) 的任一可测局部有界上界，记
\[
              A(L)=\int_0^L\frac{r(\lambda)}{1+r(\lambda)}\,d\lambda .
\]

**定理 1。** 若
\[
                         \int_0^\infty e^{-A(L)}\,dL=\infty,     \tag{1}
\]
则所测弱顶片几乎每一底标都有真实竖返。只需有负膨胀发散与上述 CMC 流，(1) 不要求所有分量趋向 Kasner，不要求 \(\sup |{\rm Ric}(h_\tau)|/\tau^2\) 小。特别适用于片标量曲率非正、\(r\) 可积、或晚时 \(r(\lambda)\le 1/\lambda\)。还允许后者加一个可积正误差。

证明。真空方程和约束给
\[
  (-\tau^{-2}\Delta_{h_\tau}+1+\mathcal R)N=1,\qquad
  1+\mathcal R=|k|_{h_\tau}^2/\tau^2\ge1/3,\qquad
                 \partial_\lambda w=-Nw .                       \tag{2}
\]
这里 k 取任一一致符号的二基形，平方无关符号。第一式来自平均曲率的法向变分，原 lapse 方程右侧为 \(\partial_\tau\tau=1\)。最大值原理给 \((1+r)^{-1}\le N\le3\)。有边界时第一项下界只需同时在侧界成立。于是
\[
               \frac{w}{N}\le \tau_0 w(0,y)\,s(1+r)e^{A}.
\]
换成 s 的实际 lapse 正是 N。所需的倒数积分为 \(\int e^{-A}/(1+r)\,d\lambda\)，与 (1) 同散敛，因为两者之差至多 \(\int e^{-A}A'\,d\lambda\le1\)。用首访稿 §3 即证。

**逆向。** 若此种物理 CMC 域的弱图上有正量非竖返，则 (1) 必收敛。因 A 非减，收敛蕴含 \(L e^{-A(L)}\to0\)，即 \(A(L)-\log L\to+\infty\)。例如不能靠任意满足 \(\int_0^L\sup\mathcal R_+\,d\lambda\le\log L+C\) 的稀疏高峰维持这种非竖返。

## 2　空间平均版本

以下取闭片，且 \(N\ge c>0\)，但不要求 N 在 1 附近，例如有固定 \(\sup\mathcal R_+\) 界即可。若沿一列 \(T\to\infty\) 有
\[
       \int_0^T \frac{1}{\tau}\int_{\Sigma_\tau}
                  R(h_\tau)_+\,dV_{h_\tau}\,d\lambda=o(T),       \tag{3}
\]
则同样有满竖返。更一般地，只要 \(N\ge c_T>0\) 在 \(0<\lambda<T\)，且 \(1+\) 上式左边为 \(o(T c_T)\) 即足够。

事实上 \(L_\tau=-\tau^{-2}\Delta+1+\mathcal R\) 有 \(L_\tau(1-N)=\mathcal R\)。Kato 正部及闭片分部给
\[
      \int (1-N)_+\,dV_{h_\tau}\le 3\int\mathcal R_+\,dV_{h_\tau}.
\]
而 \(\partial_\lambda(\tau w)=(1-N)\tau w\)。所以
\[
      \int\sup_{0<\lambda<T}\tau w\,dy
         \le \tau_0\operatorname{Vol}(\Sigma_{\tau_0})
                       +3\int_0^T\tau\int \mathcal R_+\,dV_{h_\tau}\,d\lambda.
\]
除以下界 \(c_T\)，得到首访稿 (4)。

即使无 lapse 下界，以下两条仍成立：
\[
  \int (N^{-1}-1)_+\,dV_{h_\tau}
                    \le \int\mathcal R_+\,dV_{h_\tau}.
\]
第一式将 (2) 除 N 在 \(N<1\) 分部，外法向导数非负。再将 (2) 在闭片积分得 \(\int N|k|^2=\tau^2\operatorname{Vol}\)；又除 N 全片积分有 \(\tau^{-2}\int|\nabla\log N|^2=\int(1+\mathcal R-N^{-1})\)。因此不依赖 N 下界的简明界为
\[
           \int N(|k|^2+|\nabla\log N|^2)\,dV_{h_\tau}
                       \le C\tau^2\int (1+\mathcal R_+)\,dV_{h_\tau}. \tag{4}
\]
这里仅有逐片的 \(N^{-1}\) 积分界，并未将其视为时间上确界的空间积分。没有 lapse 下界时 (3) 单独的满竖返结论仍须另证。

以上定理须存在相应物理收缩域。未从任一弱顶推出这种分叶。

## 3　非正标量曲率时的真实端部秩一式

下面设片闭，晚时 \(R(h_\tau)\le0\)。\(M\) 仍为单位未来法，取 \(k(A,B)=-g(\nabla_A M,B)\)，\(B=sk\)，所以
\[
       1\le N\le3,\qquad \operatorname{tr}B=1,\qquad |B|^2=1+\mathcal R\le1,
                  \qquad \partial_\lambda(\tau w)=(1-N)\tau w\le0 .     \tag{5}
\]
在真弱图 \(X=(t,x)\) 上，以 \(t=f_s(x)\) 记 CMC 等值片。令
\[
  T=\partial_t/\sqrt{-g_{tt}},\qquad
        \Lambda=-g(T,M),\quad v=T/\Lambda-M,\quad |v|^2=1-\Lambda^{-2},
             \qquad \rho\,dx=\tau\,dV_{h_\tau}.
\]
在 \(\rho\) 式中总按真片的 x 坐标拉回。标签与 x 之间允许任意多次相对运动。记 \(\nabla_x\) 为图底的三维欧氏梯度，在同一 x 对 \(\lambda\) 求导。

**定理 2。** 任一内盘有
\[
\begin{split}
  &\int^\infty\!\int \rho\,\big(1-B(v,v)\big)\,dx\,d\lambda<\infty,\\
  &\int^\infty\!\int \rho\left(
       \Lambda^{-2}+|B-v^\flat\otimes v^\flat|^2+
                   (N-1)+s^2|\nabla^{h_\tau}N|^2\right)dx\,d\lambda<\infty, \tag{6}\\
  &\int^\infty\!\int
       \left(|\partial_\lambda\sqrt\rho|^2+s^2|\nabla_x\sqrt\rho|^2\right)
                                                        dx\,d\lambda<\infty .
\end{split}
\]
特别若归一化片形和所有单位秩一投影保持固定正距离，则本弱图内盘的归一三体积关于 \(d\tau/\tau\) 可积。这不排除终量本身退零。

### 3.1　图底通量及其误差

采用[同步体积稿](R05-C-同步小体积与整顶无散.md)的 \(J_s,F_s,F\)，这些只读等值图的法，\(J_s=s\rho,\ M^i J_s=F_s^i,\ J_s\asymp\Lambda^{-1}\)。时钟现在有 lapse N，故
\[
        \partial_s(f-f_s)=N J_s/\sqrt{|\det g_X|}\le C,\qquad
           \int J_s\,dx\le Cs .                                 \tag{7}
\]
由定理 1 已有满竖返，因此 [R16-L 定理 11](../../OP56-025-GPT标准轮-20261227/R16-L.md) 取常数过去标记给 \(\operatorname{div}F=0\)。这里 F 采用未按图时归一的零法向量密度。对固定内支光滑 \(\phi\)，有
\[
                    \left|\int F_s\cdot\nabla\phi\,dx\right|
                                      \le C_\phi\sqrt{s}.         \tag{8}
\]
事实上写 \(F_s=A_s Df_s+b_s\)。由 \(0\le f-f_s\le Cs\) 和 \(g_X\) 的竖向一阶导数平方预算，\(\|A_s-A_0\|_2+\|b_s-b_0\|_2\le C\sqrt s\)。\(A_0\) 是 \(H^{1/2}\) 迹，且 \(\|f_s-f\|_{H^{1/2}}\le C\sqrt s\) 由零阶界和 Lipschitz 界插值。故 \(\int A_0(Df_s-Df)\cdot\nabla\phi\) 也至多为 \(C_\phi\sqrt s\)。

### 3.2　只付一份逆快度的片散度

对任意片正交架 \(e_i\)，直接微分 \(v=T/\Lambda-M\) 得
\[
        \operatorname{div}_{h_\tau}v
         =\tau-k(v,v)+\Lambda^{-1}
                      \sum_i g(\nabla_{e_i}T,e_i+v_i M).
\]
令 \(E=|\partial g_X|_X\)，则末项绝对值至多 \(CE/\Lambda\)。取 \(e_1\) 沿 v，余两向是共同屏。以 T 正定架度量，\(e_1\) 大小至多 \(2\Lambda\)，但 \(e_1+v_1M\) 正交于 T 且大小恰为 \(1/\Lambda\)。另两项中两因子都受控。这一缩小不能从一般 \(O(\Lambda E)\) 的估计推出。

在图内片上以 \(\phi(x)\) 测上式，因 \(T\) 是竖向，\(v^i=-M^i\) 对图底分量成立。故
\[
       \int \phi\,\rho (1-B(v,v))\,dx
           =\int F_s\cdot\nabla\phi\,dx+
                       O\left(\int |\phi|s\rho E/\Lambda\,dx\right). \tag{9}
\]
对非负帽积分到任意晚 \(\lambda\)，(8) 可积。由 (5)，\(1-B(v,v)\ge\Lambda^{-2}\)。余项按 Cauchy 可吸收一半左边，代价为 \(\int s^2 E^2\rho\,dx\,d\lambda\)，由 \(dV_g=N J_s\,ds\,dx\) 及 \(N\ge1\) 控制。这得 (6) 首式。又 \(|B-v^\flat\otimes v^\flat|^2\le2(1-B(v,v))\)。N 的常数差由 (5) 在真实标签上积分；其梯度用
\[
     s^2\int|\nabla^{h_\tau}\log N|^2\,dV_{h_\tau}
          =\int(1+\mathcal R-N^{-1})\,dV_{h_\tau}
          \le\int (N-1)\,dV_{h_\tau}
\]
即可。至此证得 (6) 第二行。

### 3.3　同一图底上的导数

有 \(J_s\Lambda=\sqrt{|\det g_X|}/\sqrt{-g_{tt}}\)。沿 x 竖线，\(dX/d\lambda=s N T/\Lambda\)，可由 \(\nabla s=M/N\) 验证。于是
\[
     |\partial_\lambda\log \rho|
       \le C\left(1-B(v,v)+(N-1)+s|\nabla^{h_\tau}N|+
                                                     sE/\Lambda\right). \tag{10}
\]
具体地，图竖速的联络项给 \(O(sE/\Lambda)\)，而
\(\nabla_M M=\nabla^{h_\tau}\log N\)，
\(g(\nabla_v M,v)=-k(v,v)\)，所以
\(\partial_\lambda\log\Lambda=N B(v,v)-s\,v(N)+O(sE/\Lambda)\)。

在任一图底单位方向沿片微分，提升向量 X 在 T 架和片架中均有界，且 \(|g(X,v)|=|g(X,T)|/\Lambda\le C/\Lambda\)。由 \(\Lambda\) 定义，
\[
              s|\nabla_x\log \rho|\le
              C\big(s E+|B-v^\flat\otimes v^\flat|+\Lambda^{-1}\big).
\]
两式平方后乘 \(\rho\) 用 (6) 前两行，得第三行。证毕。

**稍宽条件。** 若仍有 \(0<c\le N\le C\)、\(\sup|B|<\infty\)，并把 \(R\le0\) 换为
\(\int_0^\infty \tau\int\mathcal R_+\,dV_{h_\tau}\,d\lambda<\infty\)，
则定理 2 以首式的绝对值版本仍成立。由 §2 已有满竖返、\(\sup \tau\operatorname{Vol}<\infty\) 及 \(\int|N-1|\tau\,dV_{h_\tau}d\lambda<\infty\)，最后一项用正变差可积且归一体积非负。梯度式另加 \(\mathcal R_+\) 费用。将 (9) 左边的非负下界换成
\[
   1-B(v,v)+\mathcal R_+\ \ge\
      c'\big(\Lambda^{-2}+|B-v^\flat\otimes v^\flat|^2\big)
\]
即可，因 \(|B|^2=1+\mathcal R\) 及 \(|v|^2=1-\Lambda^{-2}\)。

## 4　物理纵向导数和实际端量

继续先取 (5)。在数据随 \(\lambda\) 的真实片 \(\Sigma_\tau\) 上还有
\[
     \int^\infty\!\int \rho\,s^2|\nabla^{h_\tau} v|^2 dx\,d\lambda
                <\infty,\qquad
     \int^\infty\!\int|\operatorname{div}_x F_s|\,dx\,d\lambda<\infty .
                                                                    \tag{11}
\]
由 §3.2 的同一计算，未取迹前
\[
  g(\nabla_{e_i} v,e_j)
       = k(e_i,e_j)- k(e_i,v)v_j+
                      \Lambda^{-1}g(\nabla_{e_i} T,e_j+v_j M).
\]
余项至多 \(CE\)，第一部分乘 s 后由
\(C(|B-v^\flat\otimes v^\flat|+\Lambda^{-2})\) 控制。式 (9) 则逐点给
\[
    \operatorname{div}F_s=-\rho (1-B(v,v))+O(sE\rho/\Lambda).
\]
故 (11) 成立。

记 \(U=F_s\cdot\nabla_x N/\rho=-s\,v(N)\)，在 \(v(N)\) 中用片切向量 v。真片的逆度量在 x 坐标等于 \(g_X^{ij}+M^iM^j\)，因而直接由 lapse 方程
\[
 \operatorname{div}_x\big(U F_s+s^2\rho\,g_X^{ij}\partial_j N\big)
                              =\rho((1+\mathcal R)N-1).           \tag{12}
\]
右端在 \(dx\,d\lambda\) 全尾绝对可积，因 \(1-|B|^2\le 2(1-B(v,v))\)。括号第二项也绝对可积，且除 s 后在权 \(1/\rho\) 中二次可积。时间方向则有
\[
     \partial_\lambda\rho=-\operatorname{div}(NF_s)+(1-N)\rho
                       =-\rho U+G,\qquad
          \int^\infty\!\int(\rho |U|^2+|G|)\,dx\,d\lambda<\infty . \tag{13}
\]
第一式用法流 \(-NM\) 对 s 作变分，或在 \((s,x)\) 坐标取散度。故 \(U\) 是尚未直接具有一次时间可积性的物理纵向量。(12) 没有用 \(\lambda\) 微分 lapse。

**推论 3。** 若归一物理片 \(\tau^2 h_\tau\) 另有统一的内禀 Ricci 下界，则
\[
                  \int^\infty\!\int|\partial_\lambda \rho|\,dx\,d\lambda
                                                           <\infty . \tag{14}
\]
因此本片归一体积在图底有逐点几乎处处、全参数强一次终量 \(\rho_*\)。几乎每个 \(\rho_*>0\) 的 x 上有
\[
\begin{split}
   \int^\infty \big[|B-v^\flat\otimes v^\flat|^2+
                  (N-1)+s|\nabla^{h_\tau}N|\big]d\lambda&<\infty,\\
                 \frac{f(x)-f_s(x)}{s^2}
                &\longrightarrow \frac{\rho_*(x)}{2\sqrt{|\det g_X(f(x),x)|}}.
\end{split}                                                        \tag{15}
\]
第二式也在 \(\rho_*=0\) 处几乎处处及整个内盘强一次成立。

证明。取 \(\bar h=\tau^2h_\tau\)。其热半群 \(P_t\) 在 Ricci 下界 \(-K\) 下有
\(\|\nabla P_t q\|_1\le C_K(1+t^{-1/2})\|q\|_1\)。
说明所用标准估计：对正初值用 Li–Yau 梯度估计
\(|\nabla\log P_t q|^2-2\partial_t\log P_t q\le C(t^{-1}+K)\)，
乘 \(P_t q\) 积分，导数项因热质量守恒为零，再取 Cauchy。正负部分和极限给一般 q。故
\(\|\nabla(1-\Delta_{\bar h})^{-1}q\|_1\le C_K\|q\|_1\)，常数不含片直径及注入半径。

取 \(q=-\mathcal R N\)，则 \((1-\Delta_{\bar h})(N-1)=q\)，且 q 非负，全片 \(\int q\,dV_{h_\tau}=\int(N-1)\,dV_{h_\tau}\)。归一体积 \(\tau dV_{h_\tau}\) 只是热半群体积的片上常倍，故 (5) 给
\[
         \int^\infty \tau\int_{\Sigma_\tau}
                         s|\nabla^{h_\tau}N|\,dV_{h_\tau}\,d\lambda<\infty.
\]
由 (13) 得 (14)。时间总变差给逐点极限和强一次极限。在 \(\rho_*>0\) 处 \(\rho\) 最终有逐线正下界，故 (6) 和上式给 (15) 第一式。又由 (7)
\[
       \frac{f-f_s}{s^2}
        =\int_0^\infty e^{-2v}
         \left.\frac{N\rho}{\sqrt{|\det g_X|}}\right|_{\lambda+v}\,dv .
\]
在正端量处用 \(\int(N-1)d\lambda<\infty\)，零端量处用 \(N\le3\)，得逐点式。(14) 使 \(\sup_\lambda\rho\) 有空间一次上界，故亦强一次。

同样，§3.3 末尾稍宽条件下若有此 Ricci 下界，q 的绝对值用 \(\int |\mathcal R|N\le\int|N-1|+2\int\mathcal R_+ N\) 控制，(14)–(15) 中取 \(|N-1|\) 后仍成立。
