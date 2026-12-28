# 第二轮 A 席　可以用单一方向的加速膨胀隔离外区吗

2026-12-27 UTC。按 [Dafermos–Luk §1.4.1 猜想 3](https://arxiv.org/pdf/1710.01722#page=21) 及本题约定。完整光滑渐近平坦真空约束空间 \(X\) 用全阶小 \(o\) 权重 \(\sigma,1+\sigma\)，\(1/2<\sigma<1\)。一个时向出现连续非退化、联络局部平方可积的延拓便是例外，反驳泛型性须有非贫乏的例外集。以下只讨论构造机制。

## 1　动机与判别量

设想在一个大尺度演化的紧宇宙中放置黑洞，把通往渐近平坦端的颈的一个方向扩张得很快，让外部的多项式尾波来不及到达内区。与[第一轮 A 席](R1-A.md)末节不同，此处完全允许长方向与横截面具有不同的增长率。一个可直接检验的隔离条件是，沿颈的剩余坐标旅行距离趋零。下文排除这条路的一大类无对称情形。

设时空中有一个光滑真空区，坐标 \((t,x,y)\in [1,\infty)\times I\times S\)，其中 \(I\) 是非退化紧区间，\(S\) 是无边界闭曲面。取同步时间和沿切片法向输运的空间标号，写成
\[
 g=-dt^2+A^2dx^2+
       \gamma_{ab}(dy^a+C^a dx)(dy^b+C^b dx).
 \tag{1}
\]
这里 \(A>0\)，\(\gamma=\gamma_{t,x}\) 为 \(S\) 上的黎曼度量，\(C\) 是切于 \(S\) 的向量场。所有系数都可以依赖全部四个坐标。特别，\(A=|dx|^{-1}\) 是相邻截面间的法向距离系数。每条因果线都有 \(|dx/dt|\le A^{-1}\)。记
\[
 s=\log t,\quad U=A/t,\quad u(s)=\min_{I\times S} U,\quad
 d\mu_s=t^{-1}A\,dx\,dA_\gamma .
\]
若 \(\int_0^\infty u^{-1}\,ds<\infty\)，足够晚在任一固定内点附近发出的所有因果线，在这个方向上均走不完颈的剩余半段。本文只把此条件作为隔离机制的充分条件。

取 \(D=\partial_x-C\)，令 \(B=(2A)^{-1}(\partial_x\gamma-\mathcal L_C\gamma)\)，这是截面在空间片中沿 \(e=A^{-1}D\) 的第二基本形式。固定正光滑参考测度 \(\nu\) 于 \(I\times S\)，令 \(f_s=d\mu_s/d\nu\)。

**定理 1.**　若
\[
 \sup A|B|_\gamma<\infty,\qquad
 \frac{\max f_s}{\min f_s}\le K<5+2\sqrt6
 \quad\text{对全部充分大的 }s,
 \tag{2}
\]
则
\[
                    \int_0^\infty \frac{ds}{u(s)}=\infty .
 \tag{3}
\]
第二个假设只限制归一化三体积相对于某个固定密度的变化，可以把初始体积的任意空间不均匀性吸收到 \(\nu\) 中。第一个假设是沿长方向的相对几何变化界。无需控制角方向的曲率或导数、\(A\) 的空间振幅和时间变化率、\(C\) 的时间导数、横截面直径和拓扑。同步坐标须能覆盖整条未来管，这一要求是实质性的。

## 2　两个不同方向的真空方程

令 \(k=\tfrac12\partial_t(g|_{t=\mathrm{const}})\)，\(\theta=\operatorname{tr} k\)，
\[
 m=t\theta,\qquad p=t\partial_t\log A,\qquad
 E=t^2|k|^2-p^2 .
\]
由 (1)，\(k(e,e)=\partial_t\log A\)，故 \(E\ge(m-p)^2/2\)。用撇号表示沿固定空间标号求 \(\partial_s\)。由 \(\operatorname{Ric}_{tt}=0\)
\[
 m'=m-p^2-E,\qquad (\log f_s)'=m-1,\qquad
                  (\log U)'=p-1 .
 \tag{4}
\]
因为 \(\partial_t\theta\le-\theta^2/3\) 且同步管在各标号上持续到 \(+\infty\)，必有 \(0\le m\le M<\infty\)。从 (4) 得逐点的精确关系
\[
 \left(\log\frac{f_s}{U^2}-m\right)'=(p-1)^2+E .
 \tag{5}
\]
特别，\(f_s/U^2\) 沿每根线至多向下波动固定倍数。

再取非负非零 \(\psi\in C_c^\infty(I^\circ)\)，记
\[
     P(s)=\int\psi p\,d\mu_s
          =\int_I\psi(x)\int_S\partial_t A\,dA_\gamma\,dx.
\]
置 \(\kappa=\operatorname{tr}_\gamma B\)。有第二个恒等式
\[
\begin{split}
 P'(s)
   &=\int \psi\left[t^2(|B|^2-\kappa^2)
                -\frac{t^2}{2A^2}|\partial_t C|_\gamma^2\right]d\mu_s
       -\int\partial_x\psi\,\frac{t^2}{A}\kappa\,d\mu_s .
\end{split}
\tag{6}
\]
这里 \(C\) 的快转动只作非正贡献。

为核符号，在 \(x=\mathrm{const}\) 的类时超曲面上取诱导度量 \(h=-dt^2+\gamma\)，法向仍为 \(e\)。其第二基本形式 \(b\) 有 \(b_{ab}=B_{ab},\,b_{tt}=0,\,b_{ta}=-\gamma_{ab}\partial_t C^b/(2A)\)。法向 Ricci 方程为
\[
 0=\operatorname{Ric}(e,e)=-A^{-1}D\kappa
                       -b_{ij}b^{ij}-A^{-1}\Box_h A .
\]
这也可由法向加速度 \(\nabla_e e=-\operatorname{grad}_h\log A\) 代入散度恒等式得出。写 \(dA_\gamma=W\,dA_0\)，则
\(\Box_h A=-W^{-1}\partial_t(W\partial_t A)+\Delta_\gamma A\)。
对闭面 \(S\) 积分，拉普拉斯项消失。对 \(x,y\) 一起分部，\(D\) 在 \(dx\,dA_\gamma\) 下的散度为 \(A\kappa\)，即得 (6)。

## 3　证明定理 1

反设光学积分有限。由 (4)，任意单位 \(s\) 段上 \(\int p^2ds\le 2M\)。因此 \(\log U\) 在这些段上一致 \(1/2\)-Hölder，\(\log u\) 亦然。可积性遂给 \(u(s)\to\infty\)，特别有 \(\int_0^\infty u^{-2}ds<\infty\)。

记 \(\mathcal V_s=\int\psi\,d\mu_s\)。由 (5)，对于 \(0\le r\le s\) 有
\[
 \frac{f_r}{U(r)^2}\le e^M \frac{f_s}{U(s)^2},\qquad
                 \mathcal V_s\ge c u(s)^2 .
 \tag{7}
\]
把 (6) 由 \(0\) 积到 \(s\)，用 \(A|B|\le C_0\) 及 (7)，再用 (2) 比较两种固定权重 \(\psi+|\partial_x\psi|\) 与 \(\psi\) 的积分，得
\[
 \frac{P(s)}{\mathcal V_s}
 \le C(1+s)u(s)^{-2}.
 \tag{8}
\]
在 \(0\le s\le T\) 平均，右边趋零，由支配收敛即得。

反向估计选固定概率测度 \(d\lambda=\psi\,d\nu/\int\psi\,d\nu\)，置 \(w_s=f_s/\int f_s\,d\lambda\)。则 \(P(s)/\mathcal V_s=\int w_s p\,d\lambda\)。由 \(w_s\) 的最大最小比界及均值 1，
\[
 \int(w_s-1)^2d\lambda\le (K-1)^2/(4K).
 \tag{9}
\]
若最小值为 \(b\)，在 \([b,Kb]\) 上用端点连线控制平方，再最大化 \((Kb-1)(1-b)\) 即证。

用 \(\langle\cdot\rangle_T\) 表示 \(d\lambda\,ds/T\) 的平均。由 \(U(T)\ge u(T)\to\infty\)，有 \(\langle p\rangle_T\ge1-O(T^{-1})\)。令 \(q=m-p\)，由 (4) 及 \(E\ge q^2/2\) 有
\[
 (p-1)^2\le 1-p+q-q^2/2-m'\le 3/2-p-m'.
\]
于是 \(\langle(p-1)^2\rangle_T\le1/2+O(T^{-1})\)。在固定紧时间段上密度比有限即可，不影响极限。由 Cauchy–Schwarz 及 (9)，
\[
 \liminf_{T\to\infty}\frac1T\int_0^T \frac{P(s)}{\mathcal V_s}\,ds
  =\liminf_{T\to\infty}
     \big(\langle p\rangle_T+\langle(w_s-1)(p-1)\rangle_T\big)
  \ge 1-\frac{K-1}{\sqrt{8K}}>0 .
\]
与 (8) 矛盾，定理得证。

## 4　换用类时超曲面。一个临界指数的指数型估计

以下方法完全消去归一化体积的限制，也不必选同步时间。作为出发点，若四维真空有一条正交可积的类空 Killing 方向，
\[
     g=A^2dx^2+A^{-2}h,\qquad \phi=\log A ,
\]
则三维商度量 \(h\) 满足 \(\operatorname{Ric}_h=2d\phi\otimes d\phi\)。这样的降维常用于研究真空的 \(U(1)\) 对称类，参见 [Choquet-Bruhat](https://arxiv.org/abs/gr-qc/0112049)。这里考虑一般的类时叶，重新推导含误差的公式，且不需任何全局对称性。

**引理 2.**　设 \((Z,h)\) 为光滑三维时空，\(\sigma\) 是按固有时 \(\tau\) 参数化的极大类时测地段，长度为 \(L\)，\(\phi\) 为沿线的光滑函数，\(A=e^\phi\)。若
\[
 \operatorname{Ric}_h(\dot\sigma,\dot\sigma)
       \ge 2(\partial_\tau\phi)^2-R(\tau),\qquad R\ge0 ,
\]
令 \(s=\log\tau,\ v=\tau A^{-2},\ b=\log v\)。对任何支在 \((-\infty,\log L)\) 内的紧支 Lipschitz 函数 \(\eta\)，有
\[
 \int \eta^2(b')^2 ds-2\int\eta^2 b'\,ds
       \le 4\int(\eta')^2ds+2\int\eta^2\tau^2 R\,ds .
 \tag{10}
\]

**证明。**　沿线取两条正交单位平行空间向量场，两项指标型相加，对 \(F=\sqrt{\tau}\,\eta(\log\tau)\) 给出
\(\int F^2\operatorname{Ric}_h(\dot\sigma,\dot\sigma)\,d\tau\le2\int(\partial_\tau F)^2d\tau\)。代入 \(2\phi'=1-b'\) 并消去两边相等的 \(\int\eta^2\) 项即证。

若 \(R=0\)，沿无限长极大射线有
\[
     \log A(\tau)\le\tfrac12\log\tau+O(1),
     \qquad \int_1^T A^{-2}\,d\tau\gtrsim\log T .
 \tag{11}
\]
确实，在 \(s\in[0,\log T]\) 上取 \(\eta=1\)，两侧各加单位长度线性截断。未展开的指标型给
\(\int_0^{\log T}(\phi')^2ds\le\frac14\log T+O(1)\)。
然后用 Cauchy–Schwarz 即得。对 \(R\ne0\) 的情形，(10) 中的正平方使我们不必沿线预设 \(v\) 有界。

## 5　无对称的单叶排除定理

设在 (1) 中把 \(-dt^2\) 换成 \(-N^2dt^2\)，\(N>0\)。这里只须固定一个 \(x=x_*\)，记该叶的诱导度量为 \(m=-N^2dt^2+\gamma\)，令
\[
 h=A^2m,\qquad
 \mathscr E=\operatorname{Ric}_h-2d\log A\otimes d\log A .
\]
所有下列条件只在这一叶上要求。

**定理 3.**　若有
\[
 \int_1^\infty\min_S N(t,\cdot)\,dt=\infty,\qquad
 \mathscr E(w,w)\ge -C A^{-4}
              \quad\text{对每个 } h\text{-单位类时 } w ,
 \tag{12}
\]
则 \(\int_1^\infty\max_S(N/A)\,dt=\infty\)。在 (12) 中只沿从所有充分晚的紧截面作出的距离极大线要求第二式亦可。这里不预设商度量中存在完备射线。

**证明。**　若光学积分有限，取足够晚的 \(t_0\)，令其以后的尾积分为 \(\epsilon\)，可取任意小。对任一 \(h\) 单位类时线段，
\[
 \int A^{-2}d\tau\le\int_{t_0}^\infty\max_S(N/A)\,dt=\epsilon.
 \tag{13}
\]
另一方面固定一条 \(y=\mathrm{const}\) 线，由 Cauchy–Schwarz，
\[
 \left(\int_{t_0}^T N\,dt\right)^2
 \le \int_{t_0}^T AN\,dt\ \int_{t_0}^T N/A\,dt .
\]
故该线的 \(h\) 长度趋于无穷。取 \(h\) 中由 \(t_0\) 截面到这条线上晚点的距离极大线，长度 \(L\to\infty\)。各个有限时间带上空间紧，时间严格，故极大线存在，起速为单位法向，初相落在固定紧集。特别可选固定 \(s_0\)，让 \(s\in[s_0,s_0+1]\) 的线段都在初段紧集上，\(b\) 一致有界。

在 (10) 中取 \(\eta\) 从 \(s_0\) 至 \(s_0+1\) 由零线性增至 1，保持到 \(S_L=\log L-2\)，再在单位长度内线性降至 0。置
\[
 X_0=\int\eta^2(b')^2ds,\qquad Y_0=\int\eta^2v^2ds .
\]
由 (13)，\(\int v\,ds\le\epsilon\)。计算 \((\eta^2v)'\) 并积分，得
\[
 \sup\eta^2v\le 2\epsilon+\sqrt{X_0Y_0},\qquad
 Y_0\le 2\epsilon^2+\epsilon\sqrt{X_0Y_0}
                 \le 4\epsilon^2+\epsilon^2X_0 .
 \tag{14}
\]
最后一步对前一不等式用 Young 后移项。(10) 右侧误差至多 \(2CY_0\)。先取 \(\epsilon\) 满足 \(2C\epsilon^2<1\)，由 (14) 吸收后便有
\(\int\eta^2b'\,ds\ge-C_1\)，常数与 \(L\) 无关。

分部后，\(\int\eta^2b'\) 等于末单位段以权 \(-2\eta\eta'\) 的 \(b\) 平均，减去首单位段以权 \(2\eta\eta'\) 的 \(b\) 平均。这两权总量各为 1。故末段的平均下有界。Jensen 给出 \(\int_{S_L}^{S_L+1}v\,ds\ge c>0\)。但该段的 \(t\) 起点趋于无穷，因为任意固定时间带上 \(\int AN\,dt\) 有一致上界。再用 (13) 的实际尾积分得矛盾。证毕。

### 5.1　误差的真实四维表达式

沿叶的第二基本形式为 \(k_x=(\partial_x m-\mathcal L_Cm)/(2A)\)，迹为 \(\kappa_x\)，二次型 \(k_x^2\) 用洛伦兹度量 \(m\) 升指标。在颈的邻域内令 \(D_x=\partial_x-\mathcal L_C\)，有
\[
 \mathscr E=A^{-1}D_x k_x-2 k_x^2+\kappa_x k_x+
       (A^{-1}D_x\kappa_x+\operatorname{tr}_m k_x^2)m .
 \tag{15}
\]
事实上，先沿 \(D\) 流重标叶坐标使 \(C=0\)。四维真空的叶内分量与法向分量分别给
\[
 \operatorname{Ric}_m=A^{-1}\nabla_m^2 A+
          A^{-1}\partial_x k_x-2k_x^2+\kappa_x k_x,\qquad
 \Box_m A=-\partial_x\kappa_x-A\operatorname{tr}_m k_x^2 .
\]
代入三维共形变换公式，\(\operatorname{Ric}_{A^2m}=\operatorname{Ric}_m-A^{-1}\nabla_m^2 A+2d\phi^2-A^{-1}(\Box_m A)m\)，即证。这里 \(d\phi^2\) 表示张量积。换回原坐标便有 (15)。

### 5.2　完整对称原型中得到真正可达性

当 \(C=0\)，\(A,N,\gamma\) 不依赖于 \(x\)，(15) 的右边为零。在 \(\int\min_S N\,dt=\infty\) 下，从任意晚的固定截面出发，**实际因果线**可以穿过任意给定长度的 \(x\) 区间。此处只要求空间管对所需的 \(x\) 区间存在。若某条定 \(y\) 的 \(h\) 竖线总长有限，上述 Cauchy–Schwarz 直接给该线上 \(\int A^{-2}d\tau=\infty\)。否则取越来越长的 \(h\) 极大段，(11) 的证明在段长 \(L/e\) 以内有相同的统一界。无论何种情形，都能取得光学长度任意大的 \(h\) 类时段。按 \(dx/d\tau=\pm A^{-2}\) 提升为四维零曲线即可。此处结论取整个截面作为发射集。

## 6　准许误差在零方向上取负值

定理 3 中对全部 \(w\) 的下界会要求 \(\mathscr E\) 在零方向非负，这是很强的限制。本节将它改为一般的有界系数，无需此符号。保持 §5 的坐标。沿固定叶定义范数用正定度量 \(\bar m=N^2dt^2+\gamma\)，并对切于 \(S\) 的 \(\beta\) 定义
\[
 \mathcal D(\beta)=(2+|\beta|_\gamma^2)\partial_t\log A
        +\tfrac12(\partial_t\gamma)(\beta,\beta)
        +N\beta\big(\log N+3\log A\big).
 \tag{16}
\]

**定理 4.**　设在单叶 \(x=x_*\) 上有
\[
 \int_1^\infty\min_S N\,dt=\infty,\qquad
 A^2|\mathscr E|_{\bar m}\le C,\qquad
 \mathcal D(\beta)\ge -C N/A-G(t)
        \quad (b_0\le|\beta|_\gamma<1),
 \tag{17}
\]
其中 \(0<b_0<1\) 固定，\(G\ge0\) 可积。则 \(\int_1^\infty\max_S(N/A)\,dt=\infty\)。由 (15)，第二项从
\[
 A\big(|k_x|_{\bar m}+|D_x k_x|_{\bar m}\big)\le C
 \tag{18}
\]
即得。没有任何时间导数或空间导数高阶控制的要求超过 (16)、(18)。例如，对 \(N=1\) 的图，只要
\[
 \partial_t\log A\ge0,\quad
 \tfrac12\partial_t\gamma\ge-k_-(t,y)\gamma,\quad
 k_-+3|\nabla_\gamma\log A|_\gamma\le2\partial_t\log A+C/A+G(t),
 \qquad k_-\ge0 ,
\]
便符合最后一个假设。因而横向可以极不均匀地增长，三体积密度之间无需可比。

**证明。**　反设光学积分有限，沿定理 3 的同一极大段取
\[
 \beta=\frac{\dot y}{N\dot t},\quad
 E=AN\dot t=(1-|\beta|_\gamma^2)^{-1/2},\quad
 q=vE=\tau\dot t\,N/A .
\]
在这里点指 \(\partial_\tau\)。由 (17)，\(R\) 可取 \(2CA^{-4}E^2\)，所以 (10) 的误差至多 \(4C\int\eta^2q^2ds\)。现有 \(\int q\,ds\le\epsilon\)，其中 \(\epsilon\) 仍由选晚 \(t_0\) 而任意小。

关键是测地线方程给出恰当的 \(q\) 演化。设 \(\mathcal B=A^2N^2\dot t\)。由 \(h\) 的 \(t\) 向 Euler–Lagrange 方程，沿线
\[
 \frac d{dt}\log\mathcal B
 =(1-|\beta|_\gamma^2)\partial_t\log A+
      \partial_t\log N-\tfrac12(\partial_t\gamma)(\beta,\beta).
\]
因 \(q=\tau\mathcal B/(A^3N)\)，故
\[
                 \frac{dq}{dt}=N/A-\mathcal D(\beta)q .
 \tag{19}
\]
在每个 \(|\beta|_\gamma>b_0\) 的开区间内，(17) 使 \(q'\le H q\)，其中 \(H=q+(CN/A+G)dt/ds\) 对全线有统一的 \(L^1(ds)\) 上界。在这类区间的左端，或 \(\eta=0\)，或 \(q\le c_0v\)，\(c_0=(1-b_0^2)^{-1/2}\)。从左端起积分
\((\eta^2 q)'\le H\eta^2q+2q\)，得
\[
 \sup\eta^2 q\le C_2(\epsilon+\sup\eta^2v).
\]
在慢速区该式也直接成立。常数可对一切充分晚的 \(t_0\) 统一。置 \(Y=\int\eta^2q^2ds\)，用 (14) 第一式及 \(q\ge v\)，得
\[
       Y\le C_3\epsilon(\epsilon+\sqrt{X_0Y})
             \le C_4\epsilon^2(1+X_0)
\]
（末式先吸收一半的 \(Y\)）。于是 (10) 中 \(4CY\) 的 \(X_0\) 系数仍可小于 1。定理 3 的末段 Jensen 矛盾原样成立。
