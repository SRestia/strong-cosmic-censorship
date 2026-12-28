# R8 B　真空远端两侧光学切口与加速视界候选

UTC 2026-12-27，R8 18:44–19:14，子席预留至 19:11:50。沿用 [原题](../OP56-025-GPT标准轮-20261227/R1-全局审视.md) 的光滑完备真空、全部允许拓扑、全阶小 \(o\) 加权 \(X\)、双向 Baire 和连续非退化、联络局部平方可积的延拓门槛。只在物理侧用真空。以下研究能否将渐近平坦远端的一对加速视界分开以隔离入射信号。除真空和逐端渐近平坦外，不取对称或稳态。

**优先读 §§11、11.5、11.6。** 假设一个有限时接收者的有向过去 P 在某一 AF 端初影无界，且 P 在一张充分外侧的真实出射面上的晚时角范围为 \(O(v^{-1/2})\)，即 §10 的 \(\mathcal B<\infty\)。对每个大 T，在过去外区 \(v=T^2\) 选同一发射点，得到至同一接收事件的两条真实首达轴。两轴初面足点半径、距离均为 T 量级，在未来同一出射面上 \(v\asymp T^2\)，末角分开至少 \(c/T\)。一根有 (58) 的末频下界。可取普通类时接收者或零测地接收者。首达可有末共轭。另有 §§7–9 的一般无界初影结论，不需角范围假设。以上为依组内上游的研究推导，仍未证明原题或得到非贫乏反例。

## 1　目标及上游

在同一 AF 端，在两个时向分别取 Shen 真外区的完整径向出射线，指定末角为 \(\eta,-\eta\)，\(|\eta|=1\)，初始起球为任意固定充分大 \(A_+,A_-\)。正、反时向严格过去在原片记作 \(P_+,P_-\)，即原时间下分别为未来光线的过去及过去光线的未来。在 Minkowski 标准初平面及标准球族中有 \(P_+\subset\{x\cdot\eta>A_+\}\)，\(P_-\subset\{x\cdot\eta<-A_-\}\)。考察在真空原空间下两块还能否不相交。§4 给非平直时两块对所有足够大横半径的圆柱都有交叠，交叠高度主项为 \(4(E_{\rm ADM}+P_{\rm ADM}\cdot\eta)\log R\)。动量号同 [R4-A](R4-A.md)。这与 Penrose 时延问题相关，不作优先权断言。

使用 [R4-A §§3–4、6–7](R4-A.md) 的短臂真实潮汐主项及其证明所给的逐臂误差，和 [主攻 R15-I §§6.1–6.2](../OP56-025-GPT标准轮-20261227/R15-I.md) 按 Shen 外区定理取出的 (23)、(24)、(26)、(28)、(29)。本稿先作为依这些上游的推导。角标 \(\omega\) 沿入射线不变，\(v=s\) 在原片，选初球角标与原端极角在任意固定阶相差 \(O(v^{-\sigma})\)。置
\[
 \rho=(v+s)/2,\quad t=(v-s)/2,\quad X=\rho\,\omega,\quad
 H(s,v)=s^{-\sigma}(v/s)^b,\qquad 0<b\ll\min(1-\sigma,2\sigma-1).
\]
下文 \((t,X)\) 只是比较坐标。外区度量为
\[
 g=4\Omega^2 ds\,dv+\gamma(d\omega-B\,dv,d\omega-B\,dv),
 \quad e_4=\partial_v+B,\quad e_3=-\Omega^{-2}\partial_s,\quad g(e_3,e_4)=-2 .
\]
取 \(4\Omega^2=1+O(s^{-\sigma})\)，\(e_4\log\Omega=O(v^{-1-\sigma})\)，\(\|B\|_{C^1}\lesssim v^{-1-\sigma}\)，\(\|\rho^{-2}\gamma-q\|_{C^0}\lesssim v^{-\sigma}\)，其中 \(q\) 为单位球度量。角导 \(|\partial_\omega\log\Omega|\lesssim H\)，\(|\partial_\omega^2\log\Omega|\lesssim H+H^2\) 由 (23) 两扭率及其一阶点值和粗 (24) 得出。此外
\[
 \|\rho^{-2}\gamma-q\|_{C^1}\lesssim v^{-\tau},\qquad 1/4<\tau<1/2,             \tag{1}
\]
任取这样固定的 \(\tau\)，由 [主攻 R9-J (11)–(13)](../OP56-025-GPT标准轮-20261227/R9-J.md) 中 \(\beta_1\) 足够接近 \(1/2\) 即得。在 \(R\lesssim v\lesssim R^{4/3},\ s\asymp R^2/v\) 上另有右侧 \(CR^{-\sigma}\)。确实该处 (12) 的积分从 s 起算，误差至多
\(C v^{-\sigma}(v/s)^{\sigma+\beta_1-1}\lesssim R^{-\sigma}(v/R)^{\sigma+2\beta_1-2}\)。

## 2　截去长臂后在一张入射面上放几乎平行的发射面

取大 \(R\)，令 \(V=cR^{4/3}\)，\(c>0\) 固定。先看未来侧，起球 A，末角 \(\eta\)。在 \(v=V\) 的角环 \(d_q(\omega,\eta)\asymp R/V\) 上定义
\[
  F(s,\omega)=A+\int_A^s 4\Omega^2(l,V,\omega)\,dl,\qquad
  G(\omega)=A+(V+A)\tan^2\big(d_q(\omega,\eta)/2\big).                       \tag{2}
\]
候选截面为 \(F=G\)，真实所需 s 尺度 \(S=R^2/V\asymp R^{2/3}\)。注意在固定 v 沿入射线 F 为仿射参数。这样既消去对 lapse 坏方向导数的需求，也把度量系数误差压到常数阶以下。

### 2.1　真实因果夹逼

存在 \(\epsilon>0\) 及 \(d_R=O(R^{-\epsilon})\)，在上述角环、\(s\asymp S\) 有
\[
 \{F>G+d_R\}\subset I^-(\zeta_{A,\eta})
              \subset\{F>G-d_R\}.                                              \tag{3}
\]
确实，用 [主攻 R16-S 定理 1](../OP56-025-GPT标准轮-20261227/R16-S.md) 的 (4) 送末事件至 \(\zeta_{A,\eta}\) 无穷。令 \(m(l,\eta)\) 为该稿所说的各起球上末角 \(\eta\) 的 \(4\Omega^2\) 末值，
\(W=A+\int_A^s m(l,\eta)dl\)。实际角比较误差 \(O(V^{-\sigma})\)，临界角 \(2\arctan\sqrt{(W-A)/(V+A)}\)。换成 (2) 的 F 时，
\[
 |F-W|\lesssim S V^{-\sigma}+(R/V)V^b S^{1-\sigma-b}=O(R^{-\epsilon}), 
\]
由 \(e_4\log\Omega\) 的积分、\(\omega\) 与相应出射线在 V 的角差 \(O(R/V)\) 和角导界即可。角误差在 G 上至多 \(O(R V^{-\sigma})\)。于是可取 (3)，并可将 \(d_R\) 的常数增大。若 \(A\) 允许在固定阈值至 \(C\log R\) 间变化，相同误差仍然一致。

### 2.2　真零二形

在任一截面 \(F=G+\delta,\ |\delta|\le 2d_R\)，以 \(L\) 在 \(e_4\) 方向系数为一所规范的向外零第二基本形式满足
\[
                         |\chi_L|\lesssim R^{-2-\epsilon}.                     \tag{4}
\]
取球上固定角坐标基 \(t_i\)，写 \(s=f(\omega)\)，
\[
 T_i=t_i+w_i e_3,\quad w_i=-\Omega^2 f_i=(F_i-G_i)/4,\qquad
 L=e_4+2w^k t_k+|w|^2 e_3 .
\]
\(F_i\) 在固定 s 求导，升指标用 \(\gamma\)。由 \(\partial_sF=4\Omega^2\)，\(w_i\) 求导无需 \(\partial_s\Omega\)。写 \(\nabla_{t_i}e_3=\underline\chi_i{}^k t_k+a_i e_3\)，\(\nabla_{e_3}t_j=\underline\chi_j{}^k t_k+b_j e_3\)，两个角系数为 \(O(H)\)，后者与前者相差 \(2\partial_j\log\Omega\)。因 \(e_3\) 仿射，
\[
\begin{split}
 -g(L,\nabla_{T_i}T_j)={}&\chi_{ij}+|w|^2\underline\chi_{ij}
 +2\partial_i(w_j|_{s=f})-2\Gamma(\gamma)^k_{ij} w_k\\
 &+2w_j a_i+2w_i b_j
 -2w^k(w_i\underline\chi_{jk}+w_j\underline\chi_{ik}).                           \tag{5}
\end{split}
\]
\(\Gamma(\gamma)\) 在固定 s 量取。平直情形 \(\gamma=\rho^2 q,\ f=G,\ w_i^0=-G_i/4,\ \chi=\gamma/(V+G),\ \underline\chi=-4\gamma/(V+G)\)，右侧恒零，因为 \(X\cdot\eta-t=A\) 是零平面。

与平直项比较，\(f-G=O(S^{1-\sigma})\)，角坐标分量 \(w^0=O(R)\)，
\[
 |w_i-w_i^0|\lesssim V^b S^{1-\sigma-b},\quad
 |\partial_i(w_j-w_j^0)|\lesssim V^{2b}(1+S^{1-\sigma-b})+R H(S,V).
\]
据 (1) 及上游 (23)、(26)、(28)、(29)，(5) 与平直值的坐标差至多
\[
 C\left(V^{1-\sigma}+S^{1-\sigma}+R V^{-\tau}
       +V^{2b}(1+S^{1-\sigma-b})+R H(S,V)\right)
      =O(R^{2/3-\epsilon}).
\]
这里 \(\underline\chi\) 的系数差项不超过 \(C R^2 H/V\)，\(\Gamma\) 用 (1)。除以 \(V^2\) 得 (4)。这个截面近似的误差小于质量主项，关键同时用到仿射图及 \(\sigma>1/2\)。

## 3　把近似面传回真实初片

在初端原坐标中写 \(x=y+z\eta,\ y\perp\eta\)。用一稍宽的固定比例环 \(R/3<|y|<3R\)，带宽 \(|z|\le K R^{1-\sigma}\)，K 充分大。双零初始坐标与 x 相差 \(O(R^{1-\sigma})\)。由 R16-S (4) 从初片直接比较至无穷，\(z\ge(K/2)R^{1-\sigma}\) 整片在 \(P_+\)，\(z\le-(K/2)R^{1-\sigma}\) 整片在其闭包外。以下各常数允许依赖 K。

取 \(v=V\) 面上 \(F=G+\delta\) 的闭角环片 \(\mathcal T_\delta\)，其角半径范围 \([aR/V,BR/V]\) 的常数 a 足够小、B 足够大。这里 B 仅在角半径端点记常数。置
\[
            Q_\delta=\Sigma\cap I^-(\mathcal T_\delta).
\]

### 3.1　真曲线留在未截外区

会用到两类从上述初带到 \(v=V\) 的未来因果段。其末点或在 \(\mathcal T_\delta\)，或在 \(I^-(\zeta_{A,\eta})\)。整段留在真实外区，由初片外域依赖性。沿任一段有
\[
             s\asymp R^2/v,\qquad
             \big|X_\perp-y\big|=o(R),\qquad
             |X\cdot\eta-t|\lesssim R^{1-\sigma}.                            \tag{6}
\]
为证此式，先由真实因果不等式得
\[
  (|dX|-dt)_+\lesssim s^{-\sigma}(-ds)
                +v^{-\sigma}\sqrt{-ds\,dv}+v^{-2\sigma}dv.                    \tag{7}
\]
事实上 \(|dX|^2-dt^2=ds\,dv+\rho^2 |d\omega|^2\)，代入
\(|d\omega-B\,dv|_\gamma\le 2\Omega\sqrt{-ds\,dv}\) 后除以 \(dt\ge dv/2\) 即得，纯入射段两边第一边为零。由 \(2\sigma>1\) 和 Cauchy，(7) 积分为 \(O(R^{1-\sigma})\)。

末点的 \(X\cdot\eta-t\) 有下界 \(-CR^{1-\sigma}\)。在 \(\mathcal T_\delta\) 直接用 (2)，另一种末点用 R16-S (4) 取极限。此时只知 \(s\le CR\)，有
\(\sin(d_q(\omega,\eta)/2)\le\sqrt{(W-A)/(V+W)}+C V^{-\sigma}\)，\(W-s=O(s^{1-\sigma})\)，故代入
\(X\cdot\eta-t=s-(V+s)\sin^2(d_q(\omega,\eta)/2)\) 的误差至多 \(C(R^{1-\sigma}+\sqrt{RV}\,V^{-\sigma}+V^{1-2\sigma})\)。
于是全段 \(\int(|dX|-\eta\cdot dX)\le C R^{1-\sigma}\)，纵向变化也由 (7) 控制。到任意中点，横向总变差不超过
\[
     \sqrt{2\int |dX|\int(|dX|-\eta\cdot dX)}
       \lesssim \sqrt{v R^{1-\sigma}}=o(R).
\]
因 \(\rho+X\cdot\eta=v+O(R^{1-\sigma})\)，代入
\(s=|X_\perp|^2/(\rho+X\cdot\eta)+(X\cdot\eta-t)\) 得 (6)。特别，末角必在所选角环的严格内部，先用 (6) 的横向相对 \(o(1)\) 固定 a、B，再令 R 大即可。

由 (3)、(6) 有
\[
               Q_{2d_R}\subset P_+\subset Q_{-2d_R}                           \tag{8}
\]
在此初带成立。后一包含用从初点到充分晚的 \(\zeta_{A,\eta}\) 点的类时线，穿过 \(v=V\) 时由 (3) 沿入射线再向未来走到 \(\mathcal T_{-2d_R}\)。全部 \(Q_\delta\) 都包含带的高端且避开低端，可在上面的 \(P_+\) 粗比较中留 \(K R^{1-\sigma}/4\) 余量。具体地，低端不能到 \(\mathcal T_\delta\)，由 (7) 可取 K 比 (7) 中只依外区的积分常数大。高端先取一个固定更早的目标 \(\zeta_{A',\eta}\)，\(A'>A\)，使
\(\int_A^{A'}m(l,\eta)dl>2\)。高端能到达这条线，故穿 \(v=V\) 时 \(F>G+1\)，再沿入射线前行。由单调性 \(Q_\delta\) 随 \(\delta\) 增大而缩小。

### 3.2　真零法向在原初片的指向

对每个在带内的 \(\partial Q_\delta\) 点，存在到 \(\mathcal T_\delta\) 的零法向段。紧目标及整体双曲性给出到达，(6) 排除目标边缘。\(v\) 不恒定，故末向必是 (4) 的 L。以初片法向量频率 1 归一，仿射参数 \(\lambda=0\) 在初片。末参数 \(\lambda_*\) 与 V 可比，且
\[
       \dot\gamma(0)=n+\eta+O(R^{-\sigma})                                    \tag{9}
\]
在原初片架读空间项。给出证明以免把坐标终角同一化误作平移。

对任意光向 \(k=a e_4+c_3 e_3+Y\)，\(a=dv/d\lambda,\ c_3=-\Omega^2 ds/d\lambda,\ |Y|^2=4ac_3\)，用等距标架把其分量记作
\[
 E=a/2+2c_3,\qquad E p=(a/2-2c_3)\omega+\mathcal JY,\qquad |p|=1 .
\]
\(\mathcal J\) 用 \(\gamma\) 相对于 q 的正定平方根把球切向送到 \(T_\omega\mathbb S^2\subset\mathbb R^3\)。沿测地线实际有
\[
 |E'|+|(Ep)'|\lesssim E\left(v^{-1-\sigma}a+
                    v^{-1}H(s,v)(c_3+|Y|)\right).                             \tag{10}
\]
验证可在 q 局部正交架中将 \((e_4,e_3,\mathcal J^{-1})\) 的联络与平直球架比较。沿屏的误差用 (1) 在 (6) 的加强版及 \(\chi-\gamma/(2\rho),\underline\chi+2\gamma/\rho,\zeta\)，全为 \(O(H/v)\)。沿 \(e_3\) 由仿射、扭率和 \(\partial_s\gamma=-2\Omega^2\underline\chi\)，相同误差界成立，纯迹在屏转动中抵消。沿 \(e_4\) 读 \(\nabla_{e_4}e_4\) 及 \(\omega\) 漂移，误差 \(O(v^{-1-\sigma})\)。其余沿 \(e_4\) 的系数只须 \(O(H/v)\)，因另乘 \(c_3\) 或 Y；屏转动由 \((\partial_v+\mathcal L_B)\gamma=2\chi\) 及 \(\partial_\omega B\) 得。平直联络项同 \(\omega\) 作为单位球位置的标架微分相消，其余即 (10)。

在 \(v\asymp W_0\) 的每个倍段，(6) 给 \(\int c_3\,d\lambda\lesssim R^2/W_0\)，从而 \(\int |Y|d\lambda\lesssim R\)。故 (10) 括号在该段的积分至多
\(C W_0^{-\sigma}+C R^{-\sigma}(W_0/R)^{\sigma+2b-1}\)，总和 \(O(R^{-\sigma})\)。初片上 E 为 \(1+O(R^{-\sigma})\)，\(dt/d\lambda\asymp E\)，得 \(\lambda_*\asymp V\)。末端 L 的 p 与 \(\eta\) 差至多
\[
 C\left(V^{-\sigma}+V^{-1+b} S^{1-\sigma-b}
       +S^{1-\sigma}/V\right)=O(R^{-\sigma})
\]
由 (2)、(5) 与平直 L 比较，故 (9) 成立。

### 3.3　每臂在初片上的二形

以 [R4-A §3.1](R4-A.md) 的外端线性真空 Weyl 场 W 为共同参照。在初面 \(e_1,e_2\) 取水平正交二轴，\(T=\partial_t+\eta\) 专指平直波坐标参照中的向量。记
\[
  A^\pm_{ij}(y)=
   \int_0^{|y|^{4/3}} W(e_i,T,e_j,T)(\pm l,y\pm l\eta)\,dl.                    \tag{11}
\]
从 \(\mathcal T_\delta\) 到初带的上述零法向都没有相对截面的焦点，包括初片端。以初频 1 归一的初端零二形在水平投影下满足
\[
                 \chi^{\rm init}_{ij}=A^+_{ij}(y)+O(R^{-2-\epsilon}).           \tag{12}
\]
反向作同一件事用 \(A^-\)。为明确从短臂计算所用的强度，分述如下。

* 沿 (9) 的实际零线，取平行屏，初端为两水平轴正交投影再归一，\(\alpha_{ij}=R^g(E_i,k,E_j,k)\)。[R4-A §§3.3–3.5、4.1、4.4](R4-A.md) 给
\[
\begin{split}
 \int_0^{\lambda_*}\alpha\,d\lambda&=A^+(y)+O(R^{-2-\epsilon}),\\
 \int_u^{\lambda_*}|\alpha|\,d\lambda
   &\lesssim R^{-1-\sigma}(1+u/R)^{\sigma-2}+R^{-2-\epsilon} .
                                                                                \tag{13}
\end{split}
\]
在该计算中保持固定 \(\eta\) 与实际水平初位 y。初向误差 \(O(R^{-\sigma})\) 正是其 §4.1 所允许的。初高 \(z=O(R^{1-\sigma})\) 为最小波坐标缩放长度 \(q_*=c'R^2/(R+|l|)\) 的 \(o(1)\) 倍，故 §4.1 的位置、外域及真线比较不变。另将平直线由 \(y+z\eta+l\eta\) 换到 \(y+l\eta\)，由 §3.5 的固定两槽收缩平移导数界 \(Cq_*^{-3-\sigma}((R+|l|)/q_*)^{-3}\) 得总积分代价 \(O(|z| R^{-2-\sigma})\)。实际与线性沿臂的绝对误差已为 \(O(R^{-2-(4\sigma-2)/3}\log R)\)。参考量的点值上界是 \(C R^{-2-\sigma}(1+|l|/R)^{\sigma-3}\)。将截止从可比 \(R^{4/3}\) 的任意固定倍改到 (11)，尾部代价 \(O(R^{-2-(2\sigma-1)/3})\)。以上比较中，仿射参和波坐标时间比较用该稿 (11)、(17)，没有令波坐标与本稿双零 t 相同。反向光线换用 \(-T\)，两槽相乘后符号不变。
* 由 (4)、(10)，末二形在该仿射参数下仍为 \(O(R^{-2-\epsilon})\)。以截面为起面反积分光学矩阵式
\[
 B(u)=B(\lambda_*)+\int_u^{\lambda_*}(\alpha+B^2)\,d\lambda .
\]
若 \(\int_u^{\lambda_*}|B|^2\le R^{-2}\)，则 (13) 给同一积分至多 \(C(R^{-1-2\sigma}+V R^{-4})=O(R^{-2-\epsilon})\)。连续性及 Jacobi 方程给全段无焦，(12) 成立。初端用水平投影的坐标切向读 (12)，与正交轴差为 \(O(R^{-\sigma})\)，因主项 \(O(R^{-1-\sigma})\) 不影响余项。

### 3.4　折痕和不同截面

在上述初带，\(Q_\delta\) 真为 \(z>f_{R,\delta}^+(y)\) 的上图。这一断言还对 \(\delta\) 作为变量同时成立，且 \(f_{R,\delta}^+\) 局部是有限个光滑函数的最小值。证明如下。每个边界点到紧目标的活动法线参数组紧，由 (6)、(10) 得到统一的初末频及仿射时长界。固定 R 也可以直接在初末紧集间的紧因果钻石内用测地流紧性。由无焦，法线族至初面是浸入，由 (9) 对 y 投影不退化。故活动参数组离散而有限，各支在 \((y,\delta)\) 邻域中可逆为图。其较高侧局部属于真过去。这可沿该段稍退一小段，利用初点沿 \(+\eta\) 移动严格进入所退后光点的过去，再接回原尾段。于是邻域内各图的较高侧全属于真过去。另一方面，若有不由这些支产生的附近边缘，取极限就得到遗漏的活动参数。为排除参数改变时在边缘较低侧忽然出现整个真过去，先取略低且不在闭过去的点，闭因果关系使其对邻近参数保持在外。这样得到所说最小值。每个柱的高端和低端已分别在内和在外，且全部边缘只能是向上进入，全柱遂有单值分界。

令 \(p\) 为某活动支的初点、q 为末点。令 \(\delta\) 变动，固定初始 y。初末变分与光向的内积相同，式 (2) 给固定角末位变分 \(-e_3/4\)，另一个末位变分切于截面，故
\[
 (1+O(R^{-\sigma}))\partial_\delta f_{R,\delta}^+
           =g(k_{\rm end},-e_3/4)=1+O(R^{-\sigma}+R^{-2/3}) .                  \tag{14}
\]
末等号用 (10) 和 \(|w|=O(R/V)\)。在活动支上的界也给最小值的 Lipschitz 界。对空间梯度有 \(|D_y f_{R,\delta}^+|\lesssim R^{-\sigma}\)，由 (9) 的正交性。由 (8)、(14)，若取真实 \(P_+\) 在该竖柱的下确界 \(p_+(y)\)，则
\[
      |p_+(y)-f_{R,0}^+(y)|\lesssim d_R .                                      \tag{15}
\]
且高过右侧光滑支最小值 \(Cd_R\) 的点全部属于真实 \(P_+\)，低过相同量的点全部不属于。**不需要**先断言真实 \(P_+\) 的边缘自身有图正则性。可取实际 \(p_+\) 的定义区间为 \(|z|\le 2K |y|^{1-\sigma}\)，相邻尺度取同一量，扩大证明用的带宽即可。

## 4　两面相加，得到全方位对数项

反时向用 \(-\eta\) 和 \(z_-=-z\) 重复，得 \(f^-_{R,0},p_-\)，也都取各自坐标下的**下**确界。记 \(m_\eta=E_{\rm ADM}+P_{\rm ADM}\cdot\eta\)。以下为本稿的主要推论。

**定理 1（依短臂及外区估计）。** 对任意固定的两起球 \(A_\pm\) 和对跖末角 \(\eta,-\eta\)，存在只依赖这两个标记及原数据的常数 \(C_*\)，使在原坐标
\[
       \boxed{\quad p_+(y)+p_-(y)=-4m_\eta\log |y|+C_*+O(|y|^{-\epsilon}).\quad}    \tag{16}
\]
误差一致于 \(y/|y|\)，可用同一正 \(\epsilon\)。若 \(m_\eta>0\)，在任一充分远横圆周的**每个** y 上，两真实过去交叠包含一段高
\(4m_\eta\log |y|-C_*+O(|y|^{-\epsilon})\) 的开竖区间。不要求渐近 Schwarzschild 展开或光滑共形边界。方向变化时误差和 \(|C_*|\) 在单位球上一致有界。

**证明。** 在局部活动图上，以 \(\eta\) 为第三轴，(9)、(12) 给
\[
   \partial_{ij} f_{R,0}^+
      =K_{ij}(y,0)-\Gamma^3_{ij}(h)(y,0)-A^+_{ij}(y)
                +O(R^{-2-\epsilon}).                                           \tag{17}
\]
确实，图向上单位法向 \(\nu\)，切向 \(T_i=\partial_i+f_i\partial_z\)，
\(\chi^{\rm init}(T_i,T_j)=K(T_i,T_j)-h(\nu,\nabla^h_{T_i}T_j)\)。Hessian 的系数为 \(1+O(R^{-\sigma})\)，先得 \(|D^2 f|\lesssim R^{-1-\sigma}\)。斜率项、初位从 \(z=O(R^{1-\sigma})\) 换到 0、正交化等项误差均 \(O(R^{-1-2\sigma})\)。在反时向图上前两项变号。由 [R4-A (18)、(21)](R4-A.md) 或该稿 §4.2 的外端线性积分，
\[
  A^+(y)+A^-(y)
       =4m_\eta D^2\log |y|+O(R^{-2-\epsilon}).
\]
两侧的实际初位、初向并不相同，此处是分别按 (13) 换到同一参照线后才相加。于是令
\[
   g_R=f^+_{R,0}+f^-_{R,0}+4m_\eta\log |y|,\quad
   g=p_++p_-+4m_\eta\log |y|.
\]
在工作环内 \(|g-g_R|\le C R^{-\epsilon}\)，\(g=O(R^{1-\sigma}+\log R)\)。每对活动光滑支之和加对数项的 Hessian 模至多 \(CR^{-2-\epsilon}\)。在每个接触点先用稍大的常数和连续性缩小邻域，局部有限最小值保留二阶导上界。因此对环内任一线段 \([y_1,y_2]\)，
\[
 g((1-\ell)y_1+\ell y_2)
       \ \ge\ (1-\ell)g(y_1)+\ell g(y_2)-C R^{-\epsilon}
             \quad(0\le\ell\le1).                                              \tag{18}
\]
这里只把 \(g_R\) 减去一个固定小正二次项，在整条线段上由局部凹推出凹，再换回 g。未推断分支交叠处有二阶导下界。

核查 (18) 足以给有幂余量的常数项。沿任一固定水平半径置 \(d(r)=(g(2r)-g(r))/r\)，在 \([r,4r]\) 取工作环中心尺度 \(2r\)。由 (18)
\(d(r)\ge d(2r)-C r^{-1-\epsilon}\)。因 g 次线性，倍增求和给 \(d(r)\ge-C r^{-1-\epsilon}\)。再对 \([r,2r]\) 用 (18)，得
\[
                           g(tr)\ge g(r)-C r^{-\epsilon}\quad(1\le t\le2).       \tag{19}
\]
对同一半径 r 上角差不超过 \(2\pi/3\) 的两点，以 (18) 取弦中点，再以 (19) 径向推至半径 r。所得圆周中点值不小于两端平均减 \(C r^{-\epsilon}\)。由圆周近似最小点出发，任一距离不超过 \(\pi/3\) 的角值至多比最小值多 \(C' r^{-\epsilon}\)，用另一端不小于下确界即可。重复至多三次得整圈振荡 \(O(r^{-\epsilon})\)。最后对半径 \(tr\) 的两点取中点半径恰为 r 的弦，(18) 和该圈振荡给 (19) 的反向界。倍段求和得 \(g=C_*+O(r^{-\epsilon})\)。由 (8)、(14)、(15) 得交叠。所有界对方向均一致，包括固定内圈上夹住 g 的原始粗界。证毕。

**附带的初向偏折。** 每对实际活动支还满足
\[
  D f^+_{R,0}(y)+D f^-_{R,0}(y)
                  =-4m_\eta\,y/|y|^2+O(R^{-1-\epsilon}).                       \tag{20}
\]
在活动点取该支给 \(g_R\) 的上支撑，沿任一正反坐标方向走固定小比例 R，利用上证的半凹性和 \(g_R=C_*+O(R^{-\epsilon})\)。这测的是不同初位处的两条**真实有限段**，未把两段直接拼成一条光滑散射线。

## 5　有限端点的公式

前述论证可以给两个**有限**真实外区事件是否互通的双侧判据。真实角标和横位间的误差在此不可随意用一个 \(O(R^{1-\sigma})\) 代替。

固定每侧参考起球 \(A=A_\pm\)，记 \(m_\pm(l,\pm\eta)\) 为对应外区 lapse 的 \(4\Omega^2\) 末值，非 ADM 质量。考虑末事件 \(b_\pm\) 在 \(s=A'_\pm\ge A_\pm,\ v=L_\pm\) 上，所在出射线的无穷远角为
\[
           \eta_\pm'=\frac{\pm\eta+\beta_\pm}{|\pm\eta+\beta_\pm|},
                    \qquad \eta\cdot\beta_\pm=0 .
\]
原时间中 \(b_-\) 在初片的过去。定义
\[
        U_\pm=\int_{A_\pm}^{A_\pm'}m_\pm(l,\pm\eta)dl,\quad
        D=L_+^{-1}+L_-^{-1},\quad \beta=\beta_++\beta_- .
\]
总沿最初所选 \(\eta\) 作初位分解。单侧加入固定终角 \(\eta_\pm'\) 的整条完整出射线时，取该侧 \(1/L_\pm=0\)。

### 5.1　相对于同一无限端点的读数

令 \(r=|y|\)，\(r\asymp R\)。只要
\[
             A_\pm'+r|\beta_\pm|+r^2/L_\pm\le C\log r,                         \tag{21}
\]
则在 \(|z|\le K r^{1-\sigma}\) 初带中，属于 \(b_+\) 的严格过去或 \(b_-\) 的严格未来的两条不等式分别为
\[
         \pm z > p_\pm(y)+U_\pm-\beta_\pm\cdot y+r^2/L_\pm
                                   \quad\text{到 }O(r^{-\epsilon})\text{ 误差}.   \tag{22}
\]
“到误差”指高出所列误差必严格可达，因果可达必不低于主值减该误差。两式相加后的间隙由
\[
      \mathcal D(y)= C_*+U_++U_- -4m_\eta\log r-\beta\cdot y+D r^2              \tag{23}
\]
决定。其为负且超出误差则经 y 可严格类时连接，为正且超出误差即不能经 y 作因果连接。

**证明。** §2.2–3.4 选截面 \(|\delta|\le C_1\log R\) 时仍然成立，(5) 的 \(f-G\) 误差多 \(C_1\log R\)，不会改变估计。高端的严格包含在需要时可把辅助起球再提高 \(C_2\log R\)。由 (14) 沿参数积分即有
\[
                      f_{R,\delta}^\pm=p_\pm+\delta+O(R^{-\epsilon}).          \tag{24}
\]
随处可减小 \(\epsilon>0\) 而保持固定。省去一侧指标。令 \(G'=A'+(V+A')\tan^2(d_q(\omega,\eta')/2)\)。由 R16-S (4)，在角环上用末角 \(\eta'\) 及相应 \(W'=A'+\int_{A'}^s m(l,\eta')dl\)，临界关系为
\[
   W'=G'+\frac{(G'-A')(V+G')}{L+A'-V-G'} .                                   \tag{25}
\]
这是将
\((V+W')(L+A')\sin^2(d_q(\omega,\eta')/2)=(W'-A')(L-V)\)
直接移项。在本范围 \(L\gg V\)，\(A'\ll S,\ s\asymp S\)，角误差 \(O(V^{-\sigma})\) 给 (25) 右边 \(O(R V^{-\sigma})\) 误差。真实出射线当前角与末角差 \(O(L^{-\sigma})\) 也已涵盖。

对任何能到达此有限目标的初带点，路径穿 \(v=V\) 时仍有 (6)。先把 (7) 和 (6) 的证明对方向 \(\eta'\) 作，初点纵向只变 \(O(\log R)\)，横向总变差对 \(\eta'\) 仍为 \(O(\sqrt{V R^{1-\sigma}})\)。再换回原轴时，横向位置误差至多 \(C V|\beta_\pm|=o(R)\)，纵向误差至多 \(C(R|\beta_\pm|+V|\beta_\pm|^2)=O(\log R)\)。故对该穿点及由 (24) 所用可达截面点，均有
\[
       X_\perp=y+O(R^{1-\epsilon}),\quad
       \frac{(G'-A')(V+G')}{L+A'-V-G'}=
                     \frac{r^2}L+O(R^{-\epsilon}).                             \tag{26}
\]
后一式用 \(X_\perp=\rho\,\omega_\perp\)、小角展开及 \(r^2/L=O(\log R)\)。
此外
\[
 \begin{split}
    G'&=G+(A'-A)-\beta_\pm\cdot y+O(R^{-\epsilon}),\\
    W'&=F+(A'-A)-U_\pm+O(R^{-\epsilon}).
 \end{split}
\]
第一行可用 \(G=A+(V+A)(1-\eta\cdot\omega)/(1+\eta\cdot\omega)\) 求导，二阶余项 \(O(V|\beta_\pm|^2)\)。第二行照 §2.1 的估计，在 F 的积分下限改成 \(A'\) 后再把 \([A,A']\) 段换成用 \(\pm\eta\) 的末值。由此所用截面 \(F-G\) 的阈值恰为
\(\delta(y)=U_\pm-\beta_\pm\cdot y+r^2/L\) 到幂误差。对**每个固定 y**，取常参数 \(\delta(y)\pm C_3 R^{-\epsilon}\) 的两张截面，重复 (8) 的夹逼，(24) 即给 (22)。在这一步未令截面本身随其角标另加可变项。

### 5.2　所有可达路径的过初点

取 \(D\to0,\ |\beta_+|+|\beta_-|\le C\sqrt D,\ 0\le U_++U_-\le C\log(1/D)\)。若 \(U_++U_-\to\infty\)，每一条从 \(b_-\) 到 \(b_+\) 的因果线过初点皆在 (21) 的范围，\(|z|\le K r^{1-\sigma}\)，而且
\[
             U_++U_-+D r^2\ \le\ C'\log r .                                   \tag{27}
\]

**证明。** 记初点所在球参数 \(v_0\)，同一端的两侧取同一原球族。由真实外部依赖性，
\(\max A'_\pm\le v_0\le\min L_\pm\)。一侧为整条无限线的严格过去时，先取一足够晚的事件再用一致估计。于是 \(v_0\to\infty\)。由 R16-S (4) 直接在初面球作必要比较，\(W=v_0+O(v_0^{1-\sigma})\)，得
\[
 x\cdot\eta'_\pm
     \ge \frac{A'_\pm L_\pm+v_0^2}{L_\pm+A'_\pm}-C v_0^{1-\sigma}.
\]
确实把 (4) 第一行换成余弦，W 的误差及角误差乘 \(v_0\) 后都在所写界内。两式之和左边至多 \(C v_0\sqrt D\)，吸收后
\[
       A'_++A'_-+D v_0^2\lesssim v_0^{1-\sigma},\qquad
       |z|\lesssim v_0^{1-\sigma},\qquad r\asymp v_0 .
\]
其中 \(\sqrt D v_0\) 也被该右边支配。

取 \(R=r\)。这里 \(A'_\pm\lesssim R^{1-\sigma}\ll S\)，\(V\ll L_\pm\)，\(R|\beta_\pm|\lesssim R^{(1-\sigma)/2}\)。此时可在 §3 取任意固定 \(C_1\) 及 \(|\delta|\le C_1 R^{1-\sigma}\)。在 (5) 中 \(f-G\) 增至 \(O(R^{1-\sigma})=o(R^{2/3})\)，并未损失 (4) 所需幂余量。高端的辅助起球改取 \(A+C_2 R^{1-\sigma}\)，初带宽 K 再取更大固定常数。由于 \(1-\sigma<\min(\sigma,2/3)\)，(14) 的累积误差仍是 \(O(R^{-\epsilon})\)，(24) 有效。

在可达线上照 §5.1 先按对应 \(\eta'\) 用 (6) 再换回。仍有
\(X_\perp=y+o(R)\)，因 \(V|\beta_\pm|=o(R)\)。因此 (25) 第二项至少为 \(c R^2/L\)。\(G'-G-(A'-A)\) 的绝对值至多 \(C(1+R|\beta_\pm|)\)，\(W'-F-(A'-A)+U_\pm\) 的绝对值仍为小量。按 (8) 取单侧下界用 (24)，得到
\[
  \pm z\ \ge\ p_\pm(y)+U_\pm+c R^2/L_\pm-C(1+R|\beta_\pm|).
\]
这里选择 \(C_1\) 时仅需初步径向界中原有常数，随后扩大初带宽不影响原过初点的该项界。用 (16) 相加，再吸收 \(C R\sqrt D\)，即为 (27)。故可用 (22) 的精度。

### 5.3　有限事件的临界值

**定理 2。** 设 \(m_\eta>0\)，沿用 §5.2 的 \(D,\beta_\pm,U_\pm\) 范围，允许 U 有界。置
\[
 b=|\beta|/\sqrt D,\qquad
 x_b=\frac{b+\sqrt{b^2+32m_\eta}}4,\qquad
 \Lambda=C_*+U_++U_- -2m_\eta\log(1/D)
                   +x_b^2-bx_b-4m_\eta\log x_b.                               \tag{28}
\]
存在 \(\delta_*>0,C_0<\infty\)，使
\[
 \Lambda<-C_0 D^{\delta_*}\ \Longrightarrow\ b_-\ll b_+,\qquad
 b_-\le b_+\ \Longrightarrow\ \Lambda\le C_0 D^{\delta_*}.                    \tag{29}
\]
这里 \(b_\pm\) 是两真实事件。两侧中一侧取无限线时，含义为与该线某个真实有限点连通，按严格过去或未来版本使用。

取 \(r=x_b/\sqrt D\)，方向与 \(\beta\) 相同，\(\beta=0\) 可任取。此为 (23) 的最小点，值为 \(\Lambda\)。(21) 成立，故 (22) 给第一条。对第二条只须考虑 \(\Lambda\ge-1\)，此时 \(U_++U_-\to\infty\)。若有因果线，§5.2 强制 (21) 和 (27)，且 \(r\ge D^{-\delta_1}\) 某个固定 \(\delta_1>0\)。故
\(\Lambda\le\mathcal D(y)\le C r^{-\epsilon}\le C D^{\delta_1\epsilon}\)。
这证明了 (29)。进一步，若 \(\Lambda\to0\)，任何实际因果线的初片交点都满足
\[
                  r\sqrt D=x_b+o(1).
\]
在 \(b\) 离零时 \(y/r-\beta/|\beta|\to0\)。这是 (23) 减去其最小值的两个非负项分别趋零，径向函数 \(x^2-bx-4m_\eta\log x\) 的二阶导数至少 2。对跖 \(b=0\) 时，下界构造可在每一横向方位上取半径 \(\sqrt{2m_\eta/D}\)。未从近临界类时线直接推断精确临界时有整圈测地像。

## 6　真实长段的无时序上界

可以让两边角、起球均由真线自行选取，先不指定到无穷远的角差。

**定理 3。** 取同一端的两个时向真实 Shen 外区事件 \(b_\pm=(A'_\pm,L_\pm,\eta_\pm')\)，末角仍用各自出射线的无穷远角。若有一条无时序的因果线从 \(b_-\) 经初面点 x 到 \(b_+\)，记
\(R=|x|\to\infty,\ D=L_+^{-1}+L_-^{-1}\)，且 \(D R^2\le C\)。则取 \(\eta=\eta_+'\)，分解 \(x=y+z\eta\) 如前，必有
\[
 \begin{gathered}
  |z|\lesssim R^{1-\sigma},\qquad A'_++A'_-=O(\log R),\qquad
          |\eta_-'+\eta|=O(1/R),\\
 \beta_-=2D y-4m_\eta\,y/|y|^2+O(R^{-1-\epsilon}),\qquad
                   D R^2\ \ge\ 2m_\eta-O(R^{-\epsilon}).                     \tag{30}
 \end{gathered}
\]
还满足 \(|\mathcal D(y)|\lesssim R^{-\epsilon}\)。这里和以下把原来的 \(\epsilon>0\) 按需要缩小。也可以把 \(b_+\) 换为固定的完整出射线，同时把要求换为 \(x,b_-\in\partial I^-(\zeta_+),\ b_-\le x\)，取 \(1/L_+=0\)。这个结果限制真实**无时序**段，未将其换成任意无共轭段。

**证明。** 先用 §5.2 在初面上的余弦比较，得 \(A'_\pm\le x\cdot\eta'_\pm+C R^{1-\sigma}\)。设 \(d=|\eta'_++\eta'_-|\)。若 \(d>C_1 R^{-\sigma}\)，取另一个真实初点
\(x'=4R(\eta'_++\eta'_-)/d\)。其两方向内积同为 \(2Rd\)，均大于 \(A'_\pm\) 留有超过 \(C_2 R^{1-\sigma}\) 的余量，因为 \(A'_++A'_-\le R d+C R^{1-\sigma}\)。在 \(x'\) 上反向使用 R16-S (4) 的充分条件，有限长度代价至多 \(C R^2 D\)，其余误差至多 \(C R^{1-\sigma}\)。可取 \(C_1\) 足够大使 \(b_-\ll x'\ll b_+\)，矛盾。对完整线版本则 \(b_-\ll x'\in I^-(\zeta_+)\) 矛盾。必要余弦比较在 \(x\in\partial I^-(\zeta_+)\) 时由闭包取得。故
\[
  d=O(R^{-\sigma}),\qquad A'_\pm=O(R^{1-\sigma}),\qquad
  |z|=O(R^{1-\sigma}),\quad r/R\to1 .
\]

在 \(|y'|\) 介于 \(r/2\) 和 \(2r\) 间先用 (22) 的粗版。按 §5.2 已可取 \(|\delta|\le C_1 R^{1-\sigma}\)。在 §5.1 中有 \(R|\beta_-|\lesssim R^{1-\sigma}\)，射线仍满足 (6) 的横向结论。确实改回原轴所需的 \(V|\beta_-|=O(R^{4/3-\sigma})\) 是 \(O(R^{1-\epsilon})\)，纵向额外代价 \(R|\beta_-|+V|\beta_-|^2=O(R^{1-\sigma})\)。代入 (25)，有限项仍为 \(|y'|^2/L_\pm+O(R^{-\epsilon})\)，展开 \(G'\) 的二阶余项至多 \(C V|\beta_-|^2=O(R^{-\epsilon}R|\beta_-|)\)。线性项用 \(X_\perp\) 换 \(y'\) 也只有相同误差。于是
\[
 \mathcal D(y')\ge -C R^{-\epsilon}(1+R|\beta_-|),\qquad
 |\mathcal D(y)|\le C R^{-\epsilon}(1+R|\beta_-|).                              \tag{31}
\]
第一式用不存在严格类时的竞争路径，第二式再用经 x 实际到达，完整线侧用 (15) 即可。取 \(y'=2r\beta_-/|\beta_-|\) 比较，两式相减给
\(r|\beta_-|\le C+C R^{-\epsilon}(1+R|\beta_-|)\)，从而 \(r|\beta_-|\le C'\)，再由 (31) 得 \(U_++U_-=O(\log R)\)。

此时 \(\mathcal D\) 在球 \(B(y,r/3)\) 上 Hessian 至多 \(C/r^2\)。由 (31) 在正反方向走 \(rR^{-\epsilon/2}\)，得 \(|D_y\mathcal D(y)|\le C R^{-1-\epsilon/2}\)。这给出偏折公式。取 \(y'=-y\) 得 \(\beta_-\cdot y\ge-C R^{-\epsilon}\)，与偏折公式合用得最后一式。用 \(r^2=R^2-O(R^{2-2\sigma})\) 换回 R。证毕。

对非平直数据，三维时空正质量刚性给定端上 \(m_0=\min_\eta m_\eta>0\)。于是只要两侧端点**在真实外区内**，跨过半径 R 初点的无时序段不可能两侧 v 都超过 \((1/m_0+\delta)R^2\)，任何固定 \(\delta>0\) 即可。在 §5 的实际临界附近，(30) 的系数有可实现性。取两侧 \(L_\pm=L\)，对跖，固定 \(A'_+=A_+\)。沿过去外区同一张 \(v=L\) 入射线上变 \(A'_-\)。其出射末角随 \(A'_-\) 与 \(-\eta\) 至多相差 \(O(L^{-\sigma})\)，只需将固定入射角标取 \(-\eta\)。由 (28)、(29)，当 \(U_-\) 在
\[
       2m_\eta\log(L/2)-C_* -2m_\eta+2m_\eta\log(2m_\eta)\ \pm 1
\]
间变动时，必穿过一个真实的因果非时序点对。由闭因果及开时序取边界即可。再用两侧同为 \(O(L^{1/2-\sigma})\) 小角参数的 (29) 把该时刻钉在以上中心值的 \(o(1)\) 内，故实际无时序连接在 \(\Sigma\) 上满足 \(D R^2\to2m_\eta\)。这不需要先有共轭点，也没有把不存在时序关系改成某一条试探光线的局部最优。

## 7　任意无界初影的实际过去侧

以下无需 P 来自模型或光滑延拓。令 P 是原 MGHD 中任一有向开过去集，在给定 AF 端的初影无界，写
\[
  L_P=\bigcup_{d(x,P)=\infty} I^-(x).
\]
由 [主攻 R15-S 续引理 13、定理 14](../OP56-025-GPT标准轮-20261227/R15-S-续.md)，在该端有非空闭角集 \(D(P)\)，对所有充分大固定 \(A_+\) 及 \(\eta\in D(P)\)，有 \(I^-(\zeta_{A_+,\eta})\subset L_P\subset P\)。只用该包含。过去外区另取固定起球 \(A_-\)。令 \(b_-=(s,v,\theta)\)，\(\theta\) 取出射线的末角，\(v\ge s\ge A_-\)。下面均假定非平直，故 \(m_\eta\) 在单位球上有统一正下界。

**定理 4。** 若 \(v\to\infty,\ b_-\notin L_P\)，则对每一 \(\eta\in D(P)\) 有
\[
 \begin{split}
 U_{-,\eta}(s)&=\int_{A_-}^{s}m_-(l,-\eta)\,dl\\
  &\ge 2m_\eta\log v-C_*(\eta)-2m_\eta+2m_\eta\log(2m_\eta)
                                        -O(v^{-\epsilon}).                     \tag{32}
 \end{split}
\]
若还有 \(s=o(v)\)，则 \(\alpha=d_q(\theta,-\eta)\to0\)，且
\[
       s\ \ge\ 2m_\eta\log v+\tfrac14 v\alpha^2
                          -o(\log v+v\alpha^2).                                 \tag{33}
\]
若 \(s\le C\log v\)，令 \(b=\sqrt v\tan\alpha\) 及 \(x_b\) 如 (28)，(32) 右侧可换成
\[
     2m_\eta\log v-C_*(\eta)
                   +4m_\eta\log x_b+b x_b-x_b^2-O(v^{-\epsilon}).              \tag{34}
\]
因此过去外区 \(A_-\le s\le (2m_\eta-\delta)\log v\) 在充分大 v 后，**全角**属于 \(L_P\)。若 \(D(P)\) 含两个不同方向，甚至有常数 \(c(P)>0\)，使 \(A_-\le s\le c(P) v\) 全部属于 \(L_P\)。

**证明。** 所有结论只须排除 \(b_-\ll x\in I^-(\zeta_{A_+,\eta})\)。若 \(s=o(v)\) 而 \(\alpha\) 不趋零，在同一子列上取半径 \(\delta v\) 的初点，方向为 \(\theta,\eta\) 的单位角平分方向。取 \(\delta>0\) 充分小，则在两方向内积均有固定正比例余量，R16-S (4) 给严格连通，矛盾。

先看 \(\alpha/v^{-\sigma/(1+\sigma)}\to\infty\)，且 \(\alpha=o(1)\)。令 \(r=v\sin\alpha/2\)，此处指 \(v(\sin\alpha)/2\)。在 \(\theta\) 水平投影方向取 \(|y|=r,\ z=K r^{1-\sigma}\)，K 足够大确保该初点属于 \(I^-(\zeta_{A_+,\eta})\)。若 s 超过该初球参数，(33) 已成立。否则 R16-S (4) 在该初面点给
\[
   x\cdot\theta\le (sv+|x|^2)/(v+s)+C r^{1-\sigma},
   \qquad s\ge v\sin^2\alpha/4-C' r^{1-\sigma}.
\]
因 \(v\alpha^2\gg r^{1-\sigma}+\log v\)，得 (33)。

另一情形 \(\alpha\le C v^{-\sigma/(1+\sigma)}\)，只须考虑 \(s=O(\log v+v\alpha^2)\)。令
\[
 \beta_-=\theta/(\cos\alpha)+\eta,\quad
 r=\max(\sqrt{2m_\eta v},\,v|\beta_-|/2)
\]
并在 \(\beta_-\) 方向取 y，若为零则任意。于是 \(s+r|\beta_-|+r^2/v\le C' r^{1-\sigma}\)。用 §5.2 的宽参数 (24) 和 §6 的粗角比较。在这里有限项 \(r^2/v\) 可以变大，(26) 的相对误差仍为 \(O(r^{-\epsilon})\)，因 \(V/v=O(r^{1/3-\sigma})\)，\(V|\beta_-|=O(r^{4/3-\sigma})\) 且 \(|X_\perp-y|\lesssim r^{1-\epsilon}\)。用没有经 y 的严格连接即得
\[
  U_{-,\eta}(s)+C_*\ge4m_\eta\log r+r|\beta_-|-r^2/v
                  -C r^{-\epsilon}(1+r|\beta_-|+r^2/v).
\]
这里 \(4m_\eta\log r\ge2m_\eta\log v-O(1)\)，
\(r|\beta_-|-r^2/v\ge v|\beta_-|^2/4-2m_\eta\)。因 \(U_{-,\eta}(s)=s+O(1+s^{1-\sigma})\)，得 (33)。子列二分涵盖所有情形。

若 \(s\le C\log v\)，(33) 迫使 \(\alpha=O(\sqrt{\log v/v})\)。在 \(r=\sqrt v\,x_b\) 时 (21) 成立，(22) 给 (34)。函数 \(4m_\eta\log x_b+b x_b-x_b^2\) 对 b 的导数是 \(x_b>0\)，故 b 为零时其值最小，即为 (32)。若 s 更大，先取固定 C 足够大，(32) 自动成立。两方向不同时，(33) 所需的 \(\alpha\to0\) 不可同时满足。这给全角结论。所有常数可对 \(\eta\) 一致采用。证毕。

### 7.1　实际无时序弧的过去端

给定初端远点 \(x\in\partial P\cap\Sigma\)，从 x 向过去沿任何留在 \(\partial P\) 的因果弧，直到其首次不再留在边界为止。设起球参数 R。全弧被限制在过去的同一真实外区，且
\[
     R\le v\le \exp\big((R+O(R^{1-\sigma}))/(2m_\eta)\big),
     \qquad s\le R.                                                            \tag{35}
\]
确实，最先可能碰到的内边为 \(s=A_-\)，但由 (32)，\(v\ge R\) 时该整面已在 \(L_P\)，不可能碰到。域内 \(s\) 非增、\(v\) 非减，直接用 (32) 即得上式，有限参数范围是原时空紧集。因此所有这些延长的过去端均在物理时空内。若 \(D(P)\) 含两点，上界可换为 \(C(P)R\)，而初频 1 的过去仿射长也为 \(O_P(R)\)。后一情形全段 \(s\gtrsim_P v\)，用 (10) 在固定比例外区或用重标光滑短时几何即可。没有假设 P 的边界整体光滑。

特别，取任意两个有向开过去及开未来，在同一端的初影均无界，则二者在该端**任意远初面上**相交。非对跖情形由两开半球有交，对跖情形用 (16)，同时适用于由两侧无限时距组成的子集。这排除了全时空无时序线上两个严格方向均有同一端无界初影的情况。对于只看到 P 的未来弱出口，(32)–(35) 并不能保证存在方向相反的弱出口。

## 8　长臂上直接测真频率，去掉 (35) 的指数级损失

本节只用 §7 的无界初影，既不要求实际 P 近似于某根规则光线的过去，也不要求给定的 \(\partial P\) 在任何点可微。若 \(D(P)\) 为单点，(35) 仍很弱。下文取得**无穷多个整环的同一上界**。

### 8.1　任意一根物理外区零线

采用 §1 标记，在一个时向的真实外区。从球参数 \(R_0\) 上的初点出发，沿任一外区零段，\(v\) 非减，s 非增，\(s\ge A\)；此处 \(R_0\) 可为任何充分大的数。以初片频率一计，沿用 (10) 的 \(a,c_3,E,Y\) 和仿射参。无需 (6) 就有
\[
  E=1+O(R_0^{-1/2+b}),\qquad
    \rho |Y|=\big(1+O(R_0^{-1/2+b})\big) R_0 |Y(0)|.                           \tag{36}
\]
证明用投影测地线方程。在 \(Y\ne0\) 处，
\[
 (\log |Y|)'=-a\chi(\widehat Y,\widehat Y)-c_3\underline\chi(\widehat Y,\widehat Y)
     -\frac{a c_3}{|Y|}\,
            g(\nabla_{e_4}e_3+\nabla_{e_3}e_4,\widehat Y).
\]
由于 \(\rho'=(a-\Omega^{-2}c_3)/2,\ 4ac_3=|Y|^2\)，及 \(\underline\chi+2\gamma/\rho=O(H/v)\)（用 \(\gamma\) 读范数），
\[
 |(\log(\rho|Y|))'|+|(\log E)'|
 \lesssim v^{-1-\sigma}a+v^{-1}H(s,v)(c_3+|Y|).
\]
E 项直接将 \(e_4+e_3/4\) 的协变导数与 k 两次配对，用 \(\chi+\underline\chi/4\) 中平直迹相消，不需球度量 \(C^1\) 界。若 \(Y=0\)，按径向零线处理。右边前两项积分 \(O(R_0^{-\sigma})\)，最后一项至多
\[
 C\left(\int_A^{R_0} s^{-2\sigma-2b}ds\right)^{1/2}
  \left(\int_{R_0}^\infty v^{-2+2b}dv\right)^{1/2}
 \lesssim R_0^{-1/2+b}.
\]
这证明 (36)。

故对 \(v\ge C_3 R_0\)，有 \(a\asymp1,\ c_3=O(R_0^2/v^2)\)。确实先令 \(v\ge C_4R_0\) 后 \(|Y|\ll E\)，此时 \(a,c_3\) 之一必须小，二者不能互换。若 \(c_3\gtrsim1\)，继续至 \(2 C_4 R_0\) 就将违背 s 的总预算。取 \(C_3=2 C_4\) 即可。特别地，后续至任意更大 v 或无穷远，s 的落差和球角差都满足
\[
              \Delta s\le C R_0^2/v,\qquad
              d_q(\omega,\omega_{\rm later})
                        \le C(R_0/v+v^{-\sigma}).                             \tag{37}
\]
频率也说明任一有限外区零段的仿射长度与比较 t 的跨度可比。

### 8.2　两种外端发射读数的比较

在过去外区用相应的过去向记号 \(p\ll_- b\)，即 \(b\ll p\) 按原时间。记 \(\zeta_{s,\theta}\) 为过去方向完整线，有限事件 \((s,L,\theta)\) 中 \(\theta\) 仍取**末角**。给定原片初点 p，球参至多 \(R\)，以及一个作为已知目标的有限事件 \((s,L,\theta)\) 或整条线 \(L=\infty\)。要求 p 对有限目标按过去向因果可达，或对无限目标严格可达。拟用 \((s',L',\theta')\) 替代，也允许其为无限目标。置
\[
 \alpha=d_q(\theta,\theta'),\quad
 M=\min(L,L'),\qquad
 J=R^2/M+R\alpha+R^{1-2\sigma}.
\]
在 \(M\ge C_5 R,\ \alpha\le c_5\) 时，若
\[
                          A_-\le s'<s-C_6 J,                                  \tag{38}
\]
则 p 严格可达替代目标。常数只依外区，特别不依 \(s/R\)。

**证明。** 先把已知到达换成实际零段。无限目标可取在线上任意充分晚的有限点。固定其 v 和该处入射标号，沿同一入射母线取因果可达的最大 s，至少为给定 s。整体双曲及封闭有限参数给取得，到达不能为严格类时，否则 s 可增大。若最大值达到 p 的初球参数，因果性会强制沿恒 s 的出射线，也为零段。取这样一根实际零测地线，适用 (36)–(37)。该初点必在同一 AF 端，且球参至少 s。令
\[
           T=\tfrac14\min(M,R/\alpha,R^2\cdot R^{2\sigma-1}) .
\]
零分母按无穷处理，若 M 用到了无限目标的末值，取实现原到达的实际事件在 \(4T\) 以后。按 \(C_5,c_5\) 的选择 \(T\ge C_3 R\)。在 \(v=T\) 处的该零线事件有球标 \(s_T\ge s\)，且至替代末角的距离不超过
\(C(\alpha+R/T+T^{-\sigma})\)。由 R16-S (4) 的角余量，从该事件到替代目标的可用角半径至少
\[
                 c\sqrt{(s_T-s')/T}-C T^{-\sigma},
\]
因为 \(L'\ge4T\)。而
\(T(\alpha+R/T+T^{-\sigma})^2\lesssim J\)。故 (38) 取 \(C_6\) 大即有严格可达。证毕。

### 8.3　无穷多个统一半径

以同一端的 \(\eta\in D(P)\) 固定参考角 \(-\eta\)。定义
\[
  H_0(R)=\sup\{s\ge A_-:\ p\ll_- \zeta_{s,-\eta},\
       p\in\bar P\cap\Sigma,\ p\text{ 在所取端的球参至多 }R\}.
\]
充分大 R 时
\[
                     c\log R\ \le H_0(R)\le R.                                \tag{39}
\]
上界为外区依赖性。下界在 (22) 中两侧取完整线、对跖、\(r=R/2\)，固定未来起球，令 \(U_-=3m_\eta\log R\)，用 (16) 得一实际交叠初点。该点的初球参数为 \(R/2+o(R)\)。

**定理 5。** 对每一个上节的 P，存在有限 \(C_P\) 和无穷多个 \(R=2^j\)，满足以下性质。若 \(b=(s,L,\theta)\) 是同一端过去外区内 \(b\notin P\) 的事件，且
\[
                      b\le p,\qquad
          p\in\bar P\cap\Sigma,\quad\text{初球参至多 }R ,
\]
则
\[
                            L\le C_P R^2\log R.                                 \tag{40}
\]
因而这批尺度上 \(\partial P\) 的**全部**相应实际过去弧都在同一界内，实际初频一的过去仿射长亦为 \(O_P(R^2\log R)\)。与 (35) 不同，此结论只沿无穷多个尺度。

**证明。** 若有上列配对且 \(L\ge R^2\)，则 \(s\le R\)，(32) 给 \(s\gtrsim\log L\)，(33) 给 \(\alpha=d_q(\theta,-\eta)\lesssim\sqrt{s/L}\)。用 (38) 将 \(b\le p\) 换为同一 p 对参考无限线的严格可达，反向再对 \(H_0(2R)\) 定义中的每个 p 变换目标。后一种变换不可能给严格到达 b，因为 \(b\notin P\)，而 \(I^-(\bar P)\subset P\)。从而
\[
 s-C J_R\le H_0(R)\le H_0(2R)\le s+C J_R,
 \quad J_R=R^2/L+R\sqrt{s/L}+R^{1-2\sigma}.                                   \tag{41}
\]
第一式对足够大 R 有足够的固定下限余量，因 \(J_R=o(s)\)。开不等号可送极限。特别
\[
 \sqrt{H_0(2R)}-\sqrt{H_0(R)}
        \le C(R/\sqrt L+R^{1-2\sigma}).
\]
若从某个 j 起每个 \(R=2^j\) 都有一对违反 (40)，则求和至 N，
\(\sqrt{H_0(2^N)}\le O(1)+C' C_P^{-1/2}\sqrt N\)，取 \(C_P\) 大与 (39) 冲突。因此 (40) 在无穷多整环成立。对边界弧的结论用 §7.1 保其在外区及 (36) 的频率界。这里 \(\bar P\) 不能在 (41) 中被任意更大的过去集替换。

## 9　两项加强

### 9.1　全程保留原 X 的幂次

(36) 的误差可全部提高至 \(O(R_0^{-\sigma})\)，还可同时得到
\[
                          |p(v)-p(0)|\lesssim R_0^{-\sigma}.                   \tag{42}
\]
这里 p 用 (10) 的三维单位方向，与 §8 的初点符号无关。对方向项，(10) 在一般外区仍成立，因为 (1) 之前的积分给
\(C^1\) 误差 \(O(v^{-\sigma}(v/s)^{\sigma+\beta_1-1})=O(H)\)。除最后一项外，(10) 的系数积分已为 \(O(R_0^{-\sigma})\)。

记 \(j_0=R_0|Y(0)|\)。由粗版 (36)，\(|Y|\asymp j_0/v\)，非径向时还给 \(c_3\gtrsim j_0^2/v^2\)。若 \(j_0\le c_7 R_0\)，固定 \(c_7>0\) 充分小，则 \(c_3\asymp1\) 或 \(a\asymp1\) 的支全程不能互换。前者直接用 \(|Y|\lesssim c_3\) 即可。后者 \(-ds/dv\lesssim j_0^2/v^2\)，故 \(s\ge R_0/2\)；用 \(j_0\int_{R_0}^\infty H v^{-2}dv\lesssim R_0^{-\sigma}\) 即可。

于是设 \(j_0\asymp R_0\)，末端参数 \(v_*\)。先取 \(v_*\le 2 C_3 R_0\)，因 \(|Y|/v\lesssim c_3/j_0\)，
\[
       \int H|Y|\,d\lambda/v \lesssim j_0^{-1}
                    R_0^b\int_0^{R_0}s^{-\sigma-b}ds
                         \lesssim R_0^{-\sigma}.
\]
若 \(v_*>2 C_3 R_0\)，最后半段用 (37) 的 \(\Delta s\lesssim R_0^2/v_*\)，同理该段积分至多
\[
 C j_0^{-1}v_*^b(R_0^2/v_*)^{1-\sigma-b}
                 \lesssim R_0^{-\sigma}.
\]
在 \(v\le v_*/2\) 上，从 v 到 \(2v\) 积分 \(c_3\gtrsim j_0^2/v^2,\ a\lesssim 1\) 得 \(s\gtrsim R_0^2/v\)。在 \(v\le C_3 R_0\) 的部分直接用前面有限区间界；再往后用 \(a\asymp1\)，余项至多
\[
   C R_0^{1-2\sigma-2b}\int_{R_0}^\infty v^{-2+\sigma+2b}dv
          \lesssim R_0^{-\sigma}.
\]
这给 (42) 及 (36) 的加强。这里角动量只测屏切模 \(\rho|Y|\)，未假定旋转 Killing 场。直接的实测后果是，若 \(\partial P\) 中的过去线从球参 R 一直延至 \(v=L\gg R\)，则其向过去的初向与 \(-\eta\) 的夹角为
\[
               O(R^{-\sigma}+\sqrt{R/L}).
\]
由 (33) 控制 \(v=L\) 处的末角，用 (37) 和 \(|Y|\lesssim R/L\) 换为该处方向，最后用 (42)。有 \(s(L)\ll R\) 时，第二项还可换成 \(R/L+\sqrt{s(L)/L}\)。

### 9.2　所有半径的一条求和约束

取 \(R_j=2^j\)。设 \(L_j\) 为定理 5 在 \(R_j\) 所考察的全部实际配对的 L 上确界，并与 \(R_j\) 取最大值，无配对时即为 \(R_j\)。有限性由 (35) 同证。存在只依赖给定端、P 的 \(c>0\) 使
\[
          \sum_{j=j_0}^{N}\frac{R_j^2}{L_j}\ge c\log N-O(1)
                    \qquad(N\to\infty).                                      \tag{43}
\]
更直接的式子是
\[
       \sqrt{H_0(2R_j)}-\sqrt{H_0(R_j)}
                \le C(R_j/\sqrt{L_j}+R_j^{1-2\sigma}).                         \tag{44}
\]
为证，令 \(R=R_j\)，先取任一实际 L 接近 \(L_j\)。若 \(L\le C_8R\)，由 (39) 足够。若 \(L\ge C_8 R\)，可令 \(C_8\) 足够大使 \(\alpha\le c_5\) 及 \(\alpha\lesssim\sqrt{s/L}\) 一致成立。这可以用 §7 对小角的子列论证，也可直接用 (33) 的反设子列。若 \(s\gg R^2/L\) 以足够大的固定倍数理解，原证 (41) 不变。其余情形用 (38) 得到 (41) 的上界，已足够给 \(H_0(2R)\lesssim R^2/L\)，因为 (32) 给 \(s\gtrsim\log L\)。得 (44)。求和后由 (39) 得
\(\sum_{j=j_0}^n R_j/\sqrt{L_j}\ge c'\sqrt n-O(1)\)。乘 \(j^{-1/2}\) 分部求和给 \(\sum_{j=j_0}^{N}R_j/\sqrt{jL_j}\gtrsim\log N\)，再用 Cauchy 即 (43)。没有把无穷多个好尺度默认为每个尺度都好。

## 10　由真实出射面上的角范围判定二次尺度

选 \(A_+\) 足够大，使 P 的一个固定原片点在该端 \(s=A_+\) 初球以内，并有 §7 的包含。用未来外区面 \(C_{A_+}\) 上**实际在 P 内**的点，置
\[
 \begin{split}
 \mathcal B&=\limsup_{\substack{(A_+,V,\theta)\in P\\ V\to\infty}}
                         \sqrt V\,d_q(\theta,\eta),\\
 \mathcal H(R)&=U_{-,\eta}(H_0(R)).
 \end{split}
\]
角 \(\theta\) 仍用所在出射线的无穷远角。与换用实际入射角相比，\(\sqrt V\) 乘的误差为 \(O(V^{1/2-\sigma})\)。让 \(L_*(R)\) 表示定理 5 全配对的 L 上确界与 R 的较大者。

**定理 6。** 有恒等式，允许两边无穷，
\[
       \boxed{\ \limsup_{R\to\infty}
           \big(\mathcal H(R)-4m_\eta\log R+C_*(\eta)\big)=\mathcal B^2/4 .\ }   \tag{45}
\]
总有
\[
       L_*(R)\le C \exp\!\big(\mathcal H(R)/(2m_\eta)\big).                    \tag{46}
\]
若 \(\mathcal B<\infty\)，则
\[
                              L_*(R)\asymp R^2.                                \tag{47}
\]
尤其在此角范围内，是每个大尺度都有真过去弧的二次上、下界，不限于 (40) 的子列。

### 10.1　从初面换到实际光面

有向性给出以下简便的换法。任一充分远的 \(p\in P\cap\Sigma\) 都可严格到达 \(P\cap C_{A_+}\) 的某处。将它同固定内点接到 P 内的共同严格未来，后者不可能仍在该外区，故须横过该面。不能从无限 v 离开，因每个有限终点的初影紧。对 \(p\in\bar P\cap\Sigma\)，取 \(P\cap\Sigma\) 中趋近 p 的列即可。确实取 P 中趋近 p 的点，若在初面以前则用有向性将其接到初面以后，第一过初点仍趋 p，若在初面以后则沿局部类时线回到初面。对 \(p\ll_-\zeta\) 的严格关系，以上替换全部保留。因此 \(\mathcal H\) 作上界时允许把原球参上限从 R 增至 \(R+o(1)\)，并要求 p 还严格到达 \(C_{A_+}\) 上的真实目标。作下界时，接上任一这样的真实目标即可保证 \(p\in P\)。

### 10.2　(45) 的上界

设 \(\mathcal B<\infty\)。为上界只需取 \(R\to\infty\) 和趋近上确界的配对。由 (39)，所选 s 趋向无穷，实际过初球参 \(v_0\ge s\to\infty\)，故未来目标的 \(V\to\infty\)。取 \(L_+=V,L_-=\infty,\ \beta_-=0\)，则 \(|\beta_+|\lesssim V^{-1/2}\)。用 §5.2 的 (27) 及 (22) 得
\[
 U_{-,\eta}(s)\le4m_\eta\log r-C_*+\beta_+\cdot y-r^2/V+o(1)
             \le4m_\eta\log R-C_*+V|\beta_+|^2/4+o(1).
\]
此处 \(r\le R+o(R)\)。§5.2 起首所列 \(U_++U_-=O(\log(1/D))\) 的便利范围在这里不必先知，因其证明先从实际过初点得 \(A'_++A'_-\lesssim r^{1-\sigma}\) 再得 (27)，整个过程没有使用该便利范围。以下同样。由于 \(V|\beta_+|^2=Vd_q(\theta,\eta)^2+o(1)\)，上界成立。

### 10.3　(45) 的下界

\(\mathcal B=0\) 时直接在 (22) 用两侧无限线，\(r\to\infty\)，取 \(U_-=4m_\eta\log r-C_*-\delta\)。任意固定 \(\delta>0\) 均有实际交叠初点，球参 \(R=r+o(r)\)。令 \(\delta\downarrow0\) 即可。若 \(0<\mathcal B<\infty\)，取达到上极限的真实目标，在 \(\beta_+\) 方向取
\(r=V|\beta_+|/2\)。此时 \(r\asymp\sqrt V\)，(21) 有效。取
\(U_-=4m_\eta\log r-C_*+V|\beta_+|^2/4-\delta\) 即得同样严格交叠，令 \(\delta\downarrow0\)。

若 \(\mathcal B=\infty\)，取 \(\sqrt V\,d_q(\theta,\eta)\to\infty\) 的列。若角不趋零，取子列在两方向 \(\theta,-\eta\) 的角平分线上半径 \(\sqrt V\) 的初点，R16-S (4) 允许 \(U_-\) 比 \(4m_\eta\log\sqrt V\) 多任意固定量。角趋零时，置 \(r=\sqrt V\)，在 \(\beta_+\) 方向取 y。若 \(r|\beta_+|=O(r^{1-\sigma})\)，§6 的 (31) 所用双侧粗比较表明 (23) 的负值超过 \(C r^{-\epsilon}(1+r|\beta_+|)\) 就可严格连通。故同样允许任意固定增量，因为 \(r|\beta_+|\to\infty\)。若按子列 \(r|\beta_+|/r^{1-\sigma}\to\infty\)，直接选 \(z=-K r^{1-\sigma}\) 由 R16-S (4) 对两侧取充分条件，仍有相同的结论。各情形所得初点球参均为 \(r+o(r)\)。得证。

### 10.4　由 \(\mathcal H\) 控制每个尺度的全部过去弧

由 §10.3 取两侧无限线，实际对所有大 R 有
\(\mathcal H(R)\ge4m_\eta\log R-C\)。可先取 \(r=R/2\)。于是 (46) 只须考虑 \(L\ge R^2\) 的配对。对此 \(\alpha=d_q(\theta,-\eta)=o(1)\)，由 (32)–(34) 有
\[
          U_{-,\eta}(s)\ge 2m_\eta\log L+cL\alpha^2-C.                         \tag{48}
\]
实际的 \(b\notin P\) 也不在 \(L_P\)。当 \(s\le C_9\log L\) 时 (34) 右侧的 b 函数在最小值之外至少增长 \(b^2/4\)，由导数 \(x_b\ge b/2\)。当 \(s>C_9\log L\) 时用 \(L\alpha^2\lesssim s,\ U_{-,\eta}(s)\sim s\)，先取 \(C_9\) 足够大后选 c。另一方面 (38) 给
\(U_{-,\eta}(s)\le\mathcal H(R)+C(1+R\alpha)\)。将 \(CR\alpha\) 吸收入 (48) 的二次项及 \(O(R^2/L)\) 得 (46)。(45) 与 (46) 已证明 (47) 上界。

### 10.5　真边界上有对应的长段

若 \(\mathcal B<\infty\)，固定任意充分大的过去侧 \(v=L\)，取固定**入射**角标 \(-\eta\)，变 s。按 (32) 该线上已有
\(U_{-,\eta}(s)<2m_\eta\log L-C\) 的整段在 P。反过来，同线上若 \(b\in P\) 且 \(U_{-,\eta}(s)\ge2m_\eta\log L-C\)，则用固定内点和 b 取 P 内共同严格未来。因 s 趋无穷，连接先过外端初片，再过未来 \(C_{A_+}\)，得真目标 \((A_+,V,\theta)\in P\)。令 \(D=1/L+1/V\)。其两侧角偏差分别为 \(O(L^{-\sigma})\)、\(O(V^{-1/2})\)，有 \(L,V\to\infty\)。如 §10.2 先用 (27) 再用 (22)，得
\[
        2m_\eta\log L-C
              \le U_{-,\eta}(s)
              \le 4m_\eta\log r+C+C\sqrt D r-D r^2.                            \tag{49}
\]
因此 \(D\asymp L^{-1},\ r\asymp\sqrt L,\ U_{-,\eta}(s)\le 2m_\eta\log L+C'\)。这是将 \(4m_\eta\log r\) 写为 \(2m_\eta\log(1/D)+4m_\eta\log(r\sqrt D)\)，余函数在 0 及无穷远皆趋负无穷。特别该入射线上 P 的 s 分界为真实内点，且 \(U_{-,\eta}(s_*)=2m_\eta\log L+O(1)\)。

对固定 L 取 P 内相应点趋分界 \(b_*\)。上面连接的初点都在固定紧集 \(c\sqrt L\le |x|\le C\sqrt L\)，故可取极限 p。由原整体双曲性 \(b_*\le p\)，\(p\in\bar P\)。因 \(b_*\notin P\)，全段必须在 \(\partial P\)，为真实无时序零段，且 (36) 给初频一的仿射长度 \(\asymp L\)。选 \(L=c'R^2\)，\(c'\) 充分小，使初球参不超过 R，得 (47) 下界。此段是原 P 的边界弧，未假设 P 本身就是某条完整外区线的过去。

## 11　同一接收者、同一发射事件，强迫两条真首达轴

本节是对弱出口接收者的用途。只用上节 \(\mathcal B<\infty\) 这一支，允许无对称和整个时空已有其他割点。与 [主攻 R16-S §9](../OP56-025-GPT标准轮-20261227/R16-S.md) 的未来单臂发射不同，取**真实过去外区**的发射事件，靠跨初片的两个实际外臂选出不得不分开的多像。

**定理 7。** 令 \(\gamma\) 为向未来无物理终点的光滑类时接收者，或非平凡的未来不可延零测地接收者，\(P=I^-(\gamma)\) 在某端的初影无界。取 \(A_\pm,\eta,\mathcal B\) 如 §10，假设 \(\mathcal B<\infty\)，且在非平直分支。可将接收者的初参数往后略取，以便该内核点在接收者初始事件的严格过去。对每个充分大的 \(T\)，存在同一个发射事件 \(b_-\) 及接收者上的同一个事件 \(q_T\)，具有下列性质。

1. \(b_-\) 在真实过去外区 \(v=T^2,\ U_{-,\eta}(s)=4m_\eta\log T-C_{10}\)，角距 \(-\eta\) 为 \(O(1/T)\)。\(q_T\) 是 \(b_-\) 对 \(\gamma\) 的首达，随 \(T\to\infty\) 趋接收者参数上端。\(C_{10}\) 为充分大的固定常数。
2. 至少有两条实际零测地线从 \(b_-\) 到 \(q_T\)，均无内割。其初面过点 \(x_1,x_2\) 满足
\[
       |x_i|\asymp T,\qquad |x_1-x_2|\ge cT .
                                                                                \tag{50}
\]
它们的未来外区段均一直行至 \(v\ge c T^2\) 才过 \(C_{A_+}\)。各以初片频率 1 计，两个外臂的频率都是 \(1+O(T^{-\sigma})\)（读 (10) 的 E），从 \(b_-\) 至初片的仿射长 \(\asymp T^2\)，从初片至 \(C_{A_+}\) 的仿射长至少 \(c T^2\)。在 \(b_-\) 的天球夹角至少 \(c/T\)。不预设最后在 \(q_T\) 的角分离量。
3. \(q_T\) 有至少一个这样的同源末端分岔。没有将它写成同一固定光线有无穷多个割点，也没有把无内割延长到末点之后。

### 11.1　角盘上所有真实首达

令 \(\xi\in\eta^\perp,\ |\xi|\le K_0\)，先任取固定大 \(K_0\)。按第一项给的 s、v，取入射角标
\[
           \omega=\frac{-\eta+\xi/T}{|-\eta+\xi/T|}.
\]
对应末角的 \(\beta_-\) 满足 \(T\beta_-=\xi+o(1)\)，统一于每一固定盘。由 (32)，先按本底取 \(C_{10}\)，独立于 \(K_0\)，使全盘皆在 P。故对每个点有最早因果命中。若有命中保持在接收者某个固定的紧前缀内，则下面的初片过点被限制在紧集，与 \(s\to\infty\) 矛盾。故首达皆趋晚，且与 \(b_-\) 零相关。末向若与零接收者平行，测地线唯一性迫使命中以前的一段也是接收者，特别能反推到该接收者已选初始事件，矛盾。任意稍晚参数因此都严格可达。此处用闭因果及开时序也给首达参数 \(\ell_T(\xi)\) 连续。

每条实际首达轴经过初片 x 后，须在 \(P\) 或 \(\bar P\) 中跨过 \(C_{A_+}\)，记交点 u 的 v 为 V。对类时接收者，u 严格在稍后接收点的过去，零接收者由非平行也有同一结论，故 \(u\in P\)。\(V\ge |x|(1+o(1))\to\infty\)。于是 \(|\beta_+|\lesssim V^{-1/2}\)。用 §10.5 的 (49)，现在右侧的线性项常数还可依赖 \(K_0\)，可得
\[
           |x|\asymp_{K_0}T,\qquad V\gtrsim_{K_0} T^2,\qquad
                    z=O(|x|^{1-\sigma}).                                      \tag{51}
\]
实际上 (49) 使用的 \(D=1/V+1/T^2\)，\(|\beta_-|\le C_{K_0}/T\)，仍符合 §5.2 的条件。u 与 \(b_-\) 没有时序关系，否则 \(q_T\) 也可严格到达。因此 (23) 的主值在实际横位 y 处趋零，在任一固定比例横位处至少为 \(-o(1)\)。

记
\[
 \rho_0=|y|/T,\qquad n_y=y/|y|,\qquad \lambda=T/\sqrt V,\qquad
                            d=\sqrt V\,\beta_+.
\]
注意 \(|d|\le C_{11}\) 可独立于 \(K_0\)，只须 T 取大。由上述取等及水平最小性（在相邻固定比例的小位移上用 (22)，也可直接用 (30) 的证明），
\[
\begin{split}
 0&=C_*-C_{10}-4m_\eta\log\rho_0
        +(1+\lambda^2)\rho_0^2-(\xi+\lambda d)\cdot \rho_0 n_y+o(1),\\
 \xi+\lambda d&=\big(2(1+\lambda^2)\rho_0-4m_\eta/\rho_0\big)n_y+o(1).
                                                                                \tag{52}
\end{split}
\]
两式误差在每个固定盘中一致。特别有
\[
        (1+\lambda^2)\rho_0^2
               = C_*-C_{10}+4m_\eta-4m_\eta\log\rho_0+o(1).                    \tag{53}
\]

### 11.2　全部极大支在大圆上的同号

可选固定 \(K_0\) 充分大，使在 \(|\xi|=K_0\) 的**每条**实际首达轴上
\[
                             \xi\cdot n_y\ge c_{K_0}>0.                        \tag{54}
\]
若不然，在足够大的固定圆上可取极限支满足 \(\xi\cdot n_y\le0\) 及精确 (52)、(53)，参数紧性由 (51)。点乘 (52) 第二行即得
\[
          2(1+\lambda^2)\rho_0^2
              \le4m_\eta+C_{11}\lambda\rho_0 .
\]
故 \((1+\lambda^2)\rho_0^2\) 有独立于圆半径的上界。由 (53) 得 \(\rho_0\) 统一离零，再得 \(\lambda,\rho_0,\rho_0^{-1}\) 的统一上界，代回 (52) 强制 \(|\xi|\) 有固定上界，矛盾。故可一次固定所需圆。

### 11.3　角导方向由真实角动量读出

用过去向实际光向 \(k_-\)，在初片以频率 1 归一。对常向量 \(w\in\mathbb R^3\) 取球面旋转场 \(Z_w=w\times\omega\)，在双零坐标沿 s、v 保持同样角表达，记
\(w\cdot J=g(k_-,Z_w)\)。全段
\[
                         J(b_-)=\eta\times y+o(T).                             \tag{55}
\]
验证如下。在初面，(42)、(37) 及 (51) 给过去空间方向 \(-\eta+o(1)\)，故 \(J_{\rm init}=x\times(-\eta)+o(T)\)。沿线
\((w\cdot J)'=\tfrac12(\mathcal L_{Z_w}g)(k_-,k_-)\)。对 \(|w|\le1\)，用 \(\partial_\omega\log\Omega\)、(1) 前按 s 的 \(C^1\) 界、\(Z_w\) 保 q 及 \(\|B\|_{C^1}\) 有
\[
                  |J'|\lesssim H c_3+v^{-\sigma}|Y|\,a .
\]
确实球度量项是 \(O(H)|Y|^2\)，lapse 项是 \(O(H)a c_3\)，移位项为 \(O(v^{-\sigma}|Y|a)\)。(36) 给 \(a\lesssim1\)，故全积分至多
\(C(T^{2b}T^{1-\sigma-b}+T^{2-2\sigma})=o(T)\)。证得 (55)。这一步用的是变分恒等式，不要求旋转场保持真实度量。

对任意 \(\xi\) 处的单位变动 h，\(D_\xi\omega(h)=h/T+O_{K_0}(T^{-2})\)。若 \(k=-k_-\) 为首达未来光向，则
\[
              g(k,D_\xi b_-(h))=\rho_0 n_y\cdot h+o(1).                        \tag{56}
\]
因 \(w=\omega\times D_\xi\omega(h)\) 满足 \(w\times\omega=D_\xi\omega(h)\)，由 (55) 得正号。误差为真实分子误差，无须预先估计接收频率。

### 11.4　在同一对物理点取两条分开的线

在每个固定 T 的角盘局部，首达参数是局部 Lipschitz 的。沿 h 的右方向导数为所有活动轴下式的最小值，
\[
              -\,\frac{g(k,D_\xi b_-(h))}{-g(k,\dot\gamma)}.                    \tag{57}
\]
简述含末端共轭时的理由。固定一条活动轴，在开段内切成有限多个短凸法邻域段，中继点各放一根局部类时线，用每段的零间隔方程解下一中继读数，最后用接收者本身。末端非平行保证可解，得到实际因果路径给的光滑上支撑，微分按各段光向收缩传递即 (57)。对固定 T 的局部紧初末集，活动轴紧，规范频率和终端横穿有界且离零，对邻近活动支可在相同中继图内移动中心，支撑半径和二阶界局部统一。从本点的各上支撑得上方向界，从移动端的活动支反推并取极限得同一下界。无须把重合轴变成唯一的光滑到达函数。

由 (54)、(56)、(57)，角盘的边界上向内的右方向导数严格正，故全盘最大值取在内部。此时全部活动轴的 (57) 的凸包包含零，否则有共同严格正的方向。因此对应的 (56) 分子向量的凸包也含零，分母皆为正。由 (51)、(56)，这些分子模有共同正下界。可在这些真实活动轴中选两根，分子夹角至少 \(\pi/2\)，故其 \(y/T\) 相隔固定正距离，得 (50)。在 \(b_-\) 的单位角变化所对应物理长度 \(\asymp T\)，(56) 和各初频为一时 \(E(b_-)=1+o(1)\) 给天球角距 \(\gtrsim1/T\)。两臂仿射量用 (36)、(42)。证毕。

### 11.5　同一对点中至少一根有大末频

定理 7 允许把发射截面微调一个参数
\[
           U_{-,\eta}(s)=4m_\eta\log T-C_{10}+\tau,\quad |\tau|\le1 .
\]
若接收者的单位固有时或规定的仿射参数上端 \(\ell_*<\infty\)，置
\(d_T=\sup_{\tau,\xi}(\ell_*-\ell_T(\tau,\xi))\)。有 \(d_T\to0\)；对每个充分大的 T，可以在该族同一对首达点中要求 (50) 的两根之一满足
\[
                        -g(k,\dot\gamma)\ge c/d_T.                              \tag{58}
\]
不要求选定的角极大点随 \(\tau\) 连续。取 \(C_{10}\) 时先给 (32) 留 2 的余量，再选 K，定理 7 中的估计对全部 \(\tau\) 一致。全体最早命中趋晚由 (51) 和固定前缀的初影紧性。令 \(M_T(\tau)=\max_\xi\ell_T(\tau,\xi)\)。对固定 T 在此紧集参数上有 Lipschitz 性，且 M 非减，因为 s 增大是沿同一入射角的未来零向移动。取 M 的可微点使 \(0\le M_T'(\tau)\le d_T\)。

在任何此时的角极大点，将 (57) 的右方向导数论证改在 \((\tau,\xi)\) 三个变量中用。因 \(\ell_T(\tau,\xi)-M_T(\tau)\) 在这里取最大值，得某组活动支与非负权 \(\lambda_i\)，\(\sum_i\lambda_i=1\)，满足
\[
   \sum_i\frac{\lambda_i}{Z_i}(\rho_i n_i+o(1))=0,\qquad
   \sum_i\frac{\lambda_i}{Z_i}(1+o(1))=M_T'(\tau),\qquad
                   Z_i=-g(k_i,\dot\gamma).
\]
第二式分子的符号及系数由
\(\partial_\tau b_-=-\Omega^2 e_3/m_-(s,-\eta)\)，
\(-g(k_i,\partial_\tau b_-)=2a_i\Omega^2/m_-(s,-\eta)=1+o(1)\)。
因这里 \(s\to\infty\)，且 (36)–(37) 给 \(a_i=2+o(1)\)。第二式至少给一根权为正的活动轴满足 (58)。将第一式与这根的角分子点乘，另有正权活动轴同它成钝角或直角。二者仍有 (50)。这一步只能给一根的末频下界，权和频率可能相关。

### 11.6　加强。两条轴在接收以前的同一未来光面上仍分开

对定理 7 和 §11.5 选 \(C_{10}\) 再大一个固定量，并在此之后取 \(K_0\)。在 \(A_+\) 下方留一个固定的 \(\Delta A>0\)，使 \(C_{A_+-\Delta A}\) 仍为真实外区面，且同一接收者的固定早内点在该初球以内。这可从一开始选定。如果已知某个 \(A_+\) 上的 \(\mathcal B\) 有限，改用略大的起球仍成立。确实每个较大起球上 P 内足够晚的点，按 §10.1 的有向性论证可接到原起球光面，对两面间的固定 s 差应用 R16-S (4)，从 v 至任意 \(V\ge v\) 的角差至多 \(C/\sqrt v\)。

每个真实活动轴在 \(C_{A_+}\) 交点 u 的 \(V\) 均有上、下界 \(V\asymp T^2\)，且所选同源双轴的交角标满足
\[
       d_q(\theta_{+,1},\theta_{+,2})\ge c/T.                                  \tag{59}
\]
这两个角标可以都换成实际入射角标。结论也适用于选出 (58) 的同一对轴。

先由 (31) 取 \(-y\) 和原 y 比较，或用定理 3 的最后一项，得
\((1+\lambda^2)\rho_0^2\ge 2m_\eta-o(1)\)。
定理 3 原取 \(\eta=\eta_+'\)，这里只相差 \(O(1/T)\)，对质量项和 \(|y|/T\) 只改 \(o(1)\)。于是 (53) 给
\[
         4m_\eta\log\rho_0\le C_*-C_{10}+2m_\eta+1+o(1),
\]
已含 §11.5 的参数余量。先令 \(C_{10}\) 足够大，使每一活动支的 \(\rho_0^2\le m_\eta\)，再按上述顺序选 K。得 \(\lambda\ge c>0\)，故 \(V\lesssim T^2\)。

还可在同一条真实首达轴上继续至 \(C_{A_+-\Delta A}\)，过面参数记作 \(V'\)。全段仍无时序，因已在首达 q 以前，且固定内点排除 q 仍在较小起球外。由 (36)–(37) 证明中的微分式，
\[
       -ds/dv\lesssim T^2/v^2\quad(v\ge V),\qquad
       T^2(1/V-1/V')\gtrsim\Delta A .
\]
在 \(b_-\) 至第二交点的**同一根**无时序段上用 (30)，终方向只变 \(O(1/T)\)，由 R16-S (4) 或 (37) 即知。故
\[
             (1+\lambda^2)\rho_0^2
              \ge 2m_\eta+c,\qquad c>0,                                      \tag{60}
\]
这里使用 (51) 里 \(\rho_0\) 的正下界。这是第一交面上的严格余量。于是 (52) 第二行对每个活动轴改写为
\(\xi+T\beta_+=a_* n_y+o(1)\)，其中 \(a_*\ge c'>0\)。
选取的两根的 \(n_y\) 夹角至少 \(\pi/2-o(1)\)，相减即 (59)。实际入射角与末角的误差 \(O(V^{-\sigma})=o(1/T)\)。本节没有假设共同接收端附近保持角分离。

### 11.7　和本轮主攻实测窗的连接

若采用 [主攻 R16-S §7 定理 11](../OP56-025-GPT标准轮-20261227/R16-S.md) 的原 \(X\) 剩余集输入，在该定理的每个充分大的成功尺度 N，可对上述两根轴同时读数。选固定小 \(\kappa>0\) 使 \(4\kappa<\inf V_i/T^2\)，再按 \(T=\sqrt{N/\kappa}\) 用定理 7。两根均在未来真实外区横过 \(2N\le v\le4N\)，该窗中
\[
             A_+\le s\le A_++C T^2/N,\qquad dv/d\lambda=2+o(1)
\]
由 (36)、(37)、(42) 及初频 1 即得。因而该稿 (27) 成立，两根在同窗均有该稿 (29)、(30)，特别各自的实屏潮汐原函数离常矩阵的平方积分均至少 \(c b_N^2 N^{-1-2\sigma}\)，其中 \(b_N\) 用该稿的真实振幅。仍可保留同一个发射点、同一个接收点、(50)、(58)、(59)。只在这一段引入泛型性，定理 7 的几何部分本身未用泛型性。

## 12　断点

本轮由企图隔开两侧加速视界的反面候选转为远端几何。按 R4-A 的真空短臂积分、主攻 R15-I 的 Shen 外区估计、R16-S 的实际角比较等上游所得，未独立复核上游全文。没有构造任何在原非对称全空间中非贫乏的可延拓族。正面上，(58) 的频移没有足够的绝对速率，也没有从 (59) 把分离保持到最后的接收天球。两根零线分开后在末端首次重合，允许出现于普通光滑时空。单独有此情形不会排除弱延拓。还缺消除上游传播中抵消的论证，且 \(\mathcal B=\infty\) 与紧初影均不由 §§10–11 的有限角范围涵盖。未将任何局部结果认作原题全拓扑、双时向 Baire 结论。
