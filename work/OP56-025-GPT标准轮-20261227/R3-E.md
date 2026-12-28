# R3 E　从潮汐端线到同步区，第一层障碍

主攻自 2026-12-27 03:29:03 UTC。初始拓扑 X、延拓正则性和量词依本组 R1 全局审视。S 指定 6.3 high fast，未自行调整。以下为本轮自己的稿件。需要审查的是 R2-E §§7–11 与 R2-L §11 一旦成立，何种机制能把 (59) 推到有正半径的同步区。先实测最自然的填孔猜想。时钟间隔按负责人新约定计。

## 1　一个真空多点聚焦构造

**命题 1（定量填孔的反例候选）。** 存在一列光滑真空解，定义在统一波坐标板 \((-3,3)\times\mathbb R^3\)，可由光滑完备单端渐近平坦真空约束数据发展得到。固定单位空间球内有趋于稠密的有限点集 \(P_j\)（网格趋零），满足

1. 度量 \(g_j\to \eta\) 在 \(C^0\) 及 \(W^{1,2}_{\rm loc}\) 中成立，且
\[
             \int_{-2}^2\|\partial g_j(t)\|_\infty dt\to0,
             \qquad \|\operatorname{Riem}(g_j)\|_{L^1_{\rm loc}}\to0 .
\]
2. 对过任一 \((0,p), p\in P_j\) 的单位类时测地线，只要其在该点的坐标快度属于预定紧范围，就不可能有固定正双侧长度的无焦高斯束包含这根线。具体地，若以这根线为一条法线，某对称形算子在其两侧固有时各 R 内光滑满足 Riccati，则 \(R\le o_j(1)\)（该紧快度范围上一致）。甚至两侧的短段上必有共轭阻碍。这里的无焦性纯粹指 Jacobi 矩阵未退化，允许浸入重叠。
3. 在 \(t=-1\) 附近用同一固定有界斜率的类空小仿射图族，其法向测地线穿过 \(t=0\) 至 \(t=1\)。可以取固定的非空参数盒、标签盒，任一图和标签在平直情形下穿过中间单位空间球。对参数、标签的乘积中比例趋 1 的集合，拉回的空间度量和逆有统一界，整个法线段上 \(\sup|K|\to0\)，从而满足 R2-L (59) 的全部同步估计与 (60)。但任意固定半径的标签开球上，只要贯穿该段，最终都不能保证无焦性。对过渡到一般固定初相盒，同样有比例趋 1 的轨道满足潮汐原函数小量。
   
本例没有原题所需的不可延续端点；上面固定的测试段两端仍在光滑区。它否定的是依据这些定量正则性和几乎满测度标签，推出固定尺度的高斯开球的断言。也未声称近极大化时的射线可以跨过所有小焦点。

### 1.1　脉冲与初值

先固定任意有限点集 \(P\subset B_1\) 和常数 \(L\ge1\)，下文常数可依赖 P、L 和固定板长度。最后取对角列。以 \(\epsilon\downarrow0\) 为宽度，幅度
\[
                             A=L\sqrt\epsilon .
\]
取三维紧支非零光滑 TT 张量 F，即 \(\partial^iF_{ij}=0,\ {\rm tr} F=0\)，且 \(\Delta F(0)\ne0\)。例如令 \(D_{ij}=\delta_{ij}\Delta-\partial_i\partial_j\)，作用
\(D_{i1}D_{j1}-D_{ij}D_{11}/2\) 于适当紧支标量，必要时平移、缩放。由 \(D^2=\Delta D,\ {\rm tr}D=2\Delta\) 立即核实。设
\[
  \bar h=\delta+A\sum_{p\in P} F((x-p)/\epsilon),
       \qquad k=0,\quad h=u^4\bar h,\qquad
        -8\Delta_{\bar h}u+R_{\bar h}u=0,\quad u\to1.
\]
通过 t=0 的初片在此为时间对称。记 \(X=x/\epsilon\)；以后在该放大坐标中，所有 F 支集有界且彼此相离，测度及有限次导数上界只依赖固定数据。由于标量曲率线性化在 TT 上消失，放大坐标内 \(R_{\bar h}=O(A^2)\)（按度量分量重读，实际曲率乘 \(\epsilon^2\)）。对固定充分大整数 N，例如 \(N=12\)，
\[
 \|u-1\|_\infty+\sum_{k=1}^{N+4}\|\partial_X^k u\|_2\le C A^2 .
                                                        \tag{1}
\]
确切地把主部移到欧氏 Laplacian 右端，仍紧支于上述并集。Newton 势的梯度 L² 由源 \(L^{6/5}\) 控制，二阶及更高项由源的 Sobolev 范数控制，\(L^\infty\) 可由源的 \(L^1+L^2\) 两项之和控制。对 \(u-1\) 在左侧范数中收缩，Lipschitz 常数 \(O(A)\)。更高光滑性由椭圆提升。正性和外面通常的 \(1/|X|\) 衰减含导数随之成立，故原空间初片完备、光滑并满足所需 AF 条件。常数不要求随对角列统一控制全部 X 半范。

取初始 lapse 1、shift 0，按波规范给出时间导数。度量相对 η 的一次项纯空间，初始时间导数的一次项为零。确实 \(k=0\) 给 \(\partial_tg_{ij}=0\)，调和条件在线性 TT 扰动上的其余项全消。其余初值误差在放大坐标中满足 (1) 的量级（时间导被视作一阶导）。求解谐和约化系统，下文证明整个板上的存在时间与所需估计。约束传播和几何唯一性给真空发展。


### 1.2　共同板上的演化估计

令 \(w\) 为上述一次初值的平直波演化，\(g=\eta+w+e\)。线性脉冲无需各自先解非线性方程。记
\[
 B(t)=C_{P,L}\frac{\sqrt\epsilon}{|t|+\epsilon},\qquad
 H_\epsilon^m(f)=\sum_{a=0}^m\epsilon^a\|\partial_x^a f\|_{L^2(\mathbb R^3)},
 \qquad U=(\partial_t e,\nabla_x e),\quad E=H_\epsilon^N(U).
\]
三维 Huygens 和球平均公式给
\[
 \operatorname{supp}w\subset\bigcup_{p\in P}
              \{\,||x-p|-|t||\le C\epsilon\,\},\qquad
 \epsilon^a\|\partial^a w\|_\infty\le C_a\epsilon B(t)
                                                           \tag{2}
\]
对所需有限阶时空导数成立。先在未缩放的固定脉冲上用 \(1/(1+|t|)\) 衰减即可，球面与固定支集相遇处的面积有界。联合支集体积至多 \(C\epsilon(|t|+\epsilon)^2\)。由 (1)
\[
                  E(0)\le C\epsilon^{3/2}.
\]
后文取正时间，负时间相同。

关键是把 \(e\,\partial^2w\) 的系数从 \(1/(\sqrt\epsilon(t+\epsilon))\) 换成可积的 \(1/\sqrt{t+\epsilon}\)。确切地，
\[
   \|e\|_{L^2({\rm supp}\,w)}
     \le C\sqrt{\epsilon(t+\epsilon)}\,\|\nabla e\|_2.           \tag{3}
\]
事实上任一中心的半径 s 球面上
\(\int_{S_s}|e|^2 dA\le s\int_{\mathbb R^3}|\nabla e|^2\)，由沿径线从无穷远积分和 Cauchy。对相应的薄层积分即得。对导数支集也用同一批薄层。对 \(e\in\dot H^1\) 以 \(L^6\) 代表取值或按稠密逼近。

只要 \(g\) 一致接近平直、\(E\le \epsilon^{3/2}|\log\epsilon|^2\)，有
\[
 \begin{split}
 E(t)&\le C E(0)+C\int_0^t
  \left[\left(B+\|\partial e\|_\infty+\frac1{\sqrt{s+\epsilon}}\right)E
                     +\frac{\epsilon^{3/2}}{s+\epsilon}\right]ds .
 \end{split}                                                   \tag{4}
\]
下面给计算，尤其注意 \(H^N_\epsilon\) 只取空间导数。先有
\[
 \|e\|_\infty+\sum_{a=1}^{N-1}\epsilon^a\|\partial_x^a e\|_\infty
                   \le C\epsilon^{-1/2} E ,                    \tag{5}
\]
零阶由 \(\dot H^1,\dot H^2\) 插值或缩放 Sobolev。所有光滑度量系数在 \(\epsilon^a\partial_x^a,\ a\le N-1\) 下 \(L^\infty\) 一致有界，a=N 时只含一个可能的高阶 \(e\) 因子，用其 \(L^2\) 界 \(\epsilon E\)。

约化 Einstein 方程写成
\[
 \partial_t U=C^i(g)\partial_i U+
         D(g)(w+e)\,\partial^2w+
         Q(g)(\partial w+U,\partial w+U),                     \tag{6}
\]
其中括号和乘法均指光滑系数的有限缩并。第二项来自平直线性方程。主系统为可对称化双曲系统，单个波分量可取对称化子 \(\operatorname{diag}(-g^{00},g^{ij})\)。其时空导数用 \(B+\|U\|_\infty\) 控制。作 \(\epsilon^a\partial_x^a\) 交换再取能量。

* 主部交换子中，若被微分系数含 w 的正阶导数因子，取该因子于 \(L^\infty\)，其缩放范数至多 \(C\epsilon B\)，抵消主部空间导数的 \(\epsilon^{-1}\)。剩余正阶系数因子按 (5)。若只含 e 的正阶因子，取一阶 \(e\) 与 U 构成的乘积，剩余空间导数总阶不超过 N，Moser 给 \(C\|U\|_\infty E\)。具体地在尺度 \(\epsilon\) 的空间变量中对两个或多个 U 因子按各自导数阶与总导数阶之比作 Hölder 和 Gagliardo–Nirenberg；多出的每个 U 还带 \(\epsilon\)，且 \(\epsilon\|U\|_\infty\) 有界。无时间高导数交换。
* 二次项中，纯 w 项的缩放 L² 范数至多 \(C B^2\sqrt\epsilon(t+\epsilon)\)，即 (4) 的源项。含 U 的项至多 \(C(B+\|U\|_\infty)E\)。若最高阶导数全落在系数中的 e 上，其贡献由 \(\epsilon E\) 乘 \(O((B+\|U\|_\infty)^2)\) 吸收。
* \(w\,\partial^2w\) 同纯 w 项。\(e\,\partial^2w\) 中若 e 未被微分，用 (3) 和 \(B/\epsilon\) 的点态界相乘得到 \(C(t+\epsilon)^{-1/2} E\)。若 e 被微分，缩放 L² 范数至多 \(\epsilon E\)，故损失降到 \(C B E\)。仍有最高阶系数导数的例外 \(\epsilon E\) 乘 \(\|w+e\|_\infty B/\epsilon\)，也可吸收。

于是 (4) 成立。这里 (4) 并未假设任何高斯图。仅以 (5) 控制 \(\int\|\partial e\|_\infty\) 将出现大对数，需下一步。


### 1.3　平直波的低阶时空界

令 \(F_0=\Box_\eta e\)。由 (6) 除 (4) 中的源项估计外，再把 \((C^i(g)-C^i(\eta))\partial_i U\) 放到源项。低一阶测量得
\[
 H_\epsilon^{N-1}(F_0)
 \le C\left(\frac{\|w+e\|_\infty}{\epsilon}
       + B+\|U\|_\infty+\frac1{\sqrt{t+\epsilon}}\right)E
       +C\frac{\epsilon^{3/2}}{t+\epsilon}.                    \tag{7}
\]
这里当有导数击中系数时与 (4) 交换子估计相同。只在这一步使用粗界
\(\|\partial e\|_\infty+\epsilon^{-1}\|e\|_\infty
 \le C\epsilon^{-3/2}E\le C|\log\epsilon|^2\)。
故对任意正自举区间 \(I=[0,t]\subset[0,3]\)，
\[
              \int_I H_\epsilon^{N-1}(F_0)ds
                         \le C\epsilon^{3/2}(1+|\log\epsilon|^4).
\]
平直波给
\[
 \|U\|_{L^4(I;L^\infty)}
     \le C\epsilon^{-5/4}\left(E(0)+
                       \int_I H_\epsilon^{N-1}(F_0)ds\right)
     \le C\epsilon^{1/4}(1+|\log\epsilon|^4)=o(1).             \tag{8}
\]
这是直接的非端点估计。频率 \(\mu\) 的半波及光滑零阶角乘子，\(TT^*\) 核的空间上确界至多
\(C\mu^3(1+\mu |t|)^{-1}\) 由球面积分得出。取时间 L² 和 Young、对偶得 \(L^2_x\to L^4_tL^\infty_x\) 的范数 \(C\mu^{5/4}\)。施于 \(\partial e\) 的自由演化和 Duhamel，按 \(\mu\le\epsilon^{-1}\) 和其余频率带权求和即得。延拓时间区间并不改变常数。

回到 (4)，\(\int B\lesssim\sqrt\epsilon|\log\epsilon|\)。Gronwall 给
\[
       \sup_{[-3,3]} E\le C\epsilon^{3/2}(1+|\log\epsilon|).
                                                               \tag{9}
\]
于是 (5) 及 (2) 给 \(g-\eta=o(1)\) 一致，封闭两项自举。每个固定 \(\epsilon>0\) 的高阶能量有限，光滑局部理论和通常延续即给整个板。约束满足、波规范初值正确，故真空。由 (2),(5),(8),(9)，
\[
 \int_{-3}^{3}\|\partial g\|_\infty dt=o(1),\qquad
 \sup_t\|\partial g\|_2=O(\epsilon),\qquad
 \sup_t\|\partial^2 e\|_2\le C \sqrt\epsilon(1+|\log\epsilon|^4).
\]
最后两次时间导数仍由 (6)、(7) 得到。线性项的二阶导在每个水平片的 L¹ 至多
\(C(B/\epsilon)\epsilon(t+\epsilon)^2\lesssim\sqrt\epsilon(t+\epsilon)\)。曲率的平方项使用 \(\|\partial g\|_2^2\)，证得命题 1 第一条。

在每个固定脉冲内部还可取更高阶误差界。固定 \(|\tau|\le D,\ |X|\le D\) 用 \(t=\epsilon\tau,\ x=p+\epsilon X\) 重读分量，则
\[
      g=\eta+A\,w_*(\tau,X)+O_{C^2_D}(\epsilon(1+|\log\epsilon|^4)).
                                                              \tag{10}
\]
\(w_*\) 是唯一一枚 F 的单位尺度平直波，其余在此不相遇。此处 (5),(6),(9) 即足；也可直接在放大变量用固定时间的高正则 Cauchy 稳定性结合 (1) 得 \(O_D(A^2)\)。


### 1.4　真实的法向障碍

在中心点 (10) 的线性 Weyl 张量 \(W_*\) 具有非零纯电部。时间对称性使磁部为零，电部为 \(\pm\Delta F(0)/2\)，号依曲率约定。故 Lorentz 标量
\[
    W_{*\alpha\beta\gamma\delta}W_*^{\alpha\beta\gamma\delta}
                   = 8(|E_*|^2-|H_*|^2)>0.
\]
任意单位类时方向的潮汐矩阵都非零。在所定紧快度范围内，以过中心的任意单位类时测地线的平行法标架测量，按固有时 s，存在常数 \(a,c>0\)（只依 F、紧快度范围），使
\[
 \left|\int \mathcal R(s)\psi(s/\epsilon)\,ds\right|
                       \ge c A/\epsilon,                       \tag{11}
\]
其中 \(\psi\ge0\) 固定光滑、支于 \((-a,a)\) 且积分为 1。由 (10) 在固定小邻域和受控快度下的统一收敛，取 a 小使与中心矩阵的差小于其范数的一半。由 (10) 的纯空间和一次时间导数估计，放大后的轨道与平行基也一致接近平直值。若只考虑单侧，\(\psi\) 同样可取在 \((-a,-a/2)\) 内或正侧相应位置。

若有光滑对称形算子 \(K\) 沿 \([-R,R]\) 满足
\(K'+K^2+\mathcal R=0\)，则真空 Raychaudhuri 和两端余量给
\(\int_{-R/2}^{R/2}|K|^2ds\le12/R\)。
当 \(a\epsilon\le R/2\)，分部得
\[
        c A/\epsilon\le C(\epsilon R)^{-1/2}+C/R .
\]
故 \(R\le C\epsilon/A^2=C/L^2\)。小于 \(2a\epsilon\) 的 R 自动满足该界。若 \([-2R,2R]\) 内无共轭点，以 \(-2R\) 为顶点的形算子在 \([-R,R]\) 内满足上式，故共轭阻碍同样成立。按 §1 的 \(P_j\) 先选 L 足够大，再选 \(\epsilon\) 充分小即可令半径趋零。选择时快度上界可随 j 递增，以覆盖任意固定紧范围。

### 1.5　大多数法线光滑，任一大块都失败

取一小块空间标签 y 和斜率 v，图
\[
                  t=-1+v\cdot x,\qquad x=y ,
\]
其中 v 范围取紧小球，必要时另加小常截距。平直图的法线穿过 \(t=0\) 的位置是 y 的一致可逆仿射函数（速度 v，位置 \(y+(1-v\cdot y)v\)）。取标签、参数块使落点全在 \(B_{1/2}\)。由 \(\int\|\partial g\|_\infty=o(1)\)，所有这些法线速度、坐标位置和平行基一致接近平直演化，在 \(t=0\) 前后均有单位量级的固有时余量。由度理论，一切固定半径的标签开球，其法线在 \(t=0\) 的像含固定正半径空间球，常数统一于参数。故对大 j 其中必含 \(P_j\) 的点。由 §1.4，在这样的标签球上不可能有覆盖中段的无焦法向图。

再证好标签占比。为避免只在单时刻测量大时间导数，可用
\(t=b+v\cdot x\)，b 在 \(-1\) 附近一小区间。固定短时光滑解内
\((b,v,y)\mapsto(t,x,U)\)，U 为法向单位向量，给一致可比的七维相体积，Jacobian 中不需计度量导数，先取 (t,x) 再取速度即可。初始形算子的绝对值至多 \(C|\partial g|\)，参数标签平均趋零。沿这些法线的 \(\int|\mathcal R|ds\) 平均亦趋零，由相流保体积和 §1.3 的局部 L¹ 曲率界；有限时间和快度紧集给统一常数。故除比例趋零的标签外
\[
                |K_{\rm in}|+\int|\mathcal R|ds=o(1).
\]
用平行空间基，\(X''=-\mathcal R X,\ X(0)=I,\ X'(0)=K_{\rm in}\)。直接积分给 \(X=I+o(1)\)、\(X'=o(1)\)，故无退化且 (59)、(60) 的几何量均受控。对固定内片的六维相盒，用同一相流估计去掉初始形算子即可。此处全部小量都可在 P、L 固定后由 \(\epsilon\) 压低，故按前述对角顺序保持结论。证毕。


## 2　去掉快度限制，排除任意统一半阶时空图

§1 的障碍可以内在化。适当选择同一 F，中心点的结论对任意大的 boost 一致。更进一步，连一般的连续半阶时空图也有固定尺度的障碍，不必预先指定高斯图或标架。

### 2.1　选择 TT 脉冲

在 (10) 的平直线性空间，以 \(W_*\) 表整个单位脉冲的线性曲率。要求

* 0 点的电部有三个相异特征值。
* 对每个 \(|n|=1\)，以 \(l=(1,n)\) 写，屏幕矩阵
\[
                \big[W_*(a l)(l,A,l,B)\big]_{A,B\perp n}
                                                               \tag{12}
\]
在任一充分短的 \(a\ge0\) 区间上不恒为零，负侧同样。

构造时，对任意单位 \(\xi\)、常对称无迹矩阵 T 且 \(T\xi=0\)，在原点附近指定空间波的初值为
\(T(\xi\cdot X)^k,\ k=2\) 或 3。它确可取为紧支 TT 初值的一部分。将微分算子
\[
 D_{ia}D_{jb}T_{ab}-\tfrac12D_{ij}D_{ab}T_{ab}
\]
作用于 \((\xi\cdot X)^k\) 的沿 \(\xi\) 四次原函数再在算子**里面**乘截断即可。由 \({\rm tr}T=0,\ T\xi=0\)，邻域内得到原定多项式。k=2 的组合可给任意对角无迹电部，例如沿各坐标轴取另两方向的相反对角项。

在零点磁部为零，(12) 在 a=0 消失等价于电部在 \(n^\perp\) 上的无迹限制为零。直接在 \((n,e_2,e_3)\) 中收缩 \(W_{0A0B}=E_{AB}\) 和三维空间 Weyl 分量（由真空的 Ricci 收缩决定），得屏幕为 \(2E_{AB}-{\rm tr}_{n^\perp}E\,\delta_{AB}\)。这样的 n 只有有限个。确切地，限制的共同特征值必为中间特征值 \(\lambda_2\)，由交错不等式；\(E-\lambda_2 I\) 的全零二平面只能由核和另两轴面中的两条零线之一生成。对每个这种 n，取 k=3、\(\xi=n\)，局部的时间对称线性波为
\(T[(n\cdot X)^3+3\tau^2(n\cdot X)]\)。在 \(a l\) 处 (12) 的贡献是 \(\pm12aT\)，由沿 l 的二次导数即得。因此避开有限多个真线性子空间选三次项，可使每个例外方向的一阶导都非零。二次和三次项的局部波解在足够小邻域内由有限传播保持以上多项式，故 (12) 成立。左端速度 \((1,n)\) 若 \(|n|<1\)，其单位法潮汐矩阵在原点已非零，由 Weyl 平方标量为正。

### 2.2　任意初始快度

用 \(e_0,e_i\) 表 (10) 中按中心度量正交化的标架，令
\[
 V=\Lambda(e_0+\beta e_1),\qquad
 e'_1=\Lambda(\beta e_0+e_1),\quad e'_2=e_2,\ e'_3=e_3,\qquad
 \Lambda=(1-\beta^2)^{-1/2}.
\]
空间三架可任意旋转。沿 V 测地线平行移动。重要的是每个
\(\Lambda^{-1}V\wedge e'_a\) 和 \(\Lambda^{-1}e'_a\wedge e'_b\) 都在普通坐标中有界，且当 \(\beta\uparrow1\) 有极限。以 \(\sigma=\Lambda s/\epsilon\) 取参数，放大后的轨道、未 boost 的平行基在固定小 \(\sigma\) 段上一致趋于平直值。故
\[
      \frac{\epsilon^2}{A\Lambda^2}\mathcal R(s)
\]
沿任一 \(\beta\) 与三架收敛的子列都一致趋于相应平直线上的线性收缩。若 \(\beta<1\) 在极限中成立，则原点极限矩阵非零；若 \(\beta=1\)，其横向块正是 (12)。用紧性取有限个固定测试函数，在正侧或负侧的一个固定小区间中总能选出一个，使
\[
  \left|\int\mathcal R(s)\psi(\Lambda s/\epsilon)\,ds\right|
                                  \ge c A\Lambda/\epsilon .
\]
常数不依快度。重复 (11) 的证明得到
\[
                    R\le C/(\Lambda L^2).                    \tag{13}
\]
若双侧时长不够覆盖测试支撑，本式由 \(R\lesssim\epsilon/\Lambda\) 得到。由此，即使任意改变通过该点的时间方向，也无固定大小的双侧同步区。单侧末端若有一致膨胀下界，同样在过去时段靠近中心的一侧积分即可得矛盾。


### 2.3　距离一阶变分的刚性

先记一个不需曲率估计的观察。设 \(G_j=\eta+a_j H+o(a_j)\) 于一固定凸坐标邻域内以 \(C^2\) 成立，\(a_j\downarrow0\)。在其中一开集 O 上，假定有一致有界的点标号 \(Y_j(z)\) 满足对任一对固定严格类时相关的点 z、w，
\[
  -\eta(Y_j(z)-Y_j(w),Y_j(z)-Y_j(w))
          = d_{G_j}(z,w)^2+o(a_j),                              \tag{14}
\]
其中右侧取小区内的相应长测地线的时间间隔平方。则 H 在 O 的线性 Riemann 张量恒为零。

证明。固定一内点 z，在 O 内取五个仿射独立、两两严格类时相关、且都严格早于 z 的点 \(p_0,\ldots,p_4\)，可先在竖线分开再小扰动。它们仍早于 z 的一小邻域。由 (14)，四个差向量的 Lorentz Gram 矩阵与原值相差 \(O(a_j)\)。可对 \(Y_j\) 作仿射 Lorentz 变换后，使五点像分别为 \(p_i+O(a_j)\)。例如先取差向量列矩阵，右乘近恒等的矩阵修正为原 Gram 矩阵，再按两组同 Gram 基的线性等距变换即可。取子列使五个误差除以 \(a_j\) 收敛。

对 z 附近任一固定点，向五个标记点的平方距离相减给四个独立线性式，故
\[
              Y_j(w)=w+a_j W(w)+o(a_j).
\]
一阶 W 是光滑度至少 \(C^2\) 的函数，来自五个一阶误差和已知线性距离变分
\(-\int_0^1 H_{w+t(p_i-w)}(p_i-w,p_i-w)dt\)。比较该邻域内任意一对严格类时点，沿类时方向缩短弦长得
\(H=\mathcal L_W\eta\)。因二次型在开锥上相同即恒同，H 的线性曲率为零。若 W 只取 \(C^2\) 正则性，可用分布交换微分。证毕。

### 2.4　中心不能浸入任何统一半阶时空坐标

**命题 2。** 对命题 1 取 §2.1 的脉冲，\(L_j\to\infty\)，对角列使 (10) 的 \(o(A_j)\) 误差在每个固定紧区足够多阶导数上一致成立。不存在过任一所选中心 \(p_j^*=(0,p_j)\) 的固定半径光滑局部微分同胚
\(\Phi_j:B^4_\delta\to M_j\)（像在所述光滑板内），使
\[
 \Phi_j(0)=p_j^*,\qquad G_j^{\rm obs}(0)=\eta,\qquad
     [G_j^{\rm obs}]_{C^{0,1/2}}\le C,\qquad G_j^{\rm obs}=\Phi_j^* g_j .
                                                               \tag{15}
\]
无初始导数上界，允许空间和时间混合及局部浸入。命题所否定的是统一尺度，不是每个单独 j 的光滑性。

证明。反设 (15)。取时间方向使观察者的正时轴映到原坐标未来。固定小 \(a>0\)。令 \(d_j>0\) 使观察者坐标 \((d_j,0)\) 的像 \(q_j\) 位于物理 \(t=a\epsilon_j\)。必可取 \(d_j\lesssim\epsilon_j\)：在一统一小球中观察者正时轴速度的固有模长有下界，物理坐标时间导数因 \(g_j\) 近 \(\eta\) 也有正下界。考虑两点在源图中的小闭因果钻石。以 \(d_j\) 缩放，它处于固定有界区内，度量与 \(\eta\) 的一致差为
\[
         O(\sqrt{d_j})=o(A_j),\qquad A_j=L_j\sqrt{\epsilon_j}.
                                                               \tag{16}
\]
可在固定小源球内取因果关系，钻石与球边分离。其像在物理时间 \([0,a\epsilon_j]\)、空间 \(O(a\epsilon_j)\) 内。物理坐标按 \(\epsilon_j\) 放大到单位脉冲后，该处有固定的凸正规邻域，这是 (10) 的 \(C^2\) 结论。

源钻石的开内部恰映到物理小开钻石且一一对应。具体地，源图中任一点的从起点的极大线存在，因果钻石紧固于图内。它的像是物理凸正规邻域内的唯一测地线，故时间间隔相同，且相同像点只能有相同的提升，因起点处微分可逆，初速度唯一。源图钻石的侧边界映到物理侧边界，因为一端连接为零测地线，物理片内也必为零关系。于是开内部向物理内部是开闭映射，满射性由物理小开钻石连通。后者亦可用起点的正规坐标证明，沿径向线向原点小幅收缩仍在其中，任意两点可先沿各自的径向缩至足够早的同一正规时间片再在小类时锥内连接。内部任意两点之间的因果路径只要在物理小钻石内就可反拉。


记 \(\bar g_j\) 为以 \(\epsilon_j\) 放大的物理度量，令 \(\ell_j\) 为两点在该度量中的固有时。由夹锥和上述时间间隔相同，
\[
      \epsilon_j\ell_j/d_j=1+O(\sqrt{d_j})=1+o(A_j).
\]
设其初始单位速度为 \(V_j\)，取 §2.2 的中心正交基 \(E'_j=(V_j,e'_{j1},e'_{j2},e'_{j3})\)。仍取子列使空间旋转和 \(\beta_j\) 收敛，允许极限 \(\beta=1\)。有
\(\ell_j\Lambda_j\to a\)。确实以 \(\Lambda_j\) 乘放大的固有时作参数，初始方向在固定紧集内，时间导数为 \(1+o(1)\)，在物理小区段上仍一致为 \(1+o(1)\)，由 (10) 的一阶导数界。

把物理钻石写在跟随这根测地线初速的正规坐标中，
\[
  Z\mapsto F_j(Z)=\exp^{\bar g_j}_{0}(\ell_j E'_j Z),\qquad
                    \widehat G_j=\ell_j^{-2}F_j^*\bar g_j .
\]
Z 空间端点为 0 和 \(e_0=(1,0,0,0)\)。在包括其间小钻石的固定 Z 区域内，
\[
          \widehat G_j=\eta+A_j H+o(A_j)\quad\text{于 }C^2 .   \tag{17}
\]
并且 H 的线性 Riemann 在该开钻石中不恒为零。

这里不能仅把 (10) 的分量右乘任意大的 boost。证明 (17) 需要以下 Jacobi 核算。对有界 Z 沿 \(\lambda\mapsto F_j(\lambda Z)\) 作平行移动。物理放大坐标中的初始向量 \(\ell_j E'_j Z\) 连同 Z 的导数一致有界并收敛。故轨道和普通未 boost 的平行基连同所需 Z 导数都收敛到平直值。两组初基的 Lorentz 矩阵关系沿平行移动不变。每个
\(\Lambda_j^{-1}E'_{jb}\wedge E'_{jc}\)
的平行移动一致有界并收敛，由外积的代数消去。因此移动基中
\[
          \frac{\ell_j^2}{A_j}
             {\rm Riem}(\bar g_j)(E'_{jb},E'_{jc},E'_{jd},E'_{je})
\]
连同固定阶 Z 导数都有极限。沿径向的微分 \(dF_j/\ell_j\) 在平行基中是初值 \(0,I\) 的 Jacobi 矩阵在参数 1 的值，方程系数为上述曲率乘 \(A_j\) 再与 Z 缩并。故该矩阵为 \(I+A_j B(Z)+o(A_j)\) 于 \(C^2\)，给 (17)。沿 \(Z=\theta e_0,\ 0<\theta<1\)，\(\widehat G_j\) 曲率除以 \(A_j\) 的极限就是上述移动曲率的极限。若 \(\beta<1\)，其类时潮汐块在靠近 0 的点非零。若 \(\beta=1\)，其横向块为 \(a^2\) 乘 (12) 在参数 \(a\theta\) 的值，按构造亦有非零点。证得 H 的断言。

选该开钻石中有非零线性曲率的一小开块 O。对 O 内的点，用与物理钻石一一对应的源图坐标除以 \(d_j\) 作为标号 \(Y_j\)。这些标号有界。对任意固定严格类时对，其在 Z 内的小极大线仍在钻石内，映到物理凸区必实现时间间隔，亦可反拉。由 (16) 夹锥，源图两点的时间间隔平方，与用标号计算的平直值之差为 \(o(A_j)\)。此处使用固定类时对，间隔在归一单位中有正下界，因而夹锥下界所用直线确为类时。尺度比例误差亦为 \(o(A_j)\)。故 (14) 成立，矛盾于 §2.3 和 (17)。证毕。

可见不只法向参数化可有任意密集的例外点，统一 \(C^{0,1/2}\) 时空图本身也会受到影响。这里没有排除更低 Hölder 指数的统一图，也没有否定 R2-L 从开无焦区域出发的估计。


## 3　从零散端线到单张体积极大盘的近满覆盖

以下给一个正面补救。不经 R2-E 的单线选取，不从初相参数作 Fubini，直接在一个真空盒内选一张光滑极大盘。由盘发射的法线在两侧同时到达任意预定固定距离，除代价为一阶能量的例外标签外皆没有割点。其法向指数本身覆盖整个目标小盒，去掉一阶能量大小的标签时只损失同阶的实际时空体积。这里给出的是开无割集上的局部坐标及量化坏集，没有统一的内切球。

### 3.1　陈述

采用缩放单位，设 \(g=\eta+h\) 为光滑真空度量，定义在
\([-3,3]\times B_{20}\) 的略大邻域。下列固定常数可调整。假定
\[
           \|h\|_\infty\le\varepsilon_0,\qquad
           H=\int(|h|^2+|\partial h|^2)\,dt\,dx\le\varepsilon_0
                                                               \tag{18}
\]
且 \(\varepsilon_0\) 为足够小的绝对数。可先用平均度量作背景，保持原水平片做线性变换，靠 Poincaré 把 H 只计一阶导数。令 \(S\) 是边界 \(t=c\) 的极大盘 \(t=u(x)\) 于 \(B_{16}\)，\(c\in[-1/8,1/8]\)，选择方式见下文。记
\[
 A_u\,dx=dA_S,\quad A(t,y)=\sqrt{\det g_{ij}(t,y)}.
\]
沿面法线向两侧用坐标时刻 t 记
\(Y_t(x)\) 为空间落点，\(V_t=dY_t/dt\)。\(\mathcal T\) 为法线上的单位未来向量，\(\gamma_t=-g(\mathcal T,N_t)\) 是相对水平观察者的能量，J 为法 Jacobi 体积比（初始 1）。在仍从 S 实现最大时距且非割的地方令
\[
                        \lambda_t(x)=J_t(x)/\gamma_t(x) ,
\]
在首次割时及以后令其为零。过去支同理。把 c 作为时间零点平移后，下文终片取 \(t=\pm 1\)，也可取两侧 \(\pm 2\)。约定内区的相关紧性及侧边余量见 §3.3。

**命题 3（候选）。** 可取 c 使
\[
      \int_{B_{16}}(|u-c|^2+|Du|^2)dx\le C H,\qquad
      \int_{B_4}\big(2-\lambda_{+}-\lambda_{-}\big)dA_S\le C H .
                                                               \tag{19}
\]
第二式是二次小量，右侧不加 \(C^0\) 模量。对 I 为稍缩的中段，如 \([-1/2,1/2]\)（按平移后单位），有开标签集 G，使 \(B_4\setminus G\) 的坐标测度和 S 面积均至多 \(C H\)，法线族在 G 上包含 I 的整个双侧段都无割，且
\[
 \int_G\left[\sup_{t\in I}(|Y_t-x|^2+|V_t|^2)
      +\int_I\bigl(|\partial g(t,Y_t)|^2+|K(t,x)|^2\bigr)dt\right]dx
              \le C H.                                     \tag{20}
\]
K 为法线上的形算子，取正定屏幕范数。可使初始诱导度量、速度、沿线测得的空间度量和逆一致有界。目标 \(I\times B_2\) 内没有被 G 的正常分支覆盖的时空体积至多 \(C H\)，每个水平截面的损失也至多 \(C H\)。此处一张盘而非很多不相容的初相标签是关键。若只要中段的同步坐标，从 G 开始用固有时而非 t 作时间即可。

### 3.2　选择极大盘

给原图卡稍缩，先将所需固定区域外的度量缓慢截断为平直，保留 t 轴类时及统一近 Minkowski。此步只用于选盘；可先用固定内部余量将所需的光滑扩张布置在 \(B_{17}\) 和 \(|t|\le5/2\) 以内，在 \(B_{16}\) 上不改 \(|t|\le2\) 的度量。延长的整体是带统一夹锥的光滑全局双曲柱。取固定边界的弱类空体积最大图。其存在性由局部一致斜率界、紧性与体积上半连续性。其内光滑类空性用 [Bartnik 的变分正则性定理，见其综述 pp.38–41](https://maths.anu.edu.au/files/CMAProcVol12-Bartnik_2.pdf#page=18)。奇集只能沿延伸到边或不可终止的图内零线，紧图和时间坐标排除后者，同一水平边界排除前者。只需盘内，无需边界梯度估计。若以弱类空图定义变分问题，采用全局无时序相关图的等价表述；在本柱体内可将图在盘外以同一边值接平，弱类空性给无时序相关性。

记 \(w=u-c\)。由水平片竞争及一致近 Minkowski，有
\(\int |Dw|^2\le C\varepsilon_0\)，故 \(\|w\|_\infty=o_{\varepsilon_0}(1)\)，由 Poincaré 及一致 Lipschitz 界。因此每个 c 的最大图都在未改的真空带中。

对固定 x 的竖向函数取一维 Hardy–Littlewood 极大函数
\(M_t\)，选择 c 使
\[
 \|M_t(|\partial h|)(c,\cdot)\|_{L^2(B_{16})}^2
                +\|h(c,\cdot)\|_2^2\le C H .
\]
有界区间内取极大，或把函数本身补零，结论由平均。图体积元对斜率 p 在 p=0 的导数为 \(O(|h|)\)，而在整个允许的类空间隔内一致强凹，因其为固定正数乘椭球上半球的高度函数。于是
\[
 \begin{aligned}
  c_0\|Dw\|_2^2
     &\le C\int |h(u,x)-h(c,x)|dx+C\int |h(u,x)|\,|Dw|dx\\
     &\le C\sqrt H(\|w\|_2+\|Dw\|_2).
 \end{aligned}
\]
第二步用 \(|h(u,x)-h(c,x)|\le C |w|M_t(|\partial h|)(c,x)\)。Poincaré 即得第一项 (19)。此后平移 c 到 0，记 u 为平移后的图。进而
\[
     A_u=1+\tfrac12 {\rm tr}\,h_{\rm sp}(0,x)+O_{L^1}(H),\quad
     A(\pm T,x)=1+\tfrac12 {\rm tr}\,h_{\rm sp}(\pm T,x)
                                      +O_{L^1}(H),              \tag{21}
\]
\(T=1\) 或 2。末式用竖直一维 H¹ 的迹。初式中斜率超过固定小量的地方测度 \(O(H)\)，其他处按 p 展开。


### 3.3　法向换元，纵向误差的加权

法线的两侧均令 J 从 1 开始，在割时处归零。沿极大段分别向外用固有时 s，\((\log J)'=\Theta\)，
\[
           \Theta'=-|K|^2,\qquad \Theta(0)=0 .
\]
故 J 在每侧都不增，\(0\le \lambda\le J\le1\)。在 \(B_{10}\) 投影内、所用时长内，与 S 的时距有极大曲线，足点在 \(B_{15}\) 内部，因光速上界与侧边余量。对任一固定水平片的几乎处处实际端点，足点及法线唯一且非焦。可用时距限制到该片后的局部 Lipschitz 性及 Rademacher，两个不同的终切向量不能有相同水平余分量。在每个固定光滑几何内，时距在严格未来或过去紧区的局部 Lipschitz 界只要求有限，不要求一致。焦值由 Sard。对任一非负测试 f 支在该范围内，有
\[
       \int \lambda_t(x) f(Y_t(x))\,dA_S(x)
          =\int_{\text{相应侧}} f(y) A(t,y)dy .                 \tag{22}
\]
未来侧为 \(u(y)<t\)，过去侧为 \(u(y)>t\)，相等处可在时间积分中忽略。因为从垂直于法线的三体积投到 t 片的雅可比为 \(1/\gamma_t\)，或直接用四体积元换元，得 (22)。若只取部分射线，左端至多为右端。后续所有初始与末端测试支在 \(B_6\) 或该测试沿法线的短时后移范围中；计算中为扩区而取大一点的初始盘时，凡能贡献终点的轨线都在 \(B_{10}\) 内，无侧边项。固定光速上界可预取 \(1.1\)。

用 \(dS=dA_S\) 简记。定义两侧的停止标签为在首次割时前或所选区间内一度 \(\gamma\ge 2\) 者，包括初始就过大的。初时有
\[
      \int(|V_{u(x)}|^2+|h(u,x)|^2)\,dS\le C H ,             \tag{23}
\]
由 §3.2、初始法向的代数表达与坐标速度上界。测地线方程在坐标速度 \(v=(1,V)\) 下为
\[
        \dot V^i=-\Gamma^i_{\alpha\beta}v^\alpha v^\beta+
                          V^i\Gamma^0_{\alpha\beta}v^\alpha v^\beta ,
                                                               \tag{24}
\]
故 \(|\dot V|\le C|\partial g|\)。J 可很小，但沿线不增，在首次停止以前 \(J\le2\lambda\)。从 (22)、(23) 得
\[
   \int_{{\rm stop}}J_{\rm stop}\,dS\le C H,\qquad
   \int_{\text{割前且停前}} \lambda_s
       \big(|V_s|^2+|Y_s-x|^2+|\partial g(s,Y_s)|^2+|h(s,Y_s)|^2\big)
                                           ds\,dS\le C H .       \tag{25}
\]
第一式用速度从小到阈值必花固定 \(\int|\partial g|\,ds\)，初速不小者直接用 (23)。第二式用
\(J_s\sup_{u\to s}|V|^2\lesssim |V_u|^2+\int_{u\to s}\lambda_\sigma|\partial g|^2d\sigma\)，横位移同样。这里及下文 s 若作坐标时刻下标，即按坐标时刻积分，不指固有时。停后而尚未割的部分总 \(\int\lambda_s ds dS\) 也 \(\le CH\)，由 \(J_s\le J_{\rm stop}\)。在任意固定末片，停前的位移估计仍给
\[
                   \int\lambda_t|Y_t-x|^2dS\le C H             \tag{26}
\]
（停后用位移的先验界）。无需对停前 J 另取正下界。

### 3.4　两侧损失的线性展开

取 \(\phi=\eta_0^2\)，其中 \(\eta_0\) 是 \(B_6\) 内紧支光滑截断，在 \(B_4\) 为 1，因而 \(|d\phi|\le C\sqrt\phi\)。记
\[
                     D_t=\int\phi(x)(1-\lambda_t(x))dS .
\]
末片 \(t=\pm T\) 时，(22)、(26) 与一次 Taylor 公式给
\[
 D_t=\int\phi\,dS-\int \phi(y)A(t,y)dy+
       \int\lambda_t\,\partial_i\phi(x)(Y_t^i-x^i)dS+O(H).
                                                               \tag{27}
\]
在最后一项中把 \(\lambda_t\) 改为 \(\bar\lambda_t\)，即若曾停止则令末值为零。代价 \(O(H)\)，由 (25)。还有
\(\int\phi(1-\bar\lambda_t)dS\le D_t+CH\)。

由 (24) 和 (25) 分解最后的位移项。以下有向积分从 \(u(x)\) 到 t；出现 \((t-s)ds\) 时两侧均为正权。记 \({\cal E}_t=O(H+\sqrt{H D_t})\)，则
\[
 \begin{split}
 &\int\bar\lambda_t\,\partial_i\phi(x)(Y_t^i-x^i)dS\\
 &\qquad=t\int\partial_i\phi(x)V_{u(x)}^i\,dS
    -\int_0^t(t-s)\int\partial_i\phi(y)\,
                \Gamma^{(1)i}_{00}(s,y)\,dy\,ds+{\cal E}_t .
 \end{split}                                                    \tag{28}
\]
下面核对 (28) 的三种误差。

1. 初速项中 \(t-u(x)\) 改 t，损失由 (23) 和 \(\|u\|_2\le C\sqrt H\) 控制。去掉 \(\bar\lambda_t\) 用 \(|d\phi|\le C\sqrt\phi\) 和 Cauchy，代价 \({\cal E}_t\)。
2. 末权非零时，在整个较早段 \(\bar\lambda_t\le J_s\le2\lambda_s\)。把 (24) 的加速度换成 \(-\Gamma^{(1)i}_{00}(s,Y_s)\)，损失的被积量至多 \(C(|V_s|+|h|)|\partial h|\)。把 \(\partial_i\phi(x)\) 换成 \(\partial_i\phi(Y_s)\)，同样用 (25) 得代价 \(O(H)\)。
3. 将加速度项中的末权换成 \(\lambda_s\)。为清楚起见，可先换权后换 \(\partial_i\phi\) 的自变量。停前且割前，
\[
 \int\!\!\int
          \phi(x)\frac{|\bar\lambda_t-\lambda_s|^2}{\lambda_s}
                                  ds\,dS\le C(D_t+H).          \tag{29}
\]
事实上 \(\bar\lambda_t<1/2\) 的部分用比值有界；其余部分 \(\lambda_s\ge1/4\)，且 \(1-J_s\le1-\bar\lambda_t\)，
\(0\le1-\gamma_s^{-1}\le C(|V_s|^2+|h|^2)\)，故用 (25)。若 \(\bar\lambda_t=0\) 则分子比值恰为 \(\lambda_s\)。停后割前的部分单用 (25) 后的总体积界。与 \(\Gamma^{(1)}\) 相乘由 Cauchy 和 (22) 得代价 \({\cal E}_t\)。如先换权，换 \(\partial_i\phi\) 自变量时用 (25) 及停后体积界。再用 (22) 换到实际 y 和坐标体元，\(A(s,y)-1=O(|h|)\)，乘 \(\partial h\) 可积为 \(O(H)\)。

(22) 给出的时间下端实际为 \(u(y)\)。将它改为零，代价至多
\[
   C\int |u(y)| M_t(|\partial h|)(0,y)dy\le C H
\]
由所选 c 的性质。证得 (28)。


### 3.5　真空消去线性误差

令 \(W_T(s)=(T-|s|)_+\)。将 (27)–(28) 对 \(\pm T\) 相加，初速项完全相消。用 (21) 和 \(W_T''=\delta_{-T}+\delta_T-2\delta_0\)，其余的一次项为
\[
 \int W_T(s)\phi(y)
       \left(\partial_i\Gamma^{(1)i}_{00}
               -\tfrac12\partial_0^2\operatorname{tr}h_{\rm sp}\right)
                                        dy\,ds
             =\int W_T\phi\,{\rm Ric}^{(1)}_{00}.              \tag{30}
\]
注意这里积分的是空间落点的加速度，不是仿射改标项。真空给 \({\rm Ric}^{(1)}=\partial O(h\partial h)+O(|\partial h|^2)\)，固定 Lipschitz 测试分部后右边 \(O(H)\)。遂有
\[
       D_T+D_{-T}\le C H+C\sqrt{H(D_T+D_{-T})}
\]
并即得 (19)。

以 \(T=2\) 为例，保留窗口中任一侧 \(\lambda_{\pm T}>1/2\) 且从未达停止阈值的标签，两侧条件都要成立；并要求初始斜率小于固定小数。由 (19)、(23)、(25) 和图面积元的下界（小斜率集上），只损失 \(CH\) 的标签测度和面积。该集 G 可取开，无割和严格不等式的连续性适用，边沿均有固定空间余量。保留者沿线有 \(\lambda_s\ge1/4\)，故 (25) 给速度、位移、联络的 (20)。由 Raychaudhuri 在两侧的固有时积分
\[
          -\log J_b=\int_0^b (b-\tau)|K(\tau)|^2d\tau .
\]
在中段至末片有一致固有时余量且 \(-\log J_b\le C(1-\lambda_{\pm T})\)，得 K 的 (20)。逐线同理有常量界，故初始图的空间度量和逆可控时，同步拉回的空间度量和逆也可控。最后用 (22)，任一水平截面的损失至多为所删足点面积的两倍，因 \(\lambda\le1\)，两侧分开计。若该片与 S 有正测度交集，交集直接用 S 的面积元（几乎处处切面重合）。对 \(I\times B_2\)，足点全在 \(B_4\)，因 \(I=[-1/2,1/2]\) 且 \(\|u\|_\infty\) 小。G 对应的无割轨线在 I 内单射到时空：若有交点，时距给出同一固有时而割前的极大法线唯一。证明完成。

### 3.6　与首点的尺度联系

在半径 r 的实际内盒，平均常度量作背景，(18) 的 H 可取
\[
            C r^{-2}\int_{\text{稍大盒}}|\partial g|^2 .
\]
若盒心在距一个三维通常边界点 \(O(r)\) 的地方，且稍大盒仍光滑，则 \(H=o(r)\) 由有限测度微分定理。于是例外标签只占 \(o(r)\)，实际三维坐标或面积代价 \(o(r^4)\)。在其他标签上，未放大单位的 \(\int |K|^2d\tau\) 按标签平均为 \(O(H/r)=o(1)\)，在一统一小比例的尾段内有无割同步盘。取 \(T=1\) 和 2 同样可使内段上的 \(\sup|\Theta|\) 标签平均为 \(o(1)\)。对于每个固定正常数 C，要求 (59) 的迹界和未经缩放的能量界 \(\le C\) 时，再去掉 \(o(1)\) 比例即够。不同 r 的盘没有要求相合。此处“同步盘”按开标签集理解，允许许多分支，没有给出固定的内接半径，命题 1 正说明为何这个限制不可省略。


## 4　整盒的时间函数，不删任何开球

命题 3 还有一个分布形式。固定同一盘，令 \(\tau\) 为 S 的带号 Lorentz 时距，未来为正。它在各个固定的光滑盒内局部 Lipschitz，割迹以外
\[
         U=-\nabla\tau,\quad g(U,U)=-1,\quad U^0>0.
\]
Lipschitz 常数此处可依赖光滑高阶量。取 \(I\times B_2\) 如上。则
\[
 \begin{split}
         \|\square_g\tau\|_{\mathcal M(I\times B_2)}&\le C H,\\
   \int_{I\times B_2}\min\bigl(|d\tau-dt|^2,|d\tau-dt|\bigr)
              +|\partial_t\tau-1+\tfrac12 h_{00}|&\le C H .
 \end{split}                                                  \tag{31}
\]
第一行以 \(d{\rm Vol}_g\) 取分布，\(\mathcal M\) 为有限测度全变差。第二行欧氏体元。证明如下。

在法向极坐标中分部，
\(\mathrm{div}_g U\) 在未来支是 \(dJ\,dS\) 的推前，割时 J 归零的跳跃也计算，故为负测度；过去支反号，两侧在 S 抵消初始边界项。没有侧边进入测试函数。全变差由 (19) 控制，因为 \(1-J\le1-\lambda\)。这证明第一行，包括焦面上可能的损失。第二行停前用 (25) 和
\[
         -g(U,\partial_t)
               =1-\tfrac12h_{00}
                        +O(|h|^2+|V|^2)
\]
（速度在紧范围）。停后不可假设 U 坐标有界，但 \(|U|\lesssim\gamma\)，沿每线的时间分片体元含 \(J/\gamma\)，故对整个停后段的 L¹ 代价至多为 \(C\int_{\rm stop}J_{\rm stop}dS\)，仍是 \(O(H)\)。这也说明第二行第一项特意用线性截尾，未宣称恒有平方界。

令 \(v=\tau-t\)。由 (31) 还能得到
\[
  \partial_t v=-\tfrac12 h_{00}+E_0,\qquad
  \Box_\eta v
     =-\partial_\alpha(\tfrac12{\rm tr}_\eta h\,\eta^{\alpha0}
                                      -h^{\alpha0})+\mu+\partial_\alpha E^\alpha ,
        \qquad \|E_0\|_1+\|E\|_1+\|\mu\|_{\mathcal M}\le C H.     \tag{32}
\]
只是把 \(\square_g\) 写成散度型，交叉误差 \(|h||dv|\) 在速度有界处用 Cauchy，在其余处用 \(\|h\|_\infty\)。测试时不必在割面另选截断。可对四个固定独立类时方向重做构造，在再小的统一盒上作常线性组合，得四个标量 \(Y^\mu\)：
\[
 \int \min(|dY-I|^2,|dY-I|)\le C H,\qquad
                     \sum_\mu \|\square_gY^\mu\|_{\mathcal M}\le C H .  \tag{33}
\]
每个方向的时间零点可在小固定区间内选择；同一个内盒足够小仍在四者的中段。分别去 (19) 的小坏集可使 \(Y\) 还在相对体积 \(1-O(H)\) 的开集上局部微分同胚，有
\[
 \|(dY)^{-1}\|_\infty+\|dY\|_\infty\le C,\qquad
          \int |\nabla_g^2Y|^2\le C H
\]
在该开集上成立。为使逆矩阵有界，再去掉 \(dY\) 远离恒等的点，代价由 (33) 控制。二阶估计来自 (20) 和各自 \(U\) 的紧快度界。

相较 R2-E §2，这里 (33) 有三个变化。用的是平面型初盘，理想背景的 Hessian 为零；小量改成整个盒的一阶能量平方；包括割迹的波算子负担在全体开球中成立。仍不能把 \(Y\) 当作统一可逆波坐标。特别地，任一线性 Green 算子施于一般测度源都要检查其光锥迹，单用总变差不足以给强时空正则性。


## 5　真空的一次通量消去，允许没有后余量的倾斜终面

§3 中向两侧各留了固定的光滑带。若想让某一侧实际逼近首点，直接用水平双侧板很不便。下述变形只需那一侧走到所给的图。还会给 §3.4–5 的独立证明，省去比较 \(\lambda_t\) 和 \(\lambda_s\)。

### 5.1　几何与结论

仍用 (18) 的紧小量条件，极大图构造仅需初始水平带有固定厚度。平移后未来侧的上限为 \(t=b(y)\)，假设 \(1/2\le b\le2\)，\(b\) 光滑，\(|Db|\le k<1\)，
\(\Delta b\le C_0\)，过去侧限于 \(-T,\ 1\le T\le 2\)。
先令 \(\varepsilon_0\) 相对 \(1-k\) 小。于是终面类空。只要 g 在闭区间光滑且内部真空，不要终面以后的估计。可只要求相关内盒，初始盘和终点的侧边余量沿用前节。取 \(\phi\ge0\) 光滑支在 \(B_6\)，记
\[
   \Omega_b=\{u(y)<t<b(y)\},\quad v=\tau-t,\quad
   v_b(y)=v(b(y),y),\quad \ell(p)=\min\{|p|^2,|p|\}.
\]
则有
\[
  \int_{\Omega_b}\phi\,d\mu
   + c(k)\int\phi\,\ell(Dv_b)\,dy
   + \int_{\{-T<t<u(y)\}}\frac{b\phi}{T}\,d|\mu|
                         \ \le C H.                         \tag{34}
\]
常数依赖固定余量、\(k,C_0,\|\phi\|_{C^2}\)。\(\mu=-{\rm div}_g U\) 按密度记，即流式积分包含体积元。这里 \(\Delta b\) 不需绝对值界或下界。允许平滑化的向下尖锥。将 b 换为趋于某个固定倾斜上限的内逼近，覆盖区域内部的常数不变。若图本身越过真空区则不能套用。

### 5.2　无需预先控制损失的内部估计

(22)–(25) 只用了极大盘和 J 的单调，适用于削去上方的区域。去到任一片的线，较早部分总在原区域。令
\(q={\rm tr}\,h_{\rm sp},\ a=h_{00},\ d_i=h_{0i}\)。
由 (31) 第二行同一证明，尚未用到割的总损失界就有
\[
 \begin{split}
 E_0&=v_t+\tfrac12 a,\qquad
 E_i=\sqrt{|\det g|}\,U^i+\partial_i v+d_i,\qquad
 \int(|E_0|+|E_i|)\le C H,\\
 E_0&\ge-C|h|^2.
 \end{split}                                                   \tag{35}
\]
末式由 \(-g(U,\partial_t)\ge\sqrt{1-a}\)。积分范围可包括 \(t=0\) 与 u 间的整个带，两侧都算。特别地，在 \(\Omega_b\) 内垂直积分得
\[
  v(t,y)=-u(y)-\tfrac12\int_0^t a(s,y)ds+R(t,y),\qquad
  R(t,y)=R_*(y)+\int_u^t E_0(s,y)ds,\quad
  R_*=\tfrac12\int_0^u a(s,y)ds .                              \tag{36}
\]
所以 \(\int\sup_{u\le t\le b}|R|dy\le CH\)。有上界而无下界的 \(\Delta b\) 所需的一侧改进为
\[
 \int (1+|\Delta b|)\left[|u|^2+\int_{-T}^{b}|h|^2dt
                                  + |R_*|\right]dy\le CH        \tag{37}
\]
（内盒）。前两项用一阶积分分部，因 \(|\Delta b|\le 2C_0-\Delta b\)；导数落在积分上限的 \(|h(b,y)|^2\) 用竖直 H¹ 迹。最后一项也用同法，对 \(\int_0^u a\) 作绝对值平滑近似，导数项为 \(|a(u)||Du|\) 及 \(\int_0^u |\partial_i a|\)。后者的直接 Cauchy 只有 \(O(H^{3/4})\)，还需 §3.2 选 c 时即对全部 \(|\partial h|\) 取竖直极大函数，得到逐点上界 \(|u|M_t(|\partial h|)(0,y)\)，故为 \(O(H)\)。由 (35)–(37) 可把 \(\Delta b\,R(b)\) 在上估中扔去，代价 \(O(H)\)。过去水平面测试乘 b，下一步出现的符号须分别核对。


### 5.3　终端的凸性

记 \(\beta=Db,\ r=Dv_b,\ G=g|_{t=b}\) 为终面诱导度量，通量密度
\[
 F_b=\sqrt{|\det g|}(U^0-\beta_i U^i)
    =\sqrt{\det G}\sqrt{1+G^{-1}(\beta+r,\beta+r)}.
\]
在固定类空终面上使用 (22) 的同一唯一性论证。法向线发生首次割的端点中，非焦的多重实现只能落在距离迹的不可微点，焦值由光滑交点映射的 Sard；这些点对面积和初始通量均可略去。也可先用几乎处处的内逼近再取极限。
对 \(r=0\) 作支持平面估计。单位球内 Hessian 有统一正下界，球外由凸性有线性剩余。常数项对 h 展开，线性项的系数为 \(\beta+O_k(|h|)\)，故
\[
 F_b\ge 1+\tfrac12 q_b+\beta\cdot d_b+\tfrac12|\beta|^2a_b
                   +\beta\cdot r+c(k)\ell(r)-C(k)|h_b|^2 .     \tag{38}
\]
例如一阶系数也可从
\(U^0=1+a/2,\ U^i=-d_i-r_i-\beta_i a/2\)
乘以 \(1+(q-a)/2\) 读出。误差由竖直迹控制。

### 5.4　精确消去

设 \(B_+\) 为 (34) 左端未来两项。由
\[
 \int_{\Omega_b}\phi\,d\mu
       =\int\phi\,dS-\int\phi F_b\,dy
                      +\int_{\Omega_b}U^i\phi_i\,d{\rm vol}_g
\]
代入 (21)、(35)、(38)，对 v 的空间导数积分分部，得
\[
\begin{split}
 B_+ \le {}&
    \tfrac12\int\phi(q_0-q_b)
       -\int\phi(\beta\cdot d_b+\tfrac12|\beta|^2 a_b)\\
   &+\int v_b\,[\phi\Delta b+2\beta\cdot D\phi]
       +\int_{\Omega_b}(v\Delta\phi-d_i\phi_i)+O(H).
\end{split}                                                     \tag{39}
\]
底边 \(v(u)=-u\) 的分部项 \(O(H)\)。换入 (36) 并由 (37) 估计余项。仅对代换后的显式项把下界 u 移至 0，代价 \(O(H)\)。得到
\[
 \boxed{\;
 B_+ \le \int dy\int_0^b (b-t)\phi\,{\rm Ric}^{(1)}_{00}\,dt
             +\int b\phi\,[-\Delta u+{\rm div}\,d_0
                                -\tfrac12 q_t(0)]+O(H) . \;}    \tag{40}
\]
确实 \({\rm Ric}^{(1)}_{00}=-q_{tt}/2+\partial_i\partial_t d_i-\Delta a/2\)。
u 的总系数为 \(-\Delta(b\phi)\)。对 a 项，\(\Delta[(b-t)_+\phi]\) 在顶边的原子是 \(|\beta|^2\phi\delta_{b=t}\)，内项正好是 \(\phi\Delta b+2\beta\cdot D\phi+(b-t)\Delta\phi\)。d 项分部给 \(-\beta\cdot d_b\,\phi\) 和式内的 \(-d_i\phi_i\)。这些计算不需估计 t=0 的任何联络迹。

过去侧反向，\(u\mapsto-u,\ d\mapsto-d,\ q_t\mapsto -q_t\)，测试换成 \(\psi=b\phi/T\)，顶面固定 T。因 \(\Delta\psi\le C\)，虽未必有 \(\|\Delta\psi\|_\infty\) 界，(36) 的余项在 \(\int R\Delta\psi\) 中仍给上界 \(O(H)\)，用 (37) 控制负部乘积。改下限时的显式误差至多 \(\int C |u|^2(1+|\Delta b|)+CH\)，仍足够。于是 (40) 两个括号中的初始项精确抵消。余下 Ricci 测试权
\[
  W=\begin{cases}(b-t)_+\phi,&t\ge0,\\
                (T+t)_+b\phi/T,& t<0
    \end{cases}
\]
连续，Lipschitz 范数有绝对界，底顶为零。真空方程给
\({\rm Ric}^{(1)}_{00}=\partial O(h\partial h)+O(|\partial h|^2)\)，
故测试是 \(O(H)\)。证毕。

若取平顶，(34) 控制割前积分损失、割的跳跃与终端斜率。由
\(\int \phi(Y_b)J_b(1-1/\gamma_b)dS
 =\int\phi A_b(\gamma_b-1)dy\)
及 (38) 的 \(\ell\) 估计，可独立回到 (19)，需将 \(\phi\) 取为覆盖短时整条射线的截断。斜顶时 (34) 仍可控制初始标签中 J 损失大者，给出 R2-L (59) 的加权版本，权等于剩余时间。特别地，若 \(b\) 可选为真实终图的一致内逼近且满足上述斜率及拉普拉斯条件，直到实际端点无需择定孔洞深度。


## 6　Jang 方程选择初相，消去任意 Lipschitz 初始测试

沿 §5 再进一步。用一个水平片而不是极大盘，从光滑标量 f 给的初始动量出发。选 f 的椭圆方程恰是 Jang 方程。其局部存在性在这里有一个来自时空的论证。它也独立给出真实空间片上的一个结果。

### 6.1　两侧都有固定时长，推出无爆高的局部 Jang 图

设光滑真空盒 \(B_{20}\times[-1,1]\) 一致近 Minkowski，记 t=0 的内蕴度量为 m，外曲率
\(k(X,Y)=g(\nabla_X N,Y)\)，N 为未来法向。只需
\[
       h_*=\int_{B_{19}}|k|^2\,dA_m\ll 1 .
\]
可用一个任意略大于真实积分的正数作 \(h_*\)，零时直接取 f=0。
**候选命题 6.1。** \(B_{12}\) 上存在光滑 f，令
\[
     P=\nabla^m f,\quad \gamma=\sqrt{1+|P|_m^2},\quad p=P/\gamma,
     \quad \mathcal J(f)={\rm div}_m p-{\rm tr}_m k+k(p,p).
\]
有
\[
 \mathcal J(f)=0,\qquad
 \|f\|_\infty\le C h_*^{1/3},\quad
 \int\left(f^2+\frac{|P|^2}{\gamma}\right)dA_m\le C h_* .     \tag{41}
\]
这里 f 的常数由外部截断选取。没有假设 m 的二阶界、k 的点值界，也不要先排除 MOTS。两侧真空可放松为两侧类时 Ricci 非负。

**关键恒等式。** 给定光滑 f，在未来把 \(\tau\) 取成
\[
 \tau(t,y)=\max_{(0,x)\preceq(t,y)}
                 \{f(x)+d_g((0,x),(t,y))\}                       \tag{42}
\]
（局部盒内）。过去取 \(f-d_g\) 的最小值。所用端点离侧边有固定余量。最优段必类时。若最优为零段，沿其起端向类时侧变动初点，光滑零线的长度增量为扰动量的平方根阶，f 的变化只有一阶。可只变初始短弧到固定内点，在凸法邻域计算。故最优初速为
\(U=\gamma N-P\)（统一未来方向）。反之可据此定义射线并用至首次不再最优或焦点。光滑区 \(U=-\nabla^g\tau\)，初始膨胀为
\[
                  \Theta_0=-\gamma\,\mathcal J(f).              \tag{43}
\]
确实 \(\nabla_N U=\gamma^{-1}\nabla_P U\)，
\(g(\nabla_P U,N)=-P(\gamma)+k(P,P)\)，从全散度即得。
反向向外计时则膨胀反号。法向三体积比 J 仍用 \(J(0)=1\)。在初始 t 片，换元 (22) 右侧不变，左侧 \(dS\) 要改成
\[
                         dS_*=\gamma\,dA_m ,
\]
其中 \(\gamma\) 是初始值。因为初始片投到 \(U^\perp\) 放大 \(\gamma\)，而终片投回时除以终能量。该投影解 Jacobi 初值系统，和通常 Lagrange 张量一样，首次焦点前的演化由对称形算子给出。可直接从特征映射证明：各正常时刻光滑 \(-\nabla^g\tau\) 的微分给对称形算子，行列式的导数等于膨胀乘行列式。若焦点后尚最优，二变分的自由初端条件由初始作用 f 给对称 Robin 项，焦 Jacobi 场截为零后使指标形式退化而与一般变化的配对非零，和极大性矛盾。唯一足点和测度零例外用 §3.3 同一论证。不存在对大初始速度一致的光滑界要求。

**辅助椭圆问题。** 把 \(B_{17}\) 上的数据平滑截断到 \(B_{18}\) 外欧氏、零 k，放到一固定大平坦环面的同一坐标块中。仍记 m,k，仍有 \(\|k\|_2\le C\sqrt{h_*}\)。取非负光滑 \(\rho\) 于 \(B_{12}\) 恒零、\(B_{14}\) 外
\(\rho\ge1+h_*^{-1}(1+\|{\rm tr}_m k\|_\infty)\)。求
\[
                         \mathcal J(f_\delta)
                            =(\rho+\delta) f_\delta,\quad
                              0<\delta<1 .                       \tag{44}
\]
在每个固定光滑几何内有光滑解。可对 k 从零做连续法，固定 \(\delta\) 的最大模界来自零阶项，梯度界用 [Eichmair, The Plateau problem for marginally outer trapped surfaces, §2 Remark 2.1](https://archive.ymsc.tsinghua.edu.cn/pacm_download/21/806-JDG-83-3-A3-eichmair.pdf#page=11)。那里右边允许 \(F(x,P/\gamma,f)\) 为 \(C^1\) 且对 f 不降，这里正合。紧流形上无边界障碍，得到梯度界后由标准椭圆估计闭性，线性化零阶项严格负给开性。外部巨大常数仅用于固定几何的存在，下面均匀估计不含它们。

**阻止爆高。** 简写 \(f=f_\delta\)。先用 \(T(f)=\max(-1,\min(f,1))\) 测试 (44)，得
\[
 \int_{|f|<1}|P|^2/\gamma +\int \rho T(f)^2
                    \le C\sqrt{h_*}\,\|T(f)\|_2 .
\]
而 \(\|T(f)\|_2^2\) 至多由同一左端乘常数控制。用 \(T(f)^2\) 的 \(W^{1,1}\) Poincaré（外部固定正体积为锚），梯度项在 \(|P|\le1\) 用 Cauchy 吸收，在 \(|P|>1\) 用 \(|T|\le1\)。故右端 \(O(h_*)\)。同样截在任意正负高度层，特别在 \(M-1<f<M\)，\(M=\max f\ge2\)，用 \((f-M+1)_+\) 测试，得
\[
                  \int_{f>M-1}\gamma\,dA_m\le C\sqrt{h_*}.
\]
体积项由上一步，梯度项由 \(\|k\|_1\)。

若 M 如上，在最大点 \(x_0\) 由 (44) 有 \(|x_0|<14\)。取固定小 \(t_*>0\)，如 \(1/8\)。对 \(|y-x_0|<t_*/3\) 使用 (42)。从 \(x_0\) 出发的竞争者给 \(\tau\ge M\)，而任一段长度至多 \(2t_*\)，故所有最优足点均在 \(f>M-1\)，并在未改数据区。在这些足点由 (43)、(44) 有 \(\Theta_0\le0\)，Raychaudhuri 给 J 不增。按上述换元，目标固定球的体积至多 \(\int_{f>M-1}\gamma\,dA_m\)，矛盾。若负极值过大，反时取 \(-f,-k\) 同证。故 \(\|f\|_\infty\le2\)。现在直接测 f 而非 T，得 (41) 积分式。


令 \(M=\|f\|_\infty>h_*\)，极值仍在 \(B_{14}\)。取 \(t_*=M/10\) 同样得
\[
                   c M^3\le C h_*+C|\{|f|>M/2\}|.
\]
对 \(f^4\) 用 \(W^{1,1}\) 到 \(L^{3/2}\) 的 Sobolev 界，
\[
             \|f\|_6^4\le C\sqrt{h_*}\|f\|_6^3+C M^3h_* .
\]
这里 \(\int f^4\le\|f\|_2\|f\|_6^3\)，梯度大处用了 \(|f|^3\le M^3\)。故
\(M^3\le C(h_*+h_*^3/M^6+h_*^{3/2}/M^{3/2})\)，即 (41)。有了均匀高度，再由同一内梯度定理和光滑紧性令 \(\delta\downarrow0\)，得到所称局部 Jang 解。

### 6.2　初始项不再要求二阶控制

在 (18) 的初始水平带内选好 t=0（仍允许小平移），使
\[
            \int_{B_{19}} (|\partial g(0)|^2+|h(0)|^2)\le C H .
\]
则 \(h_*\le C H\)。用 (41) 的 f 和 (42) 代替 §5 的极大盘初值，终点和侧边范围略缩使起点都在 \(B_{12}\)。有
\[
 \int |V_0|^2 dS_*\le C H,\qquad
 dS_*=(1+q(0)/2+O_{L^1}(H))dy .
\]
因 \(\gamma-1\le|P|^2/\gamma\)，大梯度可由此处理。故 J 仍不增，(25)、(35) 仍成立。再记
\[
 \Lambda=\Delta f+{\rm div}\,d_0-\tfrac12 q_t(0) .
\]
那么
\[
             |\langle\Lambda,\psi\rangle|
                    \le C H \|\psi\|_{W^{1,\infty}}              \tag{45}
\]
对任意内支测试成立。确实
\({\rm tr}_m k=q_t(0)/2-{\rm div}\,d_0+O(|h||\partial g|)\)，
\(\mathcal J(f)=0\) 使余项为 \(-k(p,p)\)、体积元误差和
\({\rm div}(Df-\sqrt{\det m}\,p)\)。前者用 \(\|k\|_2\|p\|_2=O(H)\)，后者括号的 \(L^1\) 范数 \(O(H)\)，由
\[
 \int\left(|P|(1-1/\gamma)+|h(0)|\,|P|\right)\le CH
\]
（第二项在大梯度处用振幅界）。因此 (40) 的初始项，换成 f 时直接扔去，既不需要过去项也不需要 \(\Delta b\) 的符号。上端项目前仍含 \(\Delta b\)。下一节说明如何改成几何条件。


### 6.3　允许终图的类空退化

令 \(0<b\le2\)，仅要求光滑终图在实际 g 中类空，允许 \(\|Db\|_\infty\le 1+C\varepsilon_0\) 且没有统一严格类空间隙。只需 g 在每个所取闭域光滑。记
\[
      G=g|_{\rm graph\, b},\quad C_G={\rm cof}\,G,\quad
      F_0=\sqrt{\det G+\beta^t C_G\beta},\qquad
      B=C_G\beta/F_0 .
\]
则
\[
 \boxed{\quad
 \int_{0<t<b}\phi\,d\mu
      \le C H+\int \phi R_b\,{\rm div}_y B\,dy,\qquad
 R_b=\tau_b-f-\int_0^b\sqrt{-g_{00}(t,y)}dt\ \ge 0,\quad
 \int R_b\,dy\le C H .
 \quad}                                                        \tag{46}
\]
\(\phi\) 固定非负光滑，内支。常数不依赖终图的二阶导数，也不依赖实际类空间隙。故若 \({\rm div}\,B\le C\)，仍有二次小量结论。与 (34) 相比，去掉了终端的速度偏差正项。

证明要点如下。在半正定极限 \(F_0\) 仍一致远离零，因为 \(\det(G+\beta\beta^t)=F_0^2\)，而 \(G+\beta\beta^t\) 一致近欧氏。用支持平面
\[
          F_b\ge F_0+B\cdot Dv_b,\qquad
          B=\beta+O(|h_b|),\qquad
          F_0=1+q_b/2+\beta\cdot d_b+|\beta|^2a_b/2+O(|h_b|^2).
\]
无需严格凸性。由 (35) 及反向 Cauchy 得 \(R_b\) 结论。由于
\[
 \int |h_b||Df|\,dy\le C H,\qquad
 \left\|D_y\int_0^b\big(\sqrt{1-a}-1\big)dt\right\|_2
                                    \le C\sqrt H ,
\]
且把括号换成 \(-a/2\) 的导数误差在 \(L^1\) 中 \(O(H)\)，只需在 \(D R_b\) 前保留 B，其他处一律以 \(\beta\) 代替。对 \(-\phi B\cdot D R_b\) 分部给 (46) 的末项及 \(O(H)\)。其余项照 (39)–(40) 合并，把 \(-u\) 换成 f。其初始项为 \(\langle\Lambda,b\phi\rangle=O(H)\)。Ricci 测试在 t=0 现在不为零，分部边项 \(h\partial g\) 在此片上 \(L^1\) 亦为 \(O(H)\)，证毕。

\({\rm div}\,B\) 的几何含义如下。\(B\) 是图上取辅助 Riemann 度量 \(G+db^2\) 时梯度 \(\nabla b\) 乘面积密度。若图在 g 中恰为光滑类光，令生成向量 L 满足 \(Lt=1\)，则 \(B=F_0 L^y\)，且
\({\rm div}\,B=F_0\theta_L\)。这可直接在沿 L 搬运的二维标签和 t 中计算，因为辅助度量为 \(dt^2+G_{AB}dz^A dz^B\)。若空图本身和 g 均有光滑余量，可取 \(C^2\) 逼近的内类空图后用 (46)，有界膨胀上界即足够。具体可令
\(b_\delta=b-\delta e^{A b}\)，在固定光滑几何中取 A 大以盖住法向移动导致的锥变化，再取 \(\delta\to0\)。这一步对真实弱端不能预设。真实端上度量只有 \(C^0\cap W^{1,2}\)，斜率即使存在，也未必有该上界或如此的内逼近。


## 7　单片 Jang 能量，带一个对数的条件改进

§6 用 Jang 方程得到全部标签上的初始膨胀归零。问初始剪切能否也从原图卡估计。以下给出带对数的估计。它说明此处动量、Hamilton 约束二者都能用到。暂时不能把对数计入原题一阶预算。

### 7.1　记号与结论

沿用 §6，记
\[
 S^{ij}=m^{ij}-p^i p^j,\quad
 \bar m=m+df^2,\qquad \Pi=\gamma^{-1}{\rm Hess}_m f,\qquad
 a=\log\gamma,\qquad \mathscr H={\rm div}_m p
                    ={\rm tr}_m k-k(p,p) .
\]
S 是 \(\bar m^{-1}\)，亦作升指标算子。令 \(F=|\partial m|+|k|\) 在给定近欧氏坐标中计算，取
\[
        \mathcal E=h_*+\int_{B_{12}} F^2(1+\log(1+F))^2 dA_m .
\]
则
\[
 \int_{B_{10}}\left(|\Pi|^2_{\bar m}
                  +\frac{|\bar\nabla a|_{\bar m}^2}{(1+a)^2}\right)dA_m
                   \le C\mathcal E .                           \tag{47}
\]
特别地，在 \(t=0\) 以标签 \(x\) 表示的光学初形算子，其双线性式为 \(\gamma(k-\Pi)\)，屏幕度量 \(\bar m\)，除以 \(\gamma\) 后平方积分 \(\le C\mathcal E\)。这是因为水平向量 X 投到 \(U^\perp\) 后为 \(X-df(X)U\)，且 \(g(\nabla_X U,Y)=\gamma k(X,Y)-{\rm Hess}_m f(X,Y)\)。天生出现在式中的是坐标时间量级的初始剪切。若原图卡另外满足 \(|\partial g|\log(2+|\partial g|)\in L^2\)，则可在选水平片时同时平均该量，不需片上的额外光滑常数。

### 7.2　图上恒等式

在 \(m+dz^2\) 内取欧氏符号的 Jang 图，向下法向 \((p,-1/\gamma)\)，二形式 \(\Pi\)。竖直平移的法分量为 \(-1/\gamma\)，切分量为 \(\bar\nabla f=p/\gamma\)。均曲率变分给
\[
      \bar\Delta a
       =|\Pi|_{\bar m}^2+{\rm Ric}_m(p,p)+p(\mathscr H)
                                      +|\bar\nabla a|_{\bar m}^2.   \tag{48}
\]
符号可由 \(\bar\Delta(\gamma^{-1})+
 (|\Pi|^2+{\rm Ric}_m(p,p))\gamma^{-1}=-p(\mathscr H)/\gamma\) 核对。
另有
\[
 \nabla_i p^j=S^{jk}\Pi_{ik},\qquad
 a_i=\Pi_{ij}p^j,\qquad
 |\nabla^m p|_m\le C(|\Pi|_{\bar m}+|\bar\nabla a|_{\bar m}),\quad
 |\bar\nabla a|_{\bar m}\le |P|_m|\Pi|_{\bar m}.                   \tag{49}
\]
例如把 p 置于第一轴，S 的第一特征值为 \(\gamma^{-2}\)，其余为 1。记
\(w=2-(1+a)^{-1}\)，\(\phi=\chi^2\)，χ 是从 \(B_{12}\) 到 \(B_{10}\) 的截断。将 (48) 乘 \(\phi w/\gamma\) 对图面积积分，得
\[
 \int\phi\big(w|\Pi|^2+w'|\bar\nabla a|^2\big)dA_m
   =-\int\left[w\langle\bar\nabla\phi,\bar\nabla a\rangle+
             \phi w({\rm Ric}_m(p,p)+p(\mathscr H))\right]dA_m .  \tag{50}
\]
左边恰为所求。右边首项任意小系数吸收到左边，代价 \(C h_*\)。因为 \(\gamma\le2\) 时用 (49) 和 \(\int_{\gamma\le2}|P|^2\le Ch_*\)，其余处用
\(\int_{\gamma>2}(1+a)^2\le C\int_{\gamma>2}\gamma\le C h_*\)。

### 7.3　两个约束各消去一项难估的纵向导数

动量约束给
\[
  p(\mathscr H)={\rm div}_m\big(S k(p,\cdot)\big)
       +\mathscr H k(p,p)- k(\nabla_p p,p)-S^{ij}k_{j\ell}\nabla_i p^\ell .
                                                                  \tag{51}
\]
此式由 \(\nabla^ik_{ij}=\partial_j{\rm tr}\,k\) 直接展开。将散度分部，遇 \(w'\partial_i a\) 时必伴随 S，故只需控制图梯度 \(\bar\nabla a\)。直接对 \(p(\mathscr H)\) 分部会遇 \(\gamma|\bar\nabla a|\)。
对 Ricci，在三维有
\[
 \begin{split}
   {\rm Ric}_{ij} &= \tfrac12 R_m m_{ij}
       +\tfrac12 m_{i\alpha}m_{j\beta}
        \epsilon^{\alpha kl}\epsilon^{\beta ns}
                        \partial_k\partial_n m_{ls}
       +O(|\partial m|^2),\\
   R_m&=|k|^2-({\rm tr}\,k)^2 .
 \end{split}                                                     \tag{52}
\]
这里 \(\epsilon\) 是 m 的反变体积张量。首式在冻结正交基下按二阶主部核对，再作常线性变换；例如第一对角分量的主部是
\((m_{33,22}+m_{22,33}-2m_{23,23})/2\)。
配对 \(p^i p^j\) 后将 \(\partial_k\) 分部。关键为
\(p_\alpha\epsilon^{\alpha kl}\partial_k a\) 也只需 \(\bar\nabla a\)，纵向分量被消去。其余系数导数至多 \(C(|\partial m|+|\nabla p|)\)。

合并 (49)–(52)，右边余项的绝对值至多
\[
 C\int\phi(F^2+F|\Pi|+F|\bar\nabla a|)dA_m
                         +C\int |D\phi| F |p|\,dA_m .
\]
第二项由 (41)。首项用 Cauchy 吸收，代价
\(C\int F^2(1+\log\gamma)^2\)。在 \(\gamma\le 2(1+F)^4\) 上直接可用 \(\mathcal E\)；其余处被 \(C\gamma\) 控制，积分 \(O(h_*)\)。得 (47)。


### 7.4　权重可优化

若只要求 \(\int|\Pi|_{\bar m}^2\) 与有界快度部分上的 \(\int|\nabla p|^2\)，则 \(\mathcal E\) 里的对数平方可换成 \( (1+\log(1+F))^{1+\sigma}\)，任意固定 \(\sigma>0\)。在 (50) 中用 \(w=2-(1+a)^{-\sigma}\)，则 \(1/w'\lesssim_\sigma (1+a)^{1+\sigma}\)，其余照旧。也可令 \(w'\) 在 \(j\le a<j+1\) 上分配任意正量 \(c_j\)，总和不超过 1，使 \(c_j\gtrsim(1+j)^{-2}\) 保证截断项估计，余下权按 \(\big(\int_{\{j\le a<j+1\}} F^2\big)^{1/2}\) 比例分配。代价为这些平方根之和的平方。只知 F 平方可积时这项不受控。

## 8　全部端点的时距估计，无须留下好标签

还有一个不依赖 §7 附加条件的应用。此处再次只用 (18)，甚至只需类时 Ricci 非负。记 \(d\) 为局部 Lorentz 时距，固定小内盒中任意两点 \(x,y\)，令 \(v=y-x\)，满足 \(v^0>0, |v^{sp}|/v^0\le k<1\)，则
\[
   \left|d(x,y)-\sqrt{-\eta(v,v)}\right|\le C_k H^{2/5} .         \tag{53}
\]
盒大小、外部预留量和振幅小量允许依赖 k，且 H 小到 \(\le1\)。所有近水平初值的时钟还满足
\[
                 \|\tau-t\|_{L^\infty(\text{内盒})}
                                        \le C H^{2/5}            \tag{54}
\]
（§4 的极大盘时钟或 §6 的 Jang 时钟，时间原点相应平移）。下文给直接证明。

### 8.1　散开竞争曲线

固定 \(0<\delta\ll1\)，先取长度单位时间区间，若为其它固定长度，常数随之改动。令
\[
   \rho_\delta(s)=c\sqrt{\delta}\,s(s+\delta^2)^{-1/4},\qquad
                y_z(s)=x^{sp}+\rho_\delta(s)z,\quad z\in B_1 .
\]
起点在 \(s=0\)，c 固定小，使 \(|\rho'|\le1/4\)，且
\(\int |\rho'|^2\le Cc^2\delta\)。终点均匀散于半径 \(\asymp c\sqrt\delta\) 的球。平均损失满足
\[
 \fint_{B_1}\int_0^1 |h(x^0+s,y_z(s))|\,ds\,dz
                            \le C_c\sqrt H\,\delta^{-1/4}
                                      +C\varepsilon_0\delta^2.    \tag{55}
\]
\(0<s<\delta^2\) 用振幅，其余用空间 \(L^6\) Sobolev、球平均及时间 Cauchy，
\(\int_{\delta^2}^1\rho^{-1}ds\le C_c\delta^{-1/2}\)。
故平均 Lorentz 长度至少为
\(1-Cc^2\delta-C_c\sqrt H\,\delta^{-1/4}-C\varepsilon_0\delta^2\)。

### 8.2　时钟的点值

以 Jang 时钟为例，在每个中间水平片上有分解
\[
         \tau-t=w_t+R_t,\qquad
         \|w_t\|_{L^6}\le C\sqrt H,\qquad \|R_t\|_1\le CH .
\]
这里 \(w_t=f-\int_0^t a/2\)，a 指 §5 的 \(h_{00}\)。f 的 \(L^6\) 界由 §6.1 末段和 \(M^3\le Ch_*\)，积分项由逐片空间 Sobolev，R 由 (35)。极大盘时钟则用 \(-u\) 代替 f，(36) 对两侧相同。对 (55) 的终点平均，
\[
   \fint|\tau(y_z(1))-t(y_z(1))|dz
                    \le C_c\sqrt H\,\delta^{-1/4}+C_c H\delta^{-3/2}.
\]
沿任意类时曲线有 \(\tau(y)-\tau(x)\ge L(x\to y)\)。这是动态规划，跨初始片时在交点拆开。故每一点
\[
     \tau(x)-t(x)\le C_c(\delta+\sqrt H\,\delta^{-1/4}
                                             +H\delta^{-3/2}).
\]
向过去同理。取 \(\delta=H^{2/5}\) 得 (54)。只要初始片在中间且两侧都可向外取固定时长，c 和 H 的常数统一。这里不需要 (34) 的额外终面条件。


### 8.3　距离和所有极大段

对 (53) 作固定有界 Lorentz 变换使 v 竖直。取变换后统一内盒，常数只依赖 k，新的 H 不超过 \(C_k H\)。上界立即由 (54)。下界在纵向时间长度 \(l\) 的线段两端使用 (55) 的对称曲线，取
\(\rho(s)=\rho_\delta(\min(s,l-s))\)。若 \(l\le2\delta^2\) 直接用零下界即可。否则原估计只在各半区截短，仍给某条曲线长度至少 \(l-C\delta\)。

设 \(\sigma\) 是 (54) 时钟的一条校准线，即其各子段的长度等于时钟增量，仍包括高初速起点和真割点之前的每个最优段。任意子段，时间差 l，空间差 Z，由倾斜时钟对该段的长度上界有
\[
       l-C\delta\le L
         \le \frac{l-p\cdot Z}{\sqrt{1-|p|^2}}+C\delta
               \qquad (|p|\le1/2).
\]
\(|Z|/l\le1.1\)，取 \(p=Z/(3l)\)，得
\[
                           |Z|\le C\sqrt{\delta l} .             \tag{56}
\]
若是任意两个竖直相隔端点之间的极大线，(53) 给总长度 \(\ge l_{\rm tot}-C\delta\)。在子段外两段直接用水平时钟上界，从而该子段同样满足 (56)。对固定类时方向紧集中的端点对，在其静止坐标中成立相同结论。以上均不删去任何端点及任何极大化分支。代价为 (56) 不能在 \(l\ll\delta\) 控制方向。特别不能据此消去 §1 的小焦点。

### 8.4　放回边界尺度

在原图卡中以内盒半径 r 缩放，背景取该盒固定扩张上的常平均度量。误差
\[
               H_r\le C r^{-2}\int_{B_{Cr}}|\partial g|^2 .
\]
若扩张盒位于光滑内侧，且中心距一个通常的可微边界点 \(O(r)\)，则如 §3.6 有 \(H_r=o(r)\)。因此 (53) 比较该常度量的误差为 \(o(r^{7/5})\)，(56) 给整段横偏 \(o(r^{6/5})\)。平均度量与该点度量的差本身为 \(o(r^{1/2})\)，用原弱图卡中以边界点为心的一列倍减球 Poincaré 后求和即可，故 (53) 局部也可直接相对切点常度量表述。


### 8.5　首点处所有具有类时子列的极大线，端割线的一致余项

局部图卡以边点 q 为原点且 \(g(q)=\eta\)，假设 q 满足
\[
        \int_{B_s(q)}|\partial g|^2=o(s^3).
\]
这是图面积几乎处处条件，使用弱延拓的双侧积分。图下为原时空，图无时序相关。考虑留在图卡内到 q 的时距极大线 \((t,X(t))\)，全线或任意充分短的终段极大均可，允许多支。令
\[
     w_r=\frac{X(0)-X(-r)}{r},\qquad
     a_r=\frac{X(-r/2)-X(-r)}{r/2} .
\]
**候选推论 8.5。** 每个 \(k<1\) 有 \(r_*(q,k)>0\)。只要某 \(r_0<r_*\) 有 \(|w_{r_0}|\le k\)，就有单个 \(v\)，\(|v|\le(1+k)/2\)，且
\[
     X(-r)=-rv+o(r^{6/5}),\qquad
     L(\sigma|_{[-r,0]})=r\sqrt{1-|w_r|^2}+o(r^{7/5})
                                   \quad(0<r\le r_0).             \tag{57}
\]
余项对同一 q、k 的全部这些极大分支一致。条件只问有一个小尺度的类时割线，未使用图为严格类空或给定末速。不能从 (57) 自动推 \(X'(t)\to v\)。

证明如下。先固定 \(k<k'<k''<1\)。当 \(|w_r|\le k'\) 时，只用 \(C^0\) 逼近和直线竞争，整段相对其弦的偏离为 \(o(r)\)。具体地把 g 放在
\(-(1+\epsilon)dt^2+|dx|^2\)
的宽锥之中并以上者给长度上界；函数
\(z\mapsto\sqrt{1+\epsilon-|z|^2}\) 一致强凹，直线给下界，两者差 \(O_{k'}(\epsilon)r\)。故 \(X'\) 与 \(w_r\) 之差的均方为 \(o(1)\)。直线内部因终点 q 和类时性在真空区内。这特别给
\[
      w_{r/2}=w_r+o(1),\qquad
                  a_r=w_r+o(1),\quad a_{r/2}=w_r+o(1).
\]

在时间区间 \([-r,-r/4]\)，整条曲线、所有相关弦都在距边界 \(\ge c(k')r\) 的内区。因为相对于 q 它们的割线在 \(k''\) 以内，直线类时性在小固定相对邻域内保持。分成有限小段，每个小段放进 §8.4 有固定放大余量的盒，个数仅依赖固定余量。上界对整半壳取同一倾斜方向为该半壳的平均速度（即 \(a_r\) 或 \(a_{r/2}\)）。(54) 的不等式可逐小段相加，哪怕个别小段速度不在这紧方向集内。下界对两半壳合并后的直线逐小段用 (53) 再拼。与切点度量比较时由 §8.4 各项误差为 \(o(r^{7/5})\)。设 \(\Phi(z)=\sqrt{1-|z|^2}\)，便有
\[
 \tfrac34 r\,\Phi\big((2a_r+a_{r/2})/3\big)
   \le \tfrac12 r\,\Phi(a_r)+\tfrac14 r\,\Phi(a_{r/2})+o(r^{7/5}).
\]
强凹给 \(|a_r-a_{r/2}|=o(r^{1/5})\)，可求和。

若 \(r_0\) 足够小，首个使 \(|w_{2^{-j}r_0}|>k'\) 的 j 不存在。否则此前连续各壳的 \(a\) 均由上式的可和界接近 \(a_{r_0}\)，而最后一步 \(w\) 仍与前一壳 a 相差 \(o(1)\)，矛盾。因此各壳速度有同一极限 v，余项为 \(o(r^{1/5})\)，v 的模可取所称界。每个壳内的任意分割点同理，由两段长度比较或 (56) 得弦偏差 \(o(r^{6/5})\)。若采用分割点法，两段长度上界取相应弦的静止方向；过短的一段的弦未必类时远离零锥，此时直接取以整个壳的静止方向为中心的有界倾斜族如 (56)，固定有限盒上分段求和。故位置式对所有 r 成立。最后任意 r 的壳上、下长度均为 \((r/2)\Phi(a_r)+o(r^{7/5})\)，自该 r 重新取倍减壳，将 \(\Phi\) 在 \(w_r\) 处 Taylor 展开，线性项按位移精确抵消，余项二次可和，得 (57) 第二式。


## 9　交接要点与首断

- 正面最易复核的是 §§3–4 与 §8。单张极大盘的双侧法向覆盖、割迹在内的波算子测度损失、保留轨的形算子平方积分，均有统一 \(O(H)\) 预算；(53)–(57) 推出全端点的局部类时时距和到首点的全部类时方向极大化割线的误差，无须丢掉坏标签。§8 只依赖 §3.2–3、(35) 的直接估计，不依赖双侧割损失的结论，也可完全绕开 Jang 方程。
- §§5–6 对有倾角终图起作用。尤其 (41) 的局部 Jang 解只需小的片上 \(\|k\|_2\)、近 Minkowski 及两侧固定时长，爆高由 (43) 的法线比较排除。由此 (46) 把首点终图的损失问题推至一个辅助散度，空图光滑时即归一化零膨胀。这没有证明真实弱端的辅助散度上界。(47) 单片能量另有对数条件。
- §§1–2 的光滑真空例候选提示，近满标签和小一阶能量并不能无损填孔至固定半径。其初值无统一高阶控制，且没有真正寿命上界，故没有反驳 R2 的必要条件或原题。这里最需独立检查脉冲的共同时间演化估计、任意快度下半阶坐标障碍的紧性。
- 首个实质缺口仍为将这些附有测度或尺度余项的估计提升到真实末端标签开球上统一的 (59)。尤其 (57) 给的是到同一点的割线，无法在远小于端距的微尺度上排除快度尖峰或割迹。尚无泛型结论或原题反例。


## 10　末段发现，(53) 的对数改进

在双侧光滑真空盒上，(53)、(54) 的误差可进一步尝试
\[
                 C\delta(1+|\log\delta|),\qquad \delta=\sqrt H . \tag{58}
\]
这里需 §4 的 (32) 整体测度界。关键是 (55) 中只须沿曲线平均 \(a=h_{00}\) 本身，不必平均绝对值。给出推导供复核。

取平滑概率密度 \(\kappa\) 支于单位球，\(\kappa_b(y)=b^{-3}\kappa(y/b)\)。记 \(P_b=\Delta_x^{-1}\kappa_b\)。平移中心略。对 \(j+d\le2\)，
\[
  |\partial_x^j (b\partial_b)^d P_b(y)|\lesssim (b+|y|)^{-1-j}.
\]
先控制平均时钟。对固定光滑时间权 \(\psi\) 支在中段，(32) 以
\(\psi(t)\chi(y)P_b(y)\) 测试，χ 固定内盒截断。因 \(\|v\|_{L^1_tL^2_x}\lesssim\delta\)（由 §8.2 及固定 \(C^0\) 上界），时间二阶和截断误差为 \(O(\delta)\)，一阶主项用
\(\|h\|_{L^2_tL^6_x}\lesssim\delta,\ \|\nabla P_b\|_{6/5}\lesssim1\)
于固定球。测度和误差散度代价至多 \(CH/b^2\)。故
\[
                \left|\int v(t,y)\psi(t)\kappa_b(y)\,dt\,dy\right|
                     \lesssim \delta+H/b^2.                    \tag{59}
\]
取 \(b\asymp\sqrt\delta\)。


射线扇宽改取 \(b(s)=c\sqrt\delta\,s/\sqrt{\delta+s}\)，在固定时间余量以后光滑变成常宽，再以固定光滑时间权平均终点。速度有界，动能 \(O(\delta\log(2/\delta))\)。长度下界除时长和 \(-\int a/2\) 外损失至多动能和沿曲线的 \(\int |h|^2\)。在 \(s\le2\delta\) 用振幅界，其余处平均的平方损失由三维 Hardy 不等式
\[
         \int |h|^2\kappa_{b(s)}\,dy\,ds
                 \lesssim (\inf b)^{-1}\int \frac{|h|^2}{|y|^2}\,dy\,ds
                 \lesssim H/\delta .
\]
剩下 \(\int a(s,y)\kappa_{b(s)}(y)\,dy\,ds\) 含平滑时间权和起端截断，按 \(s\asymp l\), \(\delta\le l\lesssim1\) 光滑倍分。每段权 \(\psi_l\) 满足 \(|\partial_s^j\psi_l|\lesssim l^{-j}\)，\(b\asymp \sqrt{\delta l}\)，\(|\partial_s^j b|\lesssim b/l^j\)。测试
\[
 \Delta a=2\partial_i\partial_t d_i-q_{tt}
                         +\partial O(h\partial g)+O(|\partial g|^2)
\]
以 \(W=\psi_l(s)\chi(y/l)P_{b(s)}(y)\)，取 c 小、截断覆盖核支。主线性项把一阶导数留在 h 上，利用
\[
      \|\partial_s W\|_{L^2_{s,y}}\lesssim1,\quad
      \|\partial_i\partial_s W\|_{L^2_sL^{6/5}_y}\lesssim1 ,
\]
前者配 \(q_t\)，后者配 d。空间截断误差的 \(L^2_sL^{6/5}_y\) 界也为常数。非线性余项用
\(\|W\|_\infty+\||y|\partial W\|_\infty\lesssim 1/\inf b\)
和 Hardy，代价 \(O(H/\delta)\)。每层故为 \(O(\delta)\)，合计如 (58)。结合 (59) 后沿未来及过去扇面平均得到 (54) 的改进。

(53) 上界随之成立。下界用两端回收的扇，若总时长 \(l_0\gg\delta\)，取 \(b(s)\) 在中部对称平滑成常数 \(\asymp c\sqrt{\delta l_0}\)，两端依前法，倍分仍成立。故 (58) 也适用 (53)。在 §8.5 证明中，只须把小盒时距余项换为 \(o(r^{3/2}\log(2/r))\)，则端点位置余项改为 \(o(r^{5/4}\sqrt{\log(2/r)})\)，仍为候选。


**再优化。** (58) 中 \(|\log\delta|\) 可降为其平方根。令 \(L=\log(2/H)\)，扇宽里的参数改用 \(\lambda=\sqrt{H/L}\)，而 \(H^{1/2}\) 仍是能量范数。则动能至多 \(C\lambda L\)，(59) 终端及沿线平方项至多 \(C(\sqrt H+H/\lambda)\)。每层线性项可只取该层的 \(\|h\|_{L^2_sH^1_y}\)，按 s 有限重叠，和至多 \(C\sqrt{HL}\)。非线性每层即使用全 H 也只需 \(CH/\sqrt{\lambda l}\)，几何求和 \(CH/\lambda\)。合为
\[
                   C\sqrt{H\log(2/H)} .                          \tag{60}
\]
故 §8.5 位置余项可取 \(o(r^{5/4}\log(2/r)^{1/4})\)。这个尺度与纯坐标畸变相符：取平直度量的时间坐标改变 \(t'=t+b\,\chi(\rho)\log(1/\sqrt{\rho^2+\varepsilon^2})\)，\(\rho\) 为四维欧氏半径，χ 在原点附近为 1，外区为零，\(b=\varepsilon^2\)。则振幅 \(O(\varepsilon)\)，\(H\asymp b^2\log(1/\varepsilon)\)，而原点到固定同空间位置外点的时距偏差 \(b\log(1/\varepsilon)\)，正是 (60) 阶。坐标改动时间导数一致近 1，故为光滑微分同胚。


### 10.1　再分离端点项，去掉横偏的对数

对时距本身的纯坐标对数项可以显式写出。令 \(\delta=\sqrt H\)，先在静止坐标内，η 的竖直方向记 T。取固定光滑截断 \(\chi\) 在所用内盒及路径邻域为 1、外盒紧支。令
\[
    \xi_T=\Delta_{E,T}^{-1}\big[\partial_i(\chi d_i)
                              +\tfrac12\partial_t(\chi(a-q))\big],
\]
\(\Delta_{E,T}=\Box_\eta+2\partial_T^2\) 是 T 系下四维欧氏 Laplace，逆为全空间卷积。于是
\[
    a=2\partial_t\xi_T+e,\qquad
   e=\Delta_{E,T}^{-1}
        \left[\partial O(h\partial h)+O(|\partial h|^2)
                              +O_{\rm collar}(|h|+|\partial h|)\right]
                                                               \tag{61}
\]
在内盒。由 Ricci 线性化式，乘截断的分部余项都在固定外环带。系数均可随 T 在紧方向集内一致。标准傅里叶 \(L^2\) 估计和三维 Hardy 给
\[
 \|\xi_T\|_{H^2_{\rm loc}}\le C\delta,\qquad
 \|\xi_T\|_\infty+\|\partial_{T\ {\rm 参数}}\xi_T\|_\infty
                                \le C\delta\sqrt{\log(2/\delta)}. \tag{62}
\]
低频局部范数用带紧支的 \(\chi h\) 的 \(L^1\) 控制。第二式固定原图卡中的评价点，将算子写成原坐标中的核，连同参数导数均为 \(O(|z|^{-3})\)。\(|z|<\delta\) 用 \(\|h\|_\infty\)，外部用四维 Hardy 控制 \(\|h/|z|\|_2\)，剩余 \(|z|^{-2}\) 平方积分给对数。χ 可选共同的。若两点同一时刻相距 \(O(\delta)\)，\(\xi_T\) 之差在此处还可通过核的差估计；下文不需要该点态差界。

沿扇路径现在改用宽度 \(b(s)=c\min(s,\delta)\)，只在起端线性张开，随后保持常宽。终点的 (59) 误差 \(H/b^2\) 将太大，故实际再叠加 \(c\sqrt\delta\,s^{3/4}\)（在 \(s<\delta\) 内作线性连接），并在固定时间之后改成常宽 \(\asymp\sqrt\delta\)。于是总动能 \(O(\delta)\)，所有速度可取 \(\le1/4\)，且经过初始 \(\delta\) 后的宽度 \(\ge c\delta\)。做双端路径则中间回收，端点距离若小于 \(4\delta\) 也可只取线性张开回收。


把起端长度 \(\delta\) 的短段直接估计，因其引起的长度误差 \(O(\delta)\)，且对任意距离 \(O(\delta)\) 的两点有
\[
                         |\xi_T(y)-\xi_T(x)|\le C\delta .
\]
确实近核用 \(\|h\|_\infty\)，远核差是 \(O(\delta |z|^{-4})\)，配 \(\|h/|z|\|_2\) 即得。这样不必沿初始窄扇积分 \(\partial\xi_T\)。其余扇面上按 §10 的 Hardy 估计，
\[
     \int\!\fint (|h|^2+|\partial \xi_T|^2)\le C H/\delta ,
\]
后者用 (62) 的 \(H^2\) 界。故把 \(\partial_t\xi_T\) 换成沿扇路径的全导数，平均误差 \(O(\delta)\)。

为估计 e，记 \(\nu\) 为截去窄端后的扇面概率密度乘时间，终时可另平均。令 \(W=\Delta_{E,T}^{-1}\nu\)。对任一中心 \(z=(s,y)\)，令 \(R=\max(\delta,|y|)\)，空间中心取在扇轴。总有 \(\nu(B_r(z))\le Cr\)，而 \(r<R/2\) 时还有 \(\nu(B_r(z))\le Cr^4/R^3\)，因为能有贡献的扇面宽度至少为 \(cR\)。由四维牛顿核及其梯度分层求和，
\[
             |W(z)|\le C/R,\qquad
             |\partial W(z)|\le C/R^2.
\]
于是 (61) 与三维空间 Hardy 得
\[
                         \left|\int e\,d\nu\right|
                           \le C(H/\delta+\delta).
\]
外环带距扇面有固定正距离。上述曲线的平均长度因而至少为
\[
              \fint (t_{\rm end}-\xi_T({\rm end}))
                          -(t_{\rm start}-\xi_T({\rm start}))
                          -C\delta .
\]
(59) 终端平均配合 \(\xi_T\) 的对应 \(O(\delta)\) 平均（用时间积分与 \(H^2_x\hookrightarrow C^0_x\)），给出
\[
         \|\tau-(t-\xi_T)\|_\infty\le C\delta,\qquad
 d(x,y)=l-\xi_T(y)+\xi_T(x)+O(\delta)
                  \quad(y-x=lT).                               \tag{63}
\]
第二式上界用时钟，下界用双端扇。这里所有系在原盒固定小内区共用 χ。


对一条 T 方向端点的极大线或 T 时钟校准线，设子段长度为 L，T 系中时差 s、空间差 Z，端点为 u,v。由 (63) 对子段外的补段取上界并总长度取下界，知
\[
       L\ge s-\xi_T(v)+\xi_T(u)-C\delta .
\]
以 \(T_p=(1,p)/\sqrt{1-|p|^2}\) 为新观察者，\(|p|\le1/2\)，倾斜时钟上界为
\[
       L\le\frac{s-p\cdot Z}{\sqrt{1-|p|^2}}
                          -\xi_{T_p}(v)+\xi_{T_p}(u)+C\delta .
\]
合并后对任意小正数 \(\alpha\le1/2\) 取 \(p=\alpha Z/|Z|\)，由 (62)
\[
       |Z|\le C(\alpha s+\delta/\alpha
                              +\delta\sqrt{\log(2/\delta)}).
\]
因此 \(|Z|\le C\sqrt\delta\) 在整个单位盒上一致。局部短子段也可优化 \(\alpha\)。

应用到 §8.5 时，每一对相邻壳统一用以 q 为心的放大球上的弱图卡定义 \(\xi_T\)，背景为该球常平均度量。小盒原来用的各自截断和统一大截断的差，在小盒测试内区仅涉及距其有固定正相对距离的核，缩放误差 \(O(\sqrt{H_r})\)，可吸收。真空只在小盒内用到。相邻双壳整体极大段同样由共同 \(\xi_T\) 的上界逐段相加、下界在直线逐段拼接，T 选双壳端点连线方向。于是 \(|a_r-a_{r/2}|\le C H_r^{1/4}\)，壳内偏差至多 \(C r H_r^{1/4}\)。故 (57) 位置余项可取 **\(o(r^{5/4})\)**，长度余项仍为 \(o(r^{3/2}\sqrt{\log(2/r)})\)。坐标与背景的常线性变换近恒等，回原坐标比较相邻割线只用统一常数，并不需把平均度量误差记入位置余项。


### 10.2　一个同时校正全部类时方向的向量

上述 \(\xi_T\) 可在 \(O(\delta)\) 意义下换成对 T 线性的形式。这个改进用全部 Ricci 分量。记 \(\mathfrak h=\chi h\)，在原四坐标的欧氏傅里叶空间把对称张量投影到
\(\{i\zeta_\alpha b_\beta+i\zeta_\beta b_\alpha\}\)。写成
\[
   \mathfrak h=\partial B+(\partial B)^t+w,\qquad
               \zeta^\alpha_E\widehat w_{\alpha\beta}=0.
\]
B 是阶 \(-1\) 光滑齐次乘子作用于 \(\mathfrak h\) 所得的协向量。对纯规范部分，由 (61) 所用的常系数恒等式，\(\xi_T=B(T)\) 精确成立。余下对 w 的贡献满足
\[
                  \|\xi_T-B(T)\|_\infty\le C\delta               \tag{64}
\]
在方向紧集上一致。

证明。令 \(\mathcal R={\rm Ric}^{(1)}(\mathfrak h)\)。任一倍频壳 \(|\zeta|\sim N\ge1\) 上
\[
 \int_{\rm shell}|\widehat{\mathcal R}|
              \lesssim N^4 H+N^2\delta .
\]
因为 \(\mathcal R\) 是 \(L^1\) 范数 \(O(H)\) 的项、\(L^{4/3}\) 范数 \(O(H)\) 的项的导数及外环 \(L^2\) 范数 \(O(\delta)\) 项之和。中项用四维 \(H^1\hookrightarrow L^4\) 与 Hausdorff–Young。将线性 Ricci 的 Fourier 式双侧投影到欧氏 \(\zeta^\perp\)，恰为 \(\eta^{-1}(\zeta,\zeta)\widehat w/2\)。因此，对 \(1\le N\le1/\delta\)，在 \(|\eta^{-1}(\zeta,\zeta)|>\theta N^2\) 的部分，w 经阶 \(-1\) 乘子的贡献至多
\[
                C\theta^{-1}(NH+\delta/N).
\]
其余部分体积不超过 \(C\theta N^4\)，由 \(\|\partial\mathfrak h\|_2\lesssim\delta\)，贡献至多 \(C\sqrt\theta\,\delta\)。选
\(\theta=(N\delta+1/N)^{2/3}\)
并对倍频求和，结果 \(O(\delta)\)。低频由 \(L^2\) 界直接控制，高于 \(1/\delta\) 的光滑倍频块对 \(\mathfrak h\) 用卷积核 \(L^1\) 界 \(C/N\) 和原振幅，亦足够。证毕。


令 \(B_<\) 为 B 截在 \(\le c_0/\delta\) 的低频部分，c₀ 取固定小正数。高频代价 \(O_{c_0}(\delta)\)。对每个 \(N\ge1\) 的 B 倍频块有
\(\|B_N\|_\infty+N^{-1}\|\partial B_N\|_\infty\le C\delta\)
由 Cauchy。故
\[
  \|\partial B_<\|_\infty\le C(c_0+\delta),\quad
  |B_<(x)-B_<(y)|\le C\delta(1+\log_+(|x-y|/\delta)),\qquad
  \|\partial^2 B_<\|_2\le C\delta .
\]
第一项可取任意固定小，第二项由低于 \(1/|x-y|\) 的部分先取导数再求和；极低频不成问题。定义
\[
                             Z(x)=x+\eta^{-1}B_<(x).
\]
于是一张统一双 Lipschitz 的光滑图同时满足
\[
 \boxed{\quad
  \big|d_g(x,y)-\sqrt{-\eta(Z(y)-Z(x),Z(y)-Z(x))}\big|
                              \le C_k\sqrt H .\quad}              \tag{65}
\]
方向范围同 (53)，c₀ 随 k 选择。因为 (63) 的一阶项就是
\(-B_<(y)(T)+B_<(x)(T)\) 至 \(O(\delta)\)，而常度量时距的 Taylor 余项至多
\(C_k|B_<(x)-B_<(y)|^2/|x-y|\le C_k\delta\)，短于 \(\delta\) 时用一阶小界。连同 \(\partial^2 Z\) 小，这比对各方向独立校正强，并完全不删点。截断造成的成本只在单位尺度做一次；未证明同一图在所有小尺度相对误差一致小。局部图的 B 也不需先选择波坐标。


### 10.3　同一首点全尺度的内图

对 §8.5 的一个固定 q，还能取一张随 q 的图，在所有以 q 为顶、方向在固定类时紧集中的壳上同时校正。令 \(h=g-\eta,\ q=0\)，χ 为固定小邻域截断，用双侧弱图卡定义 §10.2 的 B。由密度条件和 Poincaré，
\[
      \|\partial h\|_{L^2(B_r)}=o(r^{3/2}),\quad
      \|h\|_{L^2(B_r)}=o(r^{5/2}),\quad
      \|h\|_{L^4(B_r)}=o(r^{3/2}) .
\]
B 的一阶导数核在 q 对 h 绝对可积。半径 s 壳的贡献至多 \(C s^{-4}s^2 o(s^{5/2})=o(s^{1/2})\)，其和给矩阵 D。若核分布有原点乘法项，在 q 乘 \(h(q)=0\)。

取固定偶的光滑紧支近似恒等核 \(\rho\)，令
\[
 B^\natural(x)=(B*\rho_{|x|^{3/2}})(x)-B(0)-Dx,\qquad
 Z_q(x)=x+\eta^{-1}B^\natural(x).
\]
则 \(Z_q\) 是 q 邻域上的 \(C^1\cap W^{2,2}\) 微分同胚，在 q 一阶为恒等，离开 q 光滑。给出估计。固定 \(r\asymp |x|\)，B 分为来自 \(B_{Cr}\) 光滑截断的近部和其余远部。在近部，
\(\|\partial(K*\rho_{|x|^{3/2}})\|_{4/3}\lesssim r^{-3/2}\)
乘 \(\|h\|_4=o(r^{3/2})\)，得 \(o(1)\)，K 为 B 的阶 \(-1\) 卷积核。对平滑尺度的导数同理。远部二阶导数在所用球内
\(\lesssim\sum_{s\gtrsim r}s^{-5}s^2 o(s^{5/2})=o(r^{-1/2})\)，常尺度外的固定项可吸收。故 \(DB^\natural(x)=o(1)\)。近部未平滑的值在球内为 \(o(r^{3/2}\sqrt{\log(2/r)})\)，由 (62) 缩放可得；平滑误差还更小，由偶核给
\(\|K*\rho_\lambda-K\|_1\le C\lambda\)，乘 \(o(1)\) 振幅，故为 \(o(r^{3/2})\)。近部对 D 贡献为 \(o(r^{1/2})\)。结合远部 Taylor 余项，
\[
              B^\natural(x)=o(r^{3/2}\sqrt{\log(2/r)}).
\]
二阶导数的 \(L^2\) 直接来自在 \(\rho(z)\,dz\) 下对 \(B(x-|x|^{3/2}z)\) 求导。被积映射的小球 Jacobian 一致近 1，二阶的附加项由 \(|x|^{-1/2}\) 与拉回的 \(DB\in L^4\) 控制。q 处连续一阶不产生分布原子。逆也同类，故保持弱图卡类别。

现在固定 §8.5 的极大线和第 r 壳。在每个有限分盒内，(64) 以原 q 的 η 做背景适用，误差 \(o(r^{3/2})\)。局部截断与上述近部的差在评价内区可直接估为 \(o(r^{3/2})\)，因为额外部分距内区有正比例距离；远部扣除一阶后除共同常数外也是 \(o(r^{3/2})\)。因此在 (63) 右边可统一用 \(B^\natural(T)\) 代替 \(\xi_T\)。设
\[
                    Y_r=Z_q(q)-Z_q(-r,X(-r)).
\]
则
\[
         L(\sigma|_{[-r,0]})
                   =\sqrt{-\eta(Y_r,Y_r)}+o(r^{3/2}).           \tag{66}
\]
确实，每壳极大长度等于其校正弦的常度量时距至 \(o(r^{3/2})\)，用该壳方向 T 在子盒中逐段比较。Taylor 二阶代价
\(o(r^2\log(2/r))=o(r^{3/2})\)。各壳校正弦的空间斜率较同一极限 v 有 \(o(r^{1/4})\) 误差（§10.1），故逐壳 Taylor 时一阶求和为总弦项，二阶可和。该图只依赖 q 和原图卡，与极大化分支无关。


### 10.4　同一张图覆盖一个紧的端点集

还可使 (66) 同时适用于相对图测度任意接近满的紧端点集 K。在固定预紧图块上由 Egorov 和内正则性选择 K，使
\(\int_{B_r(q)}|\partial g|^2=o(r^3)\)
对 \(q\in K\) 一致。原坐标中不再假定各 \(g(q)=\eta\)。§10.2 的 B 使用固定欧氏投影，投影到规范张量的定义与冻结的 Lorentz 度量无关。因此也适用于非标准但一致非退化的 \(g(q)\)。证明中把主符号换为 \(g(q)^{-1}(\zeta,\zeta)\)，单位球上的零锥角带仍有 \(O(\theta)\) 测度；其余线性变换只改变统一常数。令 B 为 \(\chi g\) 的这一投影势，χ 在 K 的邻域为 1。取光滑正则化距离 \(\lambda(x)\asymp{\rm dist}(x,K)\)，满足 \(|D^j\lambda|\le C_j\lambda^{1-j}\) 于 K 外，可直接用 Whitney 方块分解。简记
\(F_{[s]}(x)=\int F(x-sz)\rho(z)dz\)，取单位积分的偶光滑核，支在单位球。定义
\[
    C(x)=B_{[\lambda(x)^{3/2}]}(x)-B_{[\lambda(x)]}(x),\qquad
    Z(x)=x+g_{[\lambda(x)]}(x)^{-1} C(x)
\]
在 K 外，取小邻域，K 上令 \(Z(x)=x\)。这样直接减去较粗的平滑，避免分别处理各 q 的常数和一次项。

**局部比较。** 当 \(|x-q|\asymp r\asymp\lambda(x)\) 时，把 \(\chi g\) 写成 \(\chi g(q)\)、截在 \(B_{Ar}(q)\) 的 \(g-g(q)\) 和其外部余项，A 是覆盖两个平滑支的固定大数。首项的 B 在邻域光滑且一致有界至二阶。末项的 B 二阶导数仍为 \(o(r^{-1/2})\)，故两项在 C 中的贡献合计 \(o(r^{3/2})\)，因两种平滑都保持仿射函数。中项的细平滑与未平滑值相差 \(o(r^{3/2})\)，而粗平滑值本身为 \(o(r^{3/2})\)，用 \(O(r^{-3})\) 平滑后的势核乘中项 \(L^1=o(r^{9/2})\)。故 C 在壳上正好代替 §10.3 的近部势，精度 \(o(r^{3/2})\)。乘的逆矩阵与 \(g(q)^{-1}\) 的差为 \(o(r^{1/2})\)，由同一 \(L^1\) 估计。每个 §8.5 横贯的壳内，离开 K 的距离自动有 \(cr\) 下界（离整个边界都有），所以
\[
      L(\sigma|_{[-r,0]})
        =\sqrt{-g(q)(Y_r,Y_r)}+o(r^{3/2}),\qquad
       Y_r=Z(q)-Z(\sigma(-r)),                                 \tag{67}
\]
在各自归一化时间下成立，余项对固定紧类时方向集和 K 一致。

**图卡正则性。** 对任意 x 取最近的 q，§10.3 的核估计一致给
\[
      C=o(\lambda^{3/2}\sqrt{\log(2/\lambda)}),\quad DC=o(1).
\]
因而 \(Z\in C^1\)，在 K 上一阶恒等。为证 \(W^{2,2}\)，令 M 为欧氏极大函数。有
\[
       |D^2 C|\lesssim M(|D^2B|),\qquad
       |D g_{[\lambda]}|+\lambda |D^2g_{[\lambda]}|
                                  \lesssim M(|Dg|).
\]
首式对两种尺度 s 各自成立，因 \(|Ds|+s|D^2s|\lesssim1\)。两次求导中带 \(D^2s\) 的项是
\(\int z^i \rho(z)\partial_i B(x-sz)dz\)，减去球均值后用 Poincaré 得 \(CsM(|D^2B|)\)。第二式一次可微足够，另一次把导数转移到核上。同样的第二式也适于平滑后矩阵的逆，因 \(\lambda|D g_{[\lambda]}|\) 由振幅控制。乘积法则与 \(|C|\lesssim\lambda\)、\(|DC|\lesssim1\) 给 \(D^2Z\) 于 K 外的 \(L^2\) 界。无 K 上的分布跳跃，例如以平行坐标线切片，一阶连续且在闭集 K 上常值，在其补集分段绝对连续且导数沿几乎每线可积，故整线绝对连续。缩小邻域后即得 \(C^1\cap W^{2,2}\) 图及同类逆；若需全局单射，在 K 的小管外用距离截断至恒等，导数扰动仍一致小。此处结论保留原来的弱延拓正则性。


### 10.5　一个端区上同时的下支撑

由 (67) 可直接得到距离函数在 K 上的分数阶下支撑。设固定内点 P，记 \(D(q)=d(P,q)\)，距离按同一局部问题取，或按可拼接的全局问题取。取极大线 \(\sigma\) 到 q，满足 §8.5 条件，用其割线极限及 \(g(q)\) 归一成未来单位类时 V，记 \(\ell_q=-g(q)(V,\cdot)\)。对 \(q'\in K,\ d=|q'-q|\downarrow0\)，
\[
        D(q')\ge D(q)+\ell_q(q'-q)-o(d^{6/5}).                  \tag{68}
\]
对同一紧方向和同一可用起始尺度的全部分支，余项一致。这里 q、\(q'\) 取原坐标，因 Z 在 K 上恒等。无需图为类空或有二阶导。

令 \(r=A d^{4/5}\)，A 固定，取 \(x=\sigma(-r)\)。则 x 至 \(q'\) 的弦仍方向紧类时，时距下界可用 (67) 的直线逐壳比较。具体地把 \([x,q']\) 倍减分壳，每个壳按 (63)–(67) 的同一 Z 取校正弦的常度量长度下界。各壳原方向一致，校正方向改变量至多 \(o(s^{1/2}\sqrt{\log(2/s)})\)（s 为当壳尺度）。故二阶余项可和，取 \(g(q')\) 的总校正弦距离误差 \(o(r^{3/2})\)。此外
\(|g(q')-g(q)|=o(d^{1/2})\)
由 q 与 \(q'\) 的球平均比较。用 P 到 x 的原段拼接，并以 (67) 减去原尾段，常度量 Taylor 得
\[
     D(q')-D(q)\ge \ell_q(q'-q)
        -C d^2/r-o(r^{3/2})-o(d\,r^{1/4})-o(rd^{1/2}).
\]
除以 \(d^{6/5}\) 后先令 d 趋零，再令 A 趋无穷得 (68)。可对不同分支分别取下支撑。对 q、\(q'\) 互换后特别有
\[
                     (\ell_{q'}-\ell_q)(q'-q)\ge-o(d^{6/5}).
\]
这是完整三维紧端集上的约束；不把界面本身的 Lipschitz 误差隐入余项。


## 11　轮末

主攻 03:29:03 至 04:33:14 UTC，约 64 分 11 秒，末次短写入前 04:27:56 UTC、后 04:33:14 UTC，按负责人滚动调度自然经过全计，期间上下文接续无另计故障。§9 交接后新增最强估计为 §10.1–4 的 (63)–(67) 与 §10.5 的 (68)。候选证明尚待独立复核，重点为 (32) 的测度代价、(61) 的扇面卷积、(64) 的规范投影及 (67) 的共同图卡。虽在紧集 K 上同时做到全部类时割线和光滑弱坐标的统一比较，仍未控制真正末端前的全部微尺度、把标签开球提升到 (59) 或推出泛型矛盾。到此交接，等下一轮指令。
