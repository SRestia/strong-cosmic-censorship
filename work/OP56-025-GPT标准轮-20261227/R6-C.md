# 第六轮 C 席　退化开带的局部动力学与原题否定方向

2026-12-27 UTC 06:57:45 收单。按[本轮分工](R6-全局审视.md)与席位说明末段，统一 06:59:11–07:59:11 UTC 主攻，计自然时间。题设与拓扑 X 依 [R1 全局审视](R1-全局审视.md)，普通数学研究论文标准。本稿为研究候选。

## 1　先分清可能稳定与已经存在

[R5-C §§12–13](R5-C.md) 有两类光滑退化真空开带。第二类在内部的有限阶射流上可一般，匹配到全部阶仍可非对称。它们共享一个内侧零阶模型
\[
 g_*=dR^2+dz^2+R^2(-2du\,dx+u^2dx^2),\qquad
              x\in\mathbb R/(2\pi\mathbb Z),\ R>0,\ u>0 .
\]
只在 $R,z$ 的小盘上取到 $u=0$ 的末带，内侧误差平坦到无限阶。取
\[
      \rho=1/u,\qquad \eta=x+\rho,\qquad
     g_*=dR^2+dz^2+\frac{R^2}{\rho^2}(-d\rho^2+d\eta^2).              \tag{1}
\]
$\rho$ 增大为将来。横盘零速特征可在带内无限转圈，横盘最快信号从任何固定小盘边缘到达中心只需有限 $\log\rho$ 时间。在原题中近零面的动力学同时受到内部初始信息和外部反馈影响。只从一小片普通类空初始资料无法覆盖整个末带。完整精确锥、类空片的拓扑阻碍及真正线性真空波见 [R4-H §§1–6](R4-H.md)，那里的覆盖域比这里的局部开带大。


## 2　固定横盘内的精确外部代价。标量起步

(1) 上标量波满足
\[
 \mathcal P f=0,\qquad
 \mathcal P=\partial_\rho^2-\partial_\eta^2-\rho^{-2}\mathcal A,\qquad
 \mathcal A=\partial_R(R^2\partial_R)+\partial_z(R^2\partial_z).      \tag{2}
\]
系数由 $\sqrt{|g_*|}=R^2/\rho^2$ 直接给出，$\mathcal P$ 对 $d\rho\,d\eta\,dy$ 形式对称，$y=(R,z)$。取任一内紧横盘 $D$。**不对盘外给任何初值、能量或传播界**。令
\[
                 F(\rho,x,y)=f(\rho,x+\rho,y).
\]
朝 $u=0$ 的物理延拓要求检验 $F$，不是检验固定 $\eta$ 的极限。本节的必要条件只用 $F$ 在 $\rho\to\infty$ 有分布迹。于是 $F(\rho)$ 在各内紧集上一致有某个有限分布阶（由一致有界原理），若 $F$ 连续到端则只需一致 $L^\infty$。

### 2.1　紧支伴随试验

对 $n\ge1,\ \rho_0\ge1$，取 $a(y)$，令
\[
     a_0=a,\quad
     a_{k+1}=\frac{k(k+1)-\mathcal A}{k+1}a_k,\qquad
     A_N(\rho,y)=\sum_{k=0}^{N-1}\frac{a_k(y)}{(2in\rho)^k}.
\]
把 $v=e^{in(\eta+\rho)} A_N$ 代入恰得
\[
               \mathcal P v
  =e^{in(\eta+\rho)}(2in)^{1-N}\rho^{-N-1}
                   ((N-1)N-\mathcal A)a_{N-1}.                     \tag{3}
\]
若 $v$ 乘固定紧支横向截断 $\chi$，右边另加
$-\rho^{-2}e^{in(\eta+\rho)}[\mathcal A,\chi]A_N$，记总试验为 $V$。在正深度片定义
\[
       W(V,f;\rho)=\int(V \partial_\rho f-f\partial_\rho V)\,d\eta\,dy .
\]
在任意有限区间用 Green 公式。若 $F$ 有分布迹，则
\[
              W(V,f;\rho_0)=\int_{\rho_0}^\infty
                        \int f\,\mathcal P V\,d\eta\,dy\,d\rho .    \tag{4}
\]
证明为 $\mathcal P V$ 的切导数在固定 $n,N$ 时为 $O(\rho^{-2})$，故 $W$ 有极限。改成 $x=\eta-\rho$ 后关于 $x$ 分部正好消去 $in$ 项，
\[
 W=e^{2in\rho}\int e^{inx}\chi
                 (A_N\partial_\rho F-F\partial_\rho A_N)\,dx\,dy .
\]
在远移的任一固定长度窗口用光滑权平均，$\partial_\rho A_N=O(\rho^{-2})$，$\partial_\rho F$ 可先减去极限后移导，故平均趋零，极限也为零。这个论证既不控制端点法向导数，也不要求横盘外的补给一致有界。它恰好检验与延拓坐标相反的绕行方向。

### 2.2　指数小的泄漏，不用对初值解析化

固定 $D$ 内一点 $y_0$，$\chi=1$ 于其小邻域，$\chi$ 紧支于 $D$。记 $p=n\rho_0$，取
\[
        a(y)=\exp(-\lambda p\,|y-y_0|^2),\qquad
                N=\lfloor c p\rfloor .
\]
常数 $c,\lambda>0$ 可固定得足够小。对于每个固定 $j$ 存在 $c_*>0,C_j$，其中 $c_*$ 不随 $j$ 改变，使 $p$ 足够大时
\[
 \|\mathcal P V(\rho)\|_{C^j_{\eta,y}}\le
                    C_j\, e^{-c_*p}\rho^{-2},
                         \qquad \rho\ge\rho_0 .                     \tag{5}
\]

核验如下。取包含 $\operatorname{supp}\chi$ 的固定复邻域，及只在 $\nabla\chi$ 支撑附近的复邻域。前者 $|a|\le e^{C\lambda p}$，后者因避开中心可取 $|a|\le e^{-b\lambda p}$，$b>0$。对 $k$ 次递推，在相应复邻域内从外到内以总宽度固定、每次宽度 $r/(k+1)$ 的圆盘作 Cauchy 估计，给
\[
            |a_k|\le\frac{(C_1(k+1)^2)^k}{k!}\sup|a|
                       \le(C_2 k)^k\sup|a|\quad(k\ge1).
\]
留一固定余量再取任意给定有限阶导数。先取 $c$ 使 $C_2 c<1/4$，再取 $\lambda$ 使 $C\lambda<c\log2/4$。这样 (3) 的末项用第一个邻域的界，截断交换子用第二个邻域的界，对每一项均得 (5)；固定阶多项式损失由略降指数吸收。$\rho^{-2}$ 保留不动。特别按 (4)
\[
        |W(V,f;\rho_0)|\le C_j M_j\,\rho_0^{-1}e^{-c_* n\rho_0},      \tag{6}
\]
$M_j$ 是盘内 $F$ 作用在紧支 $C^j$ 测试上的一致界。$\eta$ 和 $x$ 互换只作圆周平移。$c_*$ 可在一小片中心 $y_0$ 上统一。

这里用高频时初片上的读出仍是非平凡的。确实对 $a_{k+1}$ 作横盘积分有
\[
      \int\chi a_{k+1}= k\int\chi a_k-\frac1{k+1}
                                \int a_k\,\mathcal A\chi .
\]
第一步右边的第一项为零，第二项按上述截断区指数小界。再除 $(2in\rho_0)^{k+1}$，因 $k/(2p)<1/2$，求和得
\[
                \int\chi A_N(\rho_0)=\frac{\pi}{\lambda p}
                                               +O(e^{-c_*p}).       \tag{7}
\]
因此在固定 $\rho_0$ 取 $f|_{\rho_0}=0,\ \partial_\rho f|_{\rho_0}
=\epsilon_n b(y)\cos(n\eta)$，其中 $b$ 为固定紧支光滑函数、在 $\chi$ 支撑上为一，则左边 (6) 至少为 $C|\epsilon_n|/p$。这个选择在初片是普通光滑紧支数据。初片局部响应必有二者之一：端上没有上述迹，或带内一切足以承担 (4) 的范数至少需指数大。特别可取 $\epsilon_n$ 仅为任意指定的逆多项式甚至 $e^{-\sqrt n}$。

### 2.3　全光滑初值上的真正第一纲结论（本节仅标量）

在 $\rho=\rho_0$ 上任一包含试验支撑的开片取全部光滑标量 Cauchy 数据，或以它为整体初片上的局部片，允许紧支改动。可由**某一组任意外部数据**补成 (2) 的整条末带解且有分布迹的数据是第一纲。因为在 $j,M_j$ 固定为整数时，(6) 的全部条件定义一个闭集，且在任何有限阶邻域可加入 (7) 的高频方向，选择正负号之一违背 (6)。取可数并即可。各对应的外部解无需选择得连续，甚至不需唯一。这个量词与只构造一列高频线性不稳定波不同。

特别地，若初片本来就在带上、方程为标量波，则外界虽可在有限对数时间到达中心，却无法用任意有限范数的任意外界补给消除全部坏向高频。负面机制若寄望外界自动筛掉它们，首先需要非线性、改出口或改几何的真实效应。


## 3　真正规范不变的线性化真空结果，允许任意带外反馈

以下仍在 (1) 的内侧小带，不假设嵌入某个指定全局精确模型。允许在其侧面有任何未知的入射信号，且不要求每种初始扰动对应的带外补给彼此接近。

**定理 3.1。** 取 $\rho=\rho_0$ 的整个圆周乘横盘上的光滑线性化真空约束数据，取通常局部全阶拓扑。在这空间中，有某个光滑真空线性化解 $h$ 落在整条开带内、且存在某个内侧光滑向量场 $Y$ 使 $h+\mathcal L_Y g_*$ 在 $(u,x,y)$ 中有端上分布迹的数据是第一纲。这包括可经任意这种线性规范使度量连续或 $W^{1,2}$ 延至 $u=0$ 者。可把每个试验方向的初值紧支在任意小的横盘乘整个圆周。线性规范本身无须在端上有任何界。

### 3.1　平行标量与低正则端迹

记
\[
 U=R/\rho,\quad v=-R\rho/2,\quad
      g_*=-2dU\,dv+U^2d\eta^2+dz^2,\qquad K=\partial_v,\quad Z=\partial_z.
\]
$K,Z$ 是实际商空间上的平行向量场，且
\[
 K=-R^{-1}\partial_\rho|_\eta-\rho^{-1}\partial_R
   =-R^{-1}\partial_\rho|_x-\rho^{-1}\partial_R+R^{-1}\partial_x
   =(u^2/R)\partial_u-u\partial_R+R^{-1}\partial_x.                  \tag{8}
\]
令
\[
                    f=\dot{\operatorname{Rm}}_h(K,Z,K,Z).
\]
因背景平坦，$f$ 在任意内侧线性规范下相同。由线性 Bianchi 与零散度，$\Box_{g_*}\dot{\operatorname{Rm}}_h=0$，故 $f$ 满足 (2)。$\rho_0$ 上 $f,\partial_\rho f$ 由约束初值的有限阶切向射流线性决定。可先取高斯正规线性规范，由演化递推度量至三阶；改变该选择时，曲率线性化及其取导都不变。

采用更弱的版本以免把法导数的迹误作已知。称 $F(\rho,x,y)$ 有平移分布极限，若 $F(L+s,x,y)$ 当 $L\to\infty$ 在每个固定有界 $s$ 窗内以分布趋于某个与 $s$ 无关的分布。若 $h'=h+\mathcal L_Yg_*$ 在 $(u,x,y)$ 系数有通常分布迹，则 $f$ 有这一平移分布极限。事实上平坦线性曲率由 $K,Z$ 两方向对 $h'(K,K),h'(K,Z),h'(Z,Z)$ 作至多二次微分得到。由 (8)，在平移坐标中这些方向的系数连全部固定阶导数收敛至 $s$ 无关的极限，$h'$ 本身有此分布极限，故其导数按分布取即可。特别 $W^{1,2}$ 的度量有切片 $L^2$ 迹，足以应用。

(4)–(6) 对平移分布极限仍成立，$M_j$ 现在取关于 $(s,x,y)$ 的固定宽度滑窗分布界，允许 $s$ 导数。说明两处修改。第一，$\int f\mathcal P V$ 在将来按单位窗的光滑分割求和，$\rho^{-2}$ 可和，用 $s$ 导数只多 $n$ 的固定幂，(5) 可保留下降后的同一指数。初端有限窗要么另取普通 $f$ 界，要么使用普通片上的平滑性单列。第二，在 Green 恒等式中以远端光滑权作截断，远端边界是上节 $W$ 的远移平均。移走 $F$ 上的微分后平移分布极限使它趋零，因为极限常于 $s$，$A_N\to a_0$。这直接得到 (6)，无须先断言逐片 $W$ 有极限。每个可能的内侧解各自有某一对整数 $j,M_j$ 足够，统一取可数并。

### 3.2　显式紧支的真空方向

置 $E=Z+iU^{-1}\partial_\eta$。虽然 $E$ 未必平行，二形式
\[
                   T=E^\flat\wedge K^\flat
\]
却是全局平行，因 $\nabla(U^{-1}\partial_\eta)$ 仅取值于 $K$，可由该平坦形式的联络直接核对。又 $E^2=K^2=g_*(E,K)=0$（复双线性）。对任何真实标量波 $\psi$ 令
\[
        h_{ab}=\Re\!\left(T_a{}^c T_b{}^d\nabla_c\nabla_d\psi\right).
                                                                        \tag{9}
\]
此张量实对称、无迹、零散度并满足张量波方程：无迹由上述全零配对，散度由反对称及平坦导数可交换。因而是线性化真空。$h(K,\cdot)=0,\ h(Z,Z)=K^2_{\rm op}\psi$，这里上标表示方向导数的迭代。按曲率号差至多整体一号，
\[
                             f=-\tfrac12 K^4_{\rm op}\psi .          \tag{10}
\]
初片令 $\psi=0,\ \partial_\rho\psi=b(y)\cos(n\eta)$，其中 $b$ 如 §2.2。取初片附近的普通局部解即可，(9) 给出紧支真空约束方向，任意固定阶范数仅多项式增长。若要求接到更大初片，可在支撑外零延。证明不要求向未来继续 (9) 的具体解，后面只使用 (10) 的初始射流，任何同初值的线性化解都相同。

在 $\operatorname{supp}\chi$ 上 $\psi$ 的初始射流与
$\sin(n(\rho-\rho_0))\cos(n\eta)/n$ 的射流相同，因为后者与 $R,z$ 无关，满足 (2)。对这类函数 $K$ 即固定 $U$ 下的 $-(U\rho)^{-1}\partial_\rho$，故
\[
 K_{\rm op}^4\psi=R^{-4}
       \left(\partial_\rho^4-6\rho^{-1}\partial_\rho^3
                      +15\rho^{-2}\partial_\rho^2
                      -15\rho^{-3}\partial_\rho\right)\psi .
\]
于是 (10) 的初始值为 $R^{-4}\cos(n\eta)$ 乘 $O(n^2/\rho_0)$，其 $\partial_\rho|_{\eta,R,z}$ 值为同一函数乘
$-\tfrac12(n^4+O(n^2/\rho_0^2))$。为了估计与 $V$ 的积分，只需重作 (7)，改成权 $R^{-4}$。有 $\mathcal A R^{-4}=12R^{-4}$，故未截断的积分递推系数改为
$(k(k+1)-12)/(k+1)$，$k=3$ 即零。截断误差仍为指数小。因而
\[
 \int R^{-4}\chi A_N(\rho_0)\,dy
     =\frac{\pi R_0^{-4}}{\lambda p}(1+O(p^{-1})),\qquad
 \left|\int R^{-4}\chi\,\partial_\rho A_N(\rho_0)\,dy\right|
                                      \le C/(\rho_0p^2),
\]
$R_0$ 是 $y_0$ 的第一坐标。结论是 (9) 的实际初始方向对 (6) 左边给出
\[
                     |W(V,f;\rho_0)|\ge c\,n^4/(n\rho_0).           \tag{11}
\]
采用实扰动，检验量可为复数。对每一对整数 $j,M_j$，(6) 定义的闭集都可用 (11) 的 $\pm e^{-\sqrt n}$ 倍在任意全阶邻域打破。定理 3.1 得证。

此结论同时允许外界补给任意随初始参数变化和内侧任意无界的线性规范。它依赖精确的 (1) 和固定延拓坐标中的**线性化**可延性要求；对可延拓的真实度量族，尚不能断言其参数微分有这种迹。


## 4　真正无对称退化端上的同一障碍

**定理 4.1。** 设光滑真空 $g$ 在 $(u,x,y)$ 中为
\[
 g=g_*+O(u^\infty),\quad
        g_*=dR^2+dz^2+R^2(-2du\,dx+u^2 dx^2),\quad x\in\mathbb S^1,    \tag{12}
\]
误差及其全部固定阶导数在任一内紧横盘平坦到无限阶。不要求内侧任何 Killing 场、代数特殊性或解析性。在充分晚、固定的类空初片 $u=u_0>0$ 上，任给紧内横盘，全部光滑线性化真空约束资料中，存在光滑内侧解 $h$ 可在一条固定较小末带上经任意内侧光滑线性规范取得端上分布迹者，是第一纲。这里初片取在该末带的光滑内侧，即检验从 $u=u_0$ 到 $0$ 的整个圆周乘固定小横盘。带外补给任意。主结论也适用于实际较大初片上的数据空间，只需在其中能以任意规定的有限阶小量修正紧内方向的线性化约束缺陷，见 §4.6。

这用于 [R5-C §§12–13](R5-C.md) 的全部反例，包括任一开集上均没有额外标量曲率恒等式的那些。**不允许把该结论直接当成真实延拓在 X 中第一纲。**

### 4.1　反向出口

设
\[
                   s=x+\frac2u=\eta+\rho \pmod {2\pi}.
\]
在 $(u,s,y)$ 中
\[
              g=dR^2+dz^2+R^2(2du\,ds+u^2ds^2)+O(u^\infty).         \tag{13}
\]
因为新旧坐标的每个固定阶变换只需多项式损失，所以 $g$ 在此又有一个真实光滑出口，两者之间当然不能作跨端连续的坐标变换。这里使用双出口构造**相反绕行的测试波**，不用延拓的几何唯一性。

若 $h$ 在指定出口 $(u,x,y)$ 有分布迹，每个内紧横盘上有某一有限阶 $j$ 和某个 $M_j<\infty$，使 $h$ 每个系数作用在 $x,y$ 的切向测试上的绝对值不超过 $M_j$ 乘 $C^j$ 范数，$0<u\le u_0$ 一致。并且在 $\rho=L+t$ 平移窗中有 §3.1 所用的平移分布极限。另一方面 $h$ 在相反出口的**协变**分量可多出 $u^{-4}$，不能简单把它视为反向时钟中的小解。下面的交织避免这种错误。

### 4.2　线性算子、辛流和实二形式

简记 $T$ 为四维迹反转 $Th=h-\frac12 g\operatorname{tr}h$，故 $T^2=1$。$Jh=\operatorname{div}(Th)$，$\mathscr K Y=\mathcal L_Yg$。取线性化 Einstein 张量乘 $-2$，
\[
       \mathcal L h=T\big(\mathscr W h-\mathscr K(Jh)^\sharp\big),
   \qquad \mathscr W h=\Box_g h+2\operatorname{Rm}\cdot h,             \tag{14}
\]
其中最后缩并取通常真空波规范线性化的曲率号。$\mathcal L$ 自伴，$\operatorname{div}(\mathcal Lh)=0,\ \mathcal L\mathscr K=0$。由真空中 $J\mathscr K Y=\Box Y^\flat$，也有 $J\mathscr W h=\Box Jh$。迹反转与 $\mathscr W$ 可交换。双线性边界项取
\[
 \begin{split}
  \mathcal B_\Sigma(H,h)=\int_\Sigma\big(&
       \langle TH,\nabla_\nu h\rangle-\langle Th,\nabla_\nu H\rangle\\
       &-2(TH)(\nu,(Jh)^\sharp)+2(Th)(\nu,(JH)^\sharp)\big)dA .
 \end{split}                                                        \tag{15}
\]
$\nu$ 为统一定向单位法向，复数情形双线性延拓。直接散度给其体项 $\langle H,\mathcal Lh\rangle-\langle h,\mathcal LH\rangle$，整体定向号由 Lorentz 散度约定决定。特别任何 $Y$ 在片上有
\[
       |\mathcal B_\Sigma(H,\mathscr K Y)|
             =\left|2\int_\Sigma(\mathcal LH)(\nu,Y)dA\right|         \tag{16}
\]
只需 $H$ 在横盘内紧支。实证为把 $Y$ 在邻片一侧延成早端为零，作 Green 恒等式，再用 $\operatorname{div}(\mathcal LH)=0$。这正好容许用一个不精确满足约束的 $H$，只需其缺陷小，无须限制 $Y$ 的任何高阶导数。

下标 $*$ 表背景 (1) 对应的算子。取**实**平行二形式
$P=Z^\flat\wedge K^\flat$，$K,Z$ 如 (8)，定义
\[
       (\mathcal D V)_{ab}=P_a{}^cP_b{}^d\nabla^*_c\nabla^*_d V .
\]
它对任意 $V$ 性质为零散度但一般有迹，故须取 $T_*\mathcal D V$ 作为波规范势。由平坦性，
\[
             J_*T_*\mathcal D=0,\qquad
          \mathcal L_*T_*\mathcal D=\mathcal D\Box_* .                \tag{17}
\]
这一次选择实二形式是必要的便利，$\mathcal D^*h$ 只对 $h(K,K),h(K,Z),h(Z,Z)$ 作 $K,Z$ 方向导数，在指定出口的分布平移窗中有极限；复极化里的 $U^{-1}\partial_\eta$ 则需付角向奇异因子。式 (17) 对任意含远端截断的试验都成立。

### 4.3　反向出口的几何光学试验

固定实紧支 $a(y)$ 非零，先在 (13) 邻近 $u=0$ 求相位 $\Phi$，
\[
      g^{-1}(d\Phi,d\Phi)=0,\qquad \Phi(0,s,y)=s .
\]
$d\Phi$ 初值选 $ds$，因 $g^{us}=R^{-2}$，可解出 $\partial_u\Phi$。沿特征局部光滑求解，紧圆周与内紧横盘给统一 $u_0$。提升后的 $\Phi-s$ 周期且 $O(u^\infty)$，由初面上逐阶递推及 (13)。向量 $\nabla\Phi$ 横截每个 $u$ 片。仅在贴靠固定内盘的较大盘内运算，缩小 $u_0$ 以保证由小盘出发的相位射线均不碰侧边。

构造
\[
       H_{n,N}=e^{in\Phi}\sum_{j=0}^{N} n^{-j} A_j,\qquad n\in\mathbb N .
                                                                         \tag{18}
\]
用 $\mathscr W$ 的标准代入式，按
\[
  \mathscr T A_0=0,\qquad i\mathscr T A_{j+1}=-\mathscr W A_j,\quad
             \mathscr T=2\nabla_{\nabla\Phi}+\Box_g\Phi
\]
从 $u=0$ 积分。支撑全在上述射线管内。**边界值**取平坦算子中下列形式级数 $n^{-j}$ 的系数（先剥去 $e^{ins}$）：
\[
    n^{-2} T_*\mathcal D
           \left(e^{ins}\sum_{k\ge0}\frac{u^k a_k(y)}{(2in)^k}\right),
                      \qquad a_k\text{ 如 §2.1}.                   \tag{19}
\]
此处不需级数收敛。每一系数仅用三个相邻的 $a_k$，$P$ 在反向出口亦光滑，(8) 变成 $K=(u^2/R)\partial_u-u\partial_R-R^{-1}\partial_s$。由 (3)、(17)，(19) 在 $g_*$ 中逐项满足波输运和规范。因 (13) 平坦到全部阶，(18) 的每个 $A_j$ 在 $u=0$ 的全部导数都与 (19) 的对应系数相同；这是非特征输运逐阶唯一性的直接结果。特别
\[
                    A_j=O(u^{j-2})\quad(j\ge2)
\]
包含相应的光滑消失阶，不只指零阶界。

还需看规范在整个带中而非仅在初面。把 (18) 作为任意阶形式级数，作用 $J$ 得一阶高出的展开。由 (14) 的交换式，所得形式满足一形式波方程；其所有输运系数在 $u=0$ 都为零，由 (19) 即知。故在整带逐项为零。截断在 $N$ 处时
\[
  \mathscr W H_{n,N}=e^{in\Phi}n^{-N}\mathscr W A_N,\qquad
         JH_{n,N}=e^{in\Phi}n^{-N}JA_N .
\]
因此在反向出口中，任意固定阶**切向**导数有
\[
   \|\partial_{s,y}^{\le j}\mathcal LH_{n,N}\|_{C^0}
                      \le C_{N,j} n^{1+j-N}\,u^{N-4},
                           \qquad N\ge 5 .                           \tag{20}
\]
不要求对 $N$ 一致的解析控制。$N$ 将在需要的衰减阶之后取，但测试 $a$、相位、$u_0$ 和支撑横盘都不随 $N$ 改变。


### 4.4　精确消去末端边界项

取 $\zeta_L=\zeta(\rho-L)$，$\zeta(t)$ 在 $t\le0$ 为一，$t\ge1$ 为零。对 $h$ 满足 $\mathcal Lh=0$ 且在指定出口有端迹的情形，应用 (15) 于 $\zeta_L H$ 与 $h$。在 $L$ 足够大时
\[
 \big|\mathcal B_{\Sigma}(H,h)\big|
   =\left|\int\langle h,\zeta_L\mathcal L H+
                      [\mathcal L,\zeta_L]H\rangle_g\,dV_g\right| ,
       \qquad \Sigma=\{u=u_0\},\quad H=H_{n,N}.                      \tag{21}
\]
第一项由 (20) 有界于 $C_{N,j} M_j n^{1+j-N}$，$N\ge12$ 即足够吸收 $h$ 换到相反出口时的 $u^{-4}$，因为平移角度不损切导数。以下证明第二项在 $L\to\infty$ 时趋零，对每个固定 $n,N$ 即可。

此项仅在 $0\le t=\rho-L\le1$。先在反向出口把 $g$ 与算子换为 $g_*,\mathcal L_*$，然后将 $H$ 换为 $T_*\mathcal D V$，
\[
             V=n^{-2}e^{ins}\sum_{k=0}^{N}
                                   \frac{u^k a_k(y)}{(2in)^k}.
\]
第一种误差平坦到无限阶。第二种误差按 (19) 至少消失到 $u^{N-3}$，一次微分损失一阶。交换子上 $\partial_u^i\zeta_L=O(u^{-2i})$，$i\le2$，测度给 $du=O(u^2)\,dt$，与可能的 $u^{-4}$ 相乘仍趋零。任意固定切向分布阶同理。故只需对平坦交换子计算。由 (17)，
\[
 [\mathcal L_*,\zeta_L]T_*\mathcal D V
   =\mathcal D[\Box_*,\zeta_L] V+
      [\mathcal D,\zeta_L]\Box_*V
             -\mathcal L_*T_*[\mathcal D,\zeta_L]V .                 \tag{22}
\]
中项由 (3) 消失到足够高阶。末项配 $h$ 后把 $\mathcal L_*$ 移到 $h$ 上，因 $\mathcal L_*h=(\mathcal L_*-\mathcal L)h$，系数平坦到全部阶。分部把 $h$ 上的至多二次导数移回，误差仍趋零。这一步可完全在反向出口完成，$h$ 本身的分布界仅多 $u^{-4}$，换导数不需要 $h$ 的任何法向估计。

第一项移导即 $\int(\mathcal D^*h)[\Box_*,\zeta_L]V\,dV_*$。回到 $\rho,\eta,y$，因密度精确消去标量因子，差一负号只余
\[
        \int(\mathcal D^*h)
                     (\zeta''(t)V+2\zeta'(t)\partial_\rho|_\eta V)
                                      \,dt\,d\eta\,dy .
\]
$\mathcal D^*h$ 在 $(t,x,y)$ 中分布趋于与 $t$ 无关的极限。去掉常数模一因子 $e^{2inL}$ 后，测试函数在此坐标中 $C^\infty$ 趋于
\[
             n^{-2}a_0(y)e^{inx}\,
                              \partial_t(\zeta'(t)e^{2int}).
\]
其 $t$ 积分为零。故末端交换子项确实趋零。特别
\[
             |\mathcal B_{\Sigma}(H_{n,N},h)|
                        \le C_{N,j}M_j n^{1+j-N}.                   \tag{23}
\]

### 4.5　初片上不需要知道可延规范

取任意规范的初始约束资料 $d$，以背景 $\Sigma$ 的高斯正规坐标取标准线性化初始一阶射流 $I(d)$，即法向分量及其相应一阶规范取高斯值，切向度量和第二基本形式由资料给定。对每一个内侧解 $h$，其初始一阶射流都与 $I(d)$ 差 $\mathscr K Y$ 的初始一阶射流，可取 $Y|_\Sigma=0$：沿法向积分线性高斯条件并固定初片逐点即可。若还允许用任意线性规范改变 $h$ 再求端迹，则只多出一个可能在片上非零的 $Y$。$Y$ 在试验的紧初始支撑上有某个有限界。由 (16)、(20)、(23)，可延资料都满足
\[
   \left|\mathcal B_\Sigma(H_{n,N}, I(d))\right|
          \le C_{N,j} M n^{1+j-N}
                   \quad(n\ge1,\ N\ge12) .                        \tag{24}
\]
其中某对整数 $j,M$ 可依赖这个内侧解和选择的规范，常数 $C_{N,j}$ 仅依赖固定背景、几何光学构造与初片。若原规范不作额外改变，同一初片标记下连 $Y$ 的界都可省掉。

左边在初始数据上是已知的连续线性泛函。它不会因约束而恒小。确实令 $H=H_{n,N}$，(15) 在初片上给
\[
 \mathcal B_\Sigma(H,\bar H)
           =-2in\int_\Sigma (\nu\Phi)
                   \langle T A_0,\bar A_0\rangle\,dA+O_N(1).        \tag{25}
\]
相位射线都有同一时间方向，$\nu\Phi$ 严格同号。初端 $u=0$ 上 $A_0=-a T_*(P\,ds)^{\otimes 2}$，向量 $P\,ds$ 的平方模为 $R^{-2}$，故 $\langle TA_0,\bar A_0\rangle=a^2/(2R^4)$。沿输运只乘正因子。于是 (25) 绝对值至少 $c n$，系数独立于 $N$，只需 $n$ 足够大。$\operatorname{Re}\bar H$、$\operatorname{Im}\bar H$ 的实际资料可任选响应大的一支，但还需修正其约束。


### 4.6　片上约束的真修正

先对带内片上的任意光滑线性化约束数据空间证明定理，边界不规定任何值。记 $\mathcal C'$ 为三维真空约束的线性化。需要的事实是在紧光滑带边区域 $\Omega$ 上，对无边界约束的 $\mathcal C'$ 有保光滑的连续线性右逆，每个有限阶估计只损有限阶。背景取 $\Sigma$ 上的光滑诱导资料，$\Omega$ 含上述小横盘的闭包，边界在更大带内。

给出证明以说明这里不需无 KID 假设。先只试
\[
  \dot\gamma=f\,\gamma,\qquad
  \dot k=\mathcal L_B\gamma-\tfrac23(\operatorname{div} B)\gamma .
\]
所得四方程主部为 $-2\Delta f$ 以及 $\Delta B+\frac13\nabla\operatorname{div}B$，其余至多一阶。对 $f,B$ 取零 Dirichlet 条件，标准强椭圆边值问题的值域闭且余维有限，余核代表光滑至边，正交补上有通常逐阶估计。允许再加入有限多个固定光滑 $(\dot\gamma,\dot k)$ 方向即可填满余维。否则存在非零光滑余核 $(N,Y)$，配任意光滑到边的 $(\dot\gamma,\dot k)$ 所产生的约束变化都为零。内点测试给 KID 方程。边界任意地指定 $\dot k$，其法向通量
$Y^i(\dot k_{i\nu}-\gamma_{i\nu}\operatorname{tr}\dot k)$ 迫使 $Y=0$。标量曲率主部的边界项先任意指定 $\dot\gamma$ 的法导数，得 $N=0$，再指定切向迹得 $\partial_\nu N=0$。KID 的一阶对称导数方程和 $Y$ 的切导数零给 $\nabla Y=0$ 也在边界。由 KID 有限型延拓（Hessian $N$ 与 $\nabla^2 Y$ 由未至二阶量线性给出），沿曲线唯一性得零，矛盾。这给所需右逆。若只用一个足够小的横盘，零 Dirichlet 加横向 Poincaré 不等式本身也可消除低阶项。

取 (25) 的实或虚初始资料 $d_{n,N}$。其线性化约束缺陷是 $\mathcal L H$ 的相应法向分量乘固定光滑系数，因为背景满足约束，故任意固定阶 $l$ 的缺陷至多 $C_{l,N}n^{1+l-N}$。用上述右逆修正为精确约束资料 $\widehat d_{n,N}$，在任意预先指定的有限阶上修正误差可为 $O_N(n^{-10})$，只要 $N$ 后取充分大。全初片标记的 $\mathcal B$ 读出 (25) 只用至多一阶，测试射流大小 $O_N(n)$。将 $\bar H$ 先高斯化时，(16) 因 $Y|_\Sigma=0$ 精确无损，即使它略违约束亦成立。故至少一个实方向仍有
\[
        |\mathcal B_\Sigma(H_{n,N},I(\widehat d_{n,N}))|\ge c' n ,
              \qquad\|\widehat d_{n,N}\|_{C^m}=O_{N,m}(n^{m+1}).      \tag{26}
\]
这里 $m$ 是事先要求的初值邻域阶数。

固定整数 $M,j$。使 $N$ 大到满足修正要求及 $N>j+m+5$。在任何给定数据处，加入 $\pm n^{-m-2}\widehat d_{n,N}$ 以打破 (24)，两号至少有一成功且在邻域内。故 (24) 对所有 $n,N$ 的闭集无内点，取可数并，得定理 4.1。

若初片另在较大的资料空间中，则所需修正有两种用法。第一，(18) 的试验方向本身紧支，缺陷亦紧支在固定内紧处，只要全局线性化约束的右逆在这一类紧支源上对预定有限阶有有限阶估计，就可直接用这一逆，修正不必紧支。第二，在无 KID 过渡环上可先局部解，再延零截断并作紧支修正。比如 [R5-H H57](R5-H.md) 及 [R2-B §§14–15](R2-B.md) 的 AF 逆若用于这里，需要其实际初片或夹层换片假设成立，且**同一固定物理带**要能读出初片上的测试；局部类空带本身没有保证整片在给定时空中无因果自交。这里内带的第一纲结论不依赖这些额外的全局逆。


## 5　不用第二出口。任意光滑无膨胀零面上，保住无剪切的切向量是第一纲

另一方向的绕行波可处理**完全任意**的光滑真空背景零面，不要求接近 (1)。相应地，结论检验的是延拓时仍保住无剪切的**切方向**。这是针对稳定生成元机制而不是任意延拓的结论。

**定理 5.1。** 设 $g$ 光滑至局部零面 $\mathcal H=\{u=0\}$，$u>0$ 侧真空。给定标签 $x,y^1,y^2$ 使
\[
             g|_{T\mathcal H}=q_{AB}(y)\,dy^A dy^B,\qquad
                X=\partial_x.
\]
即 $\mathcal H$ 是全测地零面，不要求紧，也不要求 $X$ 轨道闭合。可在任意小片内选一张正深度类空盘 $\Sigma$。其上光滑线性化约束资料中，存在某个内侧光滑线性真空解经某种内侧光滑线性规范后有分布迹且满足
\[
    h(X,\cdot)|_{T\mathcal H}=0,\qquad
      \operatorname{tf}_q\big(\partial_x h_{AB}|_{\mathcal H}\big)=0  \tag{27}
\]
的，是第一纲。端迹仅涉及协变系数，不需法向导数极限。试验只用从初片至 $\mathcal H$ 的小柱形区域，不要求数据决定整柱。

例如一个真空解族连同某片光滑全测地零面按参数可微，且在将这些面和零生成方向固定的标签中，参数微分至少有相应的分布迹并与边界取迹可交换，则其切向量满足 (27)。允许将原标记到这种标签的全部内部坐标变化后再微分。特别，若要在一个全数据开集上按通常的可微映射稳定产生此类局部零面，必遇此定理阻碍。此处的可微性是实质条件。

### 5.1　任意小零片上的约束相容伴随波

将 $x$ 定向使 $g_{ux}=-b<0$，因此 $g^{uu}=g^{uA}=0,\ g^{ux}=-1/b$ 在面上成立。相位 $\Phi|_{\mathcal H}=x$，在内侧解 eikonal 方程。$\partial_u\Phi$ 初值由方程唯一解出，因其系数 $2g^{ux}\ne0$。令 $N=-\nabla\Phi$（只需面上），则 $N$ 为零、$g(X,N)=-1$、$g(N,\partial_A)=0$。逐叶构造 (18)，由 $\mathscr W$ 从零面输运，支持在小横盘及**小 $x$ 区间**内，取正深度足够小即可。类空初片可用 $u=\epsilon e^{-C x}$，因图上 $xx$ 元为 $2b C u+O(u)$，与屏幕的混合为 $O(u)$。先固定局部 $C$ 足够大再缩小 $\epsilon$。

现说明如何选择零面的各阶振幅。$A_0$ 取实、非零、仅在屏幕有分量、对 $q$ 无迹，紧支于片内。往后逐阶要求
\[
         A_j(X,\cdot)=0,\qquad
               (T A_j)(N,\cdot)=\frac1i J A_{j-1},\qquad j\ge1       \tag{28}
\]
在 $\mathcal H$ 上。右端已由低阶输运已知。对 $A_j$ 可自由取屏幕无迹部分为零。第二式的 $X$ 分量给 $\operatorname{tr}_q(A_j|_{\rm screen})/2$，其他分量给 $A_j(N,\partial_A),A_j(N,N)$，所以每次可解。由此 $JH$ 的形式展开在零面上全为零，由 (14) 的一形式波输运可知整管为零到全部形式阶数。相应 (20) 在本节只取 $C_{N,j} n^{1+j-N}$，不要求额外 $u$ 因子，因为现在不换出口。

还有一个来自约束的更强结论，
\[
                   \operatorname{tr}_q(A_j|_{\rm screen})=0
                          \quad\text{于 }\mathcal H,\quad j\ge0.      \tag{29}
\]
这里用的是 $\operatorname{Ric}_{XX}$。形式扰动 $H$ 已满足 $\mathcal L H=0$ 到全部阶，又固定了零面和其零方向到一阶（由 (28)）；故零 Raychaudhuri 在该固定面上可直接线性化。背景展开与剪切为零，记 $\nabla_X X=\kappa X$，得到
\[
         (\partial_x-\kappa)\partial_x
                            \operatorname{tr}_q H_{\rm screen}=0
\]
到全部形式阶。也可对每个有限 $N$ 先作 $g+tH_{n,N}$ 的几何微分，$X$ 在面上仍零且为法向，$\mathcal L H_{n,N}$ 的误差为 $O_N(n^{1-N})$。左端振荡相位为 $e^{inx}$，若某一振幅的迹首次非零，则其前两次切导产生的最高阶系数不能消掉。故逐项 (29)。特别 (28) 并没有引入危险的屏幕迹。

### 5.2　弱端上只剩剪切配对

取有分布迹的 $h$，暂不加 (27)。采用 (21) 的办法，改作 $\zeta(u/r)$ 在 $r\le u\le2r$ 切断，$\zeta$ 在大参数为一。微分改到一次边界流 (15) 上，相当于以 $r^{-1}\zeta'(u/r)$ 对这些切片的有向流量平均，法向和面积的组合用
\[
                     \nabla u\,\sqrt{|\det g|}\,dx\,dy
\]
即可，不要求 $u$ 切片处处类空。面上此量为 $-X\sqrt{\det q}\,dx\,dy$。在第一项里 $g^{uu}\partial_u h=O(u)\partial_u h$，以该权平均时趋零。实证为减去端迹后对 $u$ 分部，系数余界是 $C/r$ 乘长度 $r$，$h$ 减迹分布趋零。第三项的 $(TH)(\nabla u,\cdot)$ 由 (28)、(29) 也是 $O(u)$，故对 $Jh$ 中的法导数同样适用。其余项全能取分布迹。第四项直接用 $JH=e^{in\Phi}n^{-N}JA_N$，由某个端迹分布阶 $j$ 给 $O_{N,j}(M_j n^{j-N})$。

现在加入 (27)。在面上有 $\nabla_{\partial_A} X=\sigma_A X$ 及 $\nabla_X\partial_A=\sigma_A X$，所以屏幕上的 $\nabla_X h$ 恰为 $\partial_x h_{AB}$，$\nabla_X H$ 同样。涉及 $X$ 的协变分量或其这些导数为零，除了可能的 $h(X,N)$，而该项所配的 $\nabla_X H(X,N)$ 亦为零。两项的迹反转修正由 (29) 为零。故除上述 $O_{N,j}(M_j n^{j-N})$ 的第四项外，边界值只剩
\[
   \pm\int_{\mathcal H}\big(
       H^{AB}\partial_x h_{AB}-h^{AB}\partial_x H_{AB}\big)
                                  \sqrt{\det q}\,dx\,dy
       =\pm2\int_{\mathcal H}H^{AB}\partial_x h_{AB}
                                  \sqrt{\det q}\,dx\,dy=0.           \tag{30}
\]
这个等式说明仅固定屏幕的一阶无迹流就已足够。$\mathscr K Y$ 带来的初值变化仍按 (16) 估计。于是 (24) 成立。因为 $A_0$ 为真实屏幕无迹偏振，(25) 有严格正模的主项，(26) 的真约束修正及第一纲证明无需改动。证毕。


## 6　有限的真实扰动。不需要对延拓选择求导

本节给一个非线性结论。前提为 §5 的任意光滑真空背景，有一个全测地零面局部片。**不**要求片外任何几何信息。真实扰动只问从初片到同一零面标记的一侧，弱端度量只要 $C^0\cap W^{1,2}$。不要求扰动本身光滑穿界，或依参数可微。

### 6.1　共同标记与估计

用 §5 的初片 $\Sigma$、零面 $\mathcal H$ 及其间的一小闭柱 $\mathcal U$。柱可有侧边，不在侧边规定任何解或通量。$g'$ 在内部光滑真空，光滑到初片，在 $\mathcal U$ 上 $C^0\cap W^{1,2}$。写 $b=g'-g$（本节 $b$ 不再指 §5 的 $-g_{ux}$）。假设两度量下初片均类空，$\mathcal H$ 的对应端面在两度量下均零，且
\[
 g'(X,\cdot)|_{T\mathcal H}=0,\qquad
      \operatorname{tf}_{q}\partial_x(g'_{AB}|_{\mathcal H})=0.       \tag{31}
\]
例如把两个各自无膨胀无剪切的端面在各自适配坐标中对齐，这时各自的屏幕度量均不依赖 $x$，(31) 成立。这里只是固定了标签，初片上不固定法向坐标或时钟。解的上界常数可依赖 $g'$ 与其逆的一致 $L^\infty$ 界、初片分解的不退化界及 $\mathcal H$ 上 $|g'_{ux}|$ 的正下界。$C^0$ 近背景时这些自动统一。设
\[
      B=\|b\|_{H^1(\mathcal U)},\qquad
      d=(\gamma'-\gamma,k'-k)|_\Sigma,\qquad
      D=\|\gamma'-\gamma\|_{C^1(\Sigma)}
                      +\|k'-k\|_{C^0(\Sigma)}\le1.                  \tag{32}
\]
范数按固定光滑坐标或辅助 Riemann 度量取。初片的诱导资料变化 $d$ 是**有限差**，不是线性化约束的解。$I(d)$ 仍可按 §4.5 作一阶射流，以线性方式定义，不用方程成立。

**定理 6.1。** 用 §5 的试验 $H=H_{n,N}$，在 (31)–(32) 下
\[
       |\mathcal B_\Sigma(H,I(d))|
             \le C_N\{n^{1-N} B+n B^2+D^2\}.                        \tag{33}
\]
固定 $N$ 后 $C_N$ 不依赖初值扰动、内侧坐标导数的更高界、任何补给的选择，或它们随参数的变化。$n$ 来源于对测试波一次求导。式中若只知 $D$ 和 $B$，可用较宽的 $C_N(n^{1-N}B+n(B^2+D^2))$。

### 6.2　先把测试波在初片调成合适的规范

可用 $H+\mathscr K Y$ 暂时代替 $H$，其中 $Y|_\Sigma=0$，使
\[
                 (T(H+\mathscr K Y))(\nu,\cdot)|_\Sigma=0 .         \tag{34}
\]
确实只需指定 $Y$ 的一阶法导数：在正交架中 $\mathscr K Y$ 切切分量零，法法分量为相应法导的两倍，对其迹反转后恰恢复一次法导，法切分量就是其他法导。令 $Y$ 在高斯法坐标中为这些初值乘法参数，再乘宽 $c/n$ 的固定型截断。可保支撑在侧面以内，且
\[
             \|\widetilde H\|_\infty\le C_N,\qquad
             \|\partial\widetilde H\|_\infty\le C_N n,\qquad
        \mathcal L\widetilde H=\mathcal LH,\quad
                    \widetilde H=H\text{ 近 }\mathcal H
\]
其中 $\widetilde H=H+\mathscr K Y$。由 (16)，对于初片任意光滑一阶射流 $w$，$\mathcal B_\Sigma(\mathscr K Y,w)=0$，因为 $Y|_\Sigma=0$。在用 (16) 时可任意光滑延长 $w$，故无需约束。

### 6.3　把真实二阶差全部降到一阶

一律用背景联络 $\nabla$。记
\[
 \begin{split}
  U_{eij}&=\tfrac12(\nabla_i b_{je}+\nabla_j b_{ie}-\nabla_e b_{ij}),\\
  C^a{}_{ij}&=(g')^{ae}U_{eij},\qquad
     E^a{}_{ij}=(g^{ae}-(g')^{ae})U_{eij}.
 \end{split}
\]
则 $C$ 是真实联络差，$E$ 为线性联络差减真实差。两解在内侧都是真空，故有精确恒等式
\[
    (D\operatorname{Ric})_g b_{ij}
       =\nabla_a E^a{}_{ij}-\nabla_j E^a{}_{ia}
                      - C^a{}_{am} C^m{}_{ij}+ C^a{}_{jm} C^m{}_{ia}.
                                                                        \tag{35}
\]
与 $-2T\widetilde H$ 配，等价于把 $\mathcal L b$ 与 $\widetilde H$ 配。对散度分部一次，$E=O(|b||\nabla b|)$，$C=O(|\nabla b|)$，故全部体项受 $C_N n B^2$ 控制。Green 移导到 $\mathcal L\widetilde H$ 的体项则受 $C_N n^{1-N}B$ 控制。以下逐面处理所有边界项。这样避免了对一个没有任何二阶端界的真实扰动作二阶范数估计。

**零面。** 对 Green 的线性流采用 §5.2。同一证明只需 $H^{1/2}$ 切片迹；$JH=O_N(n^{-N})$ 一项至多 $C_N n^{-N}B$，(30) 的主项因 (31) 精确消去。

还需验证 (35) 的散度在零面不留下乘以未知法导数的边界项。用 $r^{-1}\zeta'(u/r)$ 平均，需估的是
\[
      (T H)^{ij}
                 \big(E^u{}_{ij}-(du)_j E^a{}_{ia}\big) .          \tag{36}
\]
光滑密度略去。$(TH)^{uj}=O_N(u)$（此处取 $n$ 固定后令 $r\to0$），故第二项以及第一项中 $i,j$ 有法向指标的那些项都趋零。令 $V^e=g^{ue}-(g')^{ue}$，它在闭柱中连续且 $H^1$，迹是某个函数 $c$ 乘 $X^e$，由共同零方向即得。将 $V$ 替为迹的常法向延长，所生误差趋零，因为
\[
   r^{-1}\|V-V|_{\mathcal H}\|_{L^2(0<u<2r)}
                      \|\nabla b\|_{L^2(0<u<2r)}
       \le C \|\partial_u V\|_{L^2(0<u<2r)}
                      \|\nabla b\|_{L^2(0<u<2r)}\longrightarrow0 .
\]
剩下 $X^e U_{eij}$ 对切向 $i,j$ 只含切导数。$b(u)$ 在小内盘以 $H^{1/2}$ 收敛到迹；这是普通 $H^1$ 切片迹定理，亦可由平移连续性和一个固定有界延拓算子得到。$c\in H^{1/2}$，故与切导数配对可取极限。面全测地给 $\nabla_iX\in\mathbb R X$ 及 $\nabla_i\partial_j$ 切向，由 $b(X,\cdot)|_{T\mathcal H}=0$，
\[
             X^e U_{eij}|_{\mathcal H}
                       =-\tfrac12(\nabla_X b)_{ij}|_{\mathcal H}.
\]
它的 $X$ 分量为零，屏幕部分只剩纯迹，由 (31)。$TH$ 在该面屏幕上无迹，故 (36) 消失。这里没有使用 $g'$ 的法导数迹，也不需要令 $g_{ux}=g'_{ux}$。

**初片。** 在初片附近用背景高斯时间 $t$，取 $k=\frac12\partial_t\gamma$ 的号。$g'$ 的 lapse 和 shift 记 $\alpha,\xi$，$b_{0i}=\gamma'_{ij}\xi^j,\ b_{00}=1-\alpha^2+|\xi|_{\gamma'}^2$，本段 $i,j$ 仅指初片切向指标。记 $\dot k[b]$ 为初片第二基本形式对 $g$ 的线性化。直接用 $\partial_t\gamma'=2\alpha k'+\mathcal L_\xi\gamma'$，
\[
 \begin{split}
    \dot k[b]&=\tfrac12(\partial_t b_{ij}-
                      (\mathcal L_{b_0^{\sharp_\gamma}}\gamma)_{ij})
                          +\tfrac12 b_{00} k_{ij},\\
    \dot k[b]-(k'-k)
          &=(\alpha-1+\tfrac12 b_{00})k+(\alpha-1)(k'-k)
              +\tfrac12(\mathcal L_\xi\gamma'
                        -\mathcal L_{b_0^{\sharp_\gamma}}\gamma).
 \end{split}                                                        \tag{37}
\]
末项恰为两空间联络差乘 $b_0$，不含 shift 的导数。第一项括号是 $O(|b|^2)$，故总差至多 $C(|b|^2+D|b|)$。分部的非线性流与 (36) 同形，$u$ 换为 $t$。由 (34) 仅余
\[
      (T\widetilde H)^{ij}
                  (g^{0e}-(g')^{0e})\,U_{eij}.
\]
$e$ 切向时 $|U_{eij}|\le C(D+|b|)$；$e=0$ 时
$U_{0ij}=-\dot k[b]_{ij}-b_{00} k_{ij}/2$，同样有此界。故此流积分至多 $C_N(B^2+D^2)$，由普通迹界。线性流中把 $b$ 的实际射流换成高斯射流，(16) 精确不变，因高斯化时 $Y|_\Sigma=0$。最后把 $\dot k[b]$ 换成 $k'-k$，由 (37) 只损 $C_N(B^2+D^2)$：变化只在法向一阶射流，故测试波不用求导。所得正是 (33)。证毕。


### 6.4　精确的非线性约束资料与平方根代价

**推论 6.2。** 在给定光滑背景下，给初片任意固定阶数 $m$，任意 $\alpha>1/2$。存在一列真实光滑真空约束改动 $d_n\to0$ 于 $C^m$，使得对所有满足 (31) 的真实带内解及任意标记选择，同时有
\[
     \frac{\|g'_n-g\|_{H^1(\mathcal U)}}{\|d_n\|_{C^m}^{\alpha}}
                           \longrightarrow\infty                     \tag{38}
\]
（如无该类延拓，读为下确界 $+\infty$）。统一要求 (32) 前的零阶比较界，不要求任何统一一阶上界或更高阶界。资料可沿子列改成在全部固定阶同时收敛，并使 (38) 同时适用每个固定 $m$ 和 $\alpha>1/2$。

**证明。** 取整数 $s\ge m+5$。§4.6 的固定分块右逆同样可在 $H^s$ 度量和第二基本形式、$H^{s-2}$ 约束指标中使用：零 Dirichlet 的椭圆块差两个导数，有限维补空间固定光滑。非线性约束映射在这里光滑。在该块及固定有限维补空间中应用隐函数定理，精确切方向 $\widehat d_{n,N}$ 有
\[
   d_n=\epsilon\,\widehat d_{n,N}+r_n,\qquad
          \|r_n\|_{H^s}\le C_{s,N}\epsilon^2 n^{2s+2},\quad
                    \|d_n\|_{H^s}\le C_{s,N}\epsilon n^{s+1}.
\]
取 $\epsilon n^{s+1}$ 足够小即可。以 $\gamma$ 的标量倍数和 $B$ 的纵向无迹导数作椭圆块未知量，非线性化后主部仍强椭圆，带有固定光滑的真初始方向作为系数，通常逐阶边界正则给光滑解。这里固定 $N$ 需足够大用于 $s$ 阶的 (26)。

令 $\epsilon=n^{-p}$，先取
\[
           p>2s+4,\qquad p(\alpha-\tfrac12)>\alpha(s+1).
\]
再取 $N$ 足够大且 $N>p+3$，最后令 $n\to\infty$。由 (26)，
\[
      |\mathcal B_\Sigma(H_{n,N},I(d_n))|\ge c\epsilon n
\]
因为修正误差至多 $C_N n\|r_n\|_{H^s}=o(\epsilon n)$。$D^2=o(\epsilon n)$。代回 (33) 得
\[
                    B\ \ge\ c_{s,p,N}\sqrt\epsilon .                 \tag{39}
\]
事实上若 $B\ge1$ 已成立，否则 $n^{1-N}B=o(\epsilon n)$。故得 (38)。取 $m$ 上升、$\alpha\downarrow1/2$，每步 $n$ 足够大使所需下界大于步数，所有前面较低阶范数都更小，得到最后一句。还可将改动中心扩成真实数据开片：对同一测试波，只要再动 $o(\epsilon)$ 的 $C^1$ 资料，或足够小的固定倍数 $\epsilon$，主读出仍未丢失。

这个推论否定了通常在给定光滑退化带上期待的局部 Lipschitz 稳定性，也否定任意固定有限阶损失下 $\alpha>1/2$ 的 Hölder 稳定性。入射能量来源、标记和选择可随初值任意改变。若初片确实来自标准 AF 发展的无因果自交局部 Cauchy 盘，可按 [R5-H H57](R5-H.md) 的精确局部延展及有限阶估计在原 X 内作相同检验，所需有限阶损失预先计入 $s$；这里并不由局部带自动推断给定初始切片有这一性质。

### 6.5　更弱的稳定性指标

若所有候选还光滑到端，只假设某个有限负阶 Sobolev 范数的 Hölder 稳定，也有相应排除。精确地，设有初片全阶开集 $\mathcal O$，在同一标记柱上对每个初始资料指定一个光滑到边的真空解，其初片按该资料标记，末面均有同一 $X$ 且屏幕度量与 $x$ 无关。局部有
\[
         \|g(d')-g(d)\|_{H^{-a}}
                   \le C\|d'-d\|_{C^m}^{\alpha},\qquad\alpha>1/2 ,
\]
允许 $a,m,C$ 有限。这里负阶范数取 $L^2$ 枢轴下正阶 Sobolev 空间的对偶。则此开集不存在。取固定足够大的 $k$ 使 $\alpha(k-1)/(k+a)>1/2$。以 $H^k$ 范数整数上界分层，每层在 $\mathcal O$ 内闭，因有界弱紧性和负阶连续性。Baire 给一个更小非空开集有统一 $H^k$ 界。插值给 $H^1$ 的指数仍大于 $1/2$，其余零阶比较界缩开集即可统一，违反 (38)。在普通光滑局部约束空间用 §4.6 的局部图即可，按完整光滑到边数据的 Fréchet 拓扑取 Baire。这里的正负阶插值亦可直接由固定有界延拓算子和常规光滑化分频得到。

**仍缺的量词。** (38) 给出的 $\sqrt\epsilon$ 本身趋零。仅有上半连续的一组弱图、或某一低阶能量有统一上界，不能推出上述 Hölder 条件。更不能把高阶初值空间的剩余集直接当成一组可微选择的端面。要用 (33) 达到完整证明，或需强于平方根的响应控制，或需能把式中的二次项变为有符号或更小的量，或找到完全不同的动力学。


## 7　再转向反例。让反向回路沿非紧屏幕漂走

§§2–4 说明平坦退化带的反向绕行保留了强记忆。存在一个不同的精确真空候选，使这一记忆在固定横盘中退出。这里把它的标量动力学完全算出，以检查何种稳定性可能真实存在。结果是所有非零圆频在一个开截断模型上稳定光滑抵达，但均值模恰好有独立的强阻碍。这不是带物质场的替代原题。

### 7.1　一个有横向漂移的真空端

设 $b>0,\ k=2b$，$c$ 为任意常数，
\[
   \Gamma=z^2+b^2,\qquad Q=z^2+cz-b^2,\qquad E=Q/\Gamma.
\]
取 $z$ 在 $Q$ 大根的右方，$\phi\in\mathbb R,\ x\in\mathbb S^1$，考虑
\[
 g=\Gamma(-2du\,dx+u^2dx^2)
                 +E^{-1} dz^2+E(d\phi+k u\,dx)^2 .                  \tag{40}
\]
度量光滑穿过 $u=0$，有闭生成元，$g^{-1}(du,du)=-u^2/\Gamma$。$\phi$ 取实数不作周期化，这对稳定性结论至关重要。

**核验真空。** 写 $dr=dz/\sqrt E,\ f=\sqrt\Gamma,\ a=\sqrt E$，$g=dr^2+f^2 h+a^2(d\phi+\mathcal A)^2$，$h=-2du\,dx+u^2dx^2$ 的 Ricci 为 $h$，$d\mathcal A=k\,du\wedge dx$。在水平提升架由 Koszul 公式的圆丛分解可得各对角 Ricci，按 $rr$、单位竖向、水平 $h$ 系数次序为
\[
   -2f''/f-a''/a,\qquad
   -a''/a-2f'a'/(fa)-a^2k^2/(2f^4),\qquad
   1-ff''-(f')^2-ff'a'/a+a^2k^2/(2f^2).
\]
撇为 $r$ 微分。核验符号可用 $H=dr^2+f^2h,\ \mathcal F=d\mathcal A$，水平部
$\operatorname{Ric}_H-a^{-1}D_H^2a-\frac12a^2\mathcal F_{i\ell}\mathcal F_j{}^\ell$，单位竖部 $-a^{-1}\Box_H a+\frac14a^2\mathcal F_{ij}\mathcal F^{ij}$；$\mathcal F^2=-2k^2/f^4$。混合项因 $\operatorname{div}_H(a^3\mathcal F)=0$ 为零。代入前三式，前两个数同为
\[
                  -E_{zz}/2-zE_z/\Gamma-2b^2 E/\Gamma^2=0,
\]
第三个为 $1-E-zE_z+2b^2 E/\Gamma=(\Gamma+Q-zQ_z)/\Gamma=0$。这给真空。

仍设 $\rho=1/u,\eta=x+\rho$，另置 $\theta=\phi-k\log\rho$。有
\[
      g=\Gamma\rho^{-2}(-d\rho^2+d\eta^2)
                        +E^{-1}dz^2+E(d\theta+k\,d\eta/\rho)^2.     \tag{41}
\]
相位 $x=\eta-\rho$ 与 $s=\eta+\rho$ 的特征均恰为零。它们的法向线取 $\rho$ 为参，$z$ 不变，分别有
\[
       \frac{d\eta}{d\rho}=\pm 1,\quad
       \frac{d\theta}{d\rho}=\mp k/\rho,\quad
           \frac{d\phi}{d\rho}=
                 \begin{cases}0&(x\text{ 不变}),\\
                              2k/\rho&(s\text{ 不变}).
                  \end{cases}
\]
所以第二出口的固定屏幕紧片沿第一出口的屏幕跑到无穷远。§2 的坏向驻留试验不再能紧支于固定的 $(z,\phi)$ 盘内。这提供了一个真正的反例搜索方向，不只是在一个周期坐标内改写参数。

### 7.2　无均值标量波全部光滑抵达

为隔离上述效应，固定闭区间 $I$ 紧含于 $Q>0$ 的右分支，在 $z$ 两端取齐次 Dirichlet。此条件只用于本节标量动力学试验，未称为真空外填。取 $\rho=1$ 起光滑、$\theta$ 紧支、在 $I$ 端点附近为零的初值，$\eta$ 周期。由 (41)，标量波为
\[
 f_{\rho\rho}= C_\rho^2 f+\rho^{-2} \mathcal A f,\quad
 C_\rho=P-(k/\rho)D,\quad P=\partial_\eta,\quad D=\partial_\theta,\quad
 \mathcal A=\partial_z(Q\partial_z)+V D^2,\quad V=\Gamma^2/Q.         \tag{42}
\]
**命题 7.1。** 若初值的两项均无 $\eta$ 零模，$f$ 在 $(u,x,z,\phi)$ 中光滑到 $u=0$，在每个紧 $(z,\phi)$ 域上每个给定阶的估计只需初值有限阶和相应的指数权。这里没有假定横向解析衰减。即使在固定 $z$ 条带无限期反射，所有非零圆频的坏向都能完全移出固定观察片。

**第一步，权能量。** 对任意实数 $\beta$，用 $\|\cdot\|_\beta$ 表示乘 $e^{\beta\theta}$ 后的平直 $L^2(dz\,d\theta\,d\eta)$ 范数。置
\[
     \mathscr E_\beta^2=\|f_\rho\|_\beta^2+\|C_\rho f\|_\beta^2
          +\rho^{-2}\big(\|\sqrt Q\,f_z\|_\beta^2+
                                  \|\sqrt V\,Df\|_\beta^2\big).
\]
在有限区间普通能量给光滑存在，$\theta$ 传播至多 $O(\log\rho)$。对该能量微分，$C_\rho$ 的分部权误差为 $O_\beta(1/\rho)$，$\rho^{-2} VD^2$ 的权误差按 $\rho^{-1}D f$ 与 $f_\rho$ 配对，$\partial_\rho C_\rho=kD/\rho^2$ 也只损 $O(1/\rho)$。故
\[
        \mathscr E_\beta(\rho)\le
                 \rho^{M_\beta}\mathscr E_\beta(1).
\]
$P,D,\mathcal A$ 都与演化方程可交换，反复作用后仍满足 Dirichlet，由 (42) 及边界兼容性逐阶可知。相同的 $M_\beta$ 适用于任意阶。无零模使 $\|f\|_\beta\le\|Pf\|_\beta\le C\mathscr E_\beta$。于是所有 $P,D,\mathcal A$ 的多项式作用后 $f,f_\rho$ 的权范数均有同阶多项式上界，$z$ 的其他导数可由一维椭圆公式恢复。$P^{-1}$ 在这一空间中一致有界。

### 7.3　不丢阶数的双向渐近分解

置 $w_\sigma=(f+\sigma P^{-1} f_\rho)/2$，$\sigma=\pm1$。$w'=Lw$（此处撇为 $\partial_\rho$），
\[
 \begin{split}
 w_\sigma' &= \sigma P w_\sigma-
        \sigma k\rho^{-1} D(w_++w_-)
             +\frac{\sigma}{2\rho^2}P^{-1}(k^2D^2+\mathcal A)(w_++w_-),\\
          L&=L_0+\rho^{-1}L_1+\rho^{-2}L_2,\qquad
    L_0=\operatorname{diag}(P,-P),\quad
    J=\operatorname{diag}(-kD,kD).
 \end{split}
\]
对每一 $N$ 可取由 $P,P^{-1},D,\mathcal A$ 的实多项式作系数的矩阵
$T_N=1+\sum_{j=1}^N\rho^{-j}T_j$，使
\[
   \partial_\rho T_N+T_NL-(L_0+\rho^{-1}J)T_N
              =\rho^{-N-1}S_N+\rho^{-N-2}\widetilde S_N .           \tag{43}
\]
只作有限阶恒等运算。第一阶由 $L_1-J$ 的非对角部用 $\pm2P$ 求 $T_1$ 的非对角。往后第 $j$ 阶为
\[
       [T_j,L_0]+T_{j-1}L_1-JT_{j-1}
                    -(j-1)T_{j-1}+T_{j-2}L_2=0 .
\]
先用对角式解 $T_{j-1}$ 的未知对角，系数 $-(j-1)$；再用非对角式解 $T_j$ 的非对角。各阶取相容的选择。

相应的对角传播为
\[
       (U_\sigma A)(\rho,\eta,\theta,z)
                  =A(\eta+\sigma\rho,\theta-\sigma k\log\rho,z).
\]
它和逆在 $\beta$ 权中至多增长 $\rho^{|\beta k|}$。对 (43) 乘 $w$，由第一步知
$\partial_\rho(U^{-1}T_Nw)$ 在任意给定阶权范数中为
$O(\rho^{-N-1+M_\beta+|\beta k|})$。任取 $N$ 足够大即可从无穷远积分。所得极限 $A_\pm$ 不依赖足够大的 $N$，因 $T_{N+1}-T_N$ 是更高一次的负幂；取不同 $\beta$ 时也由无权局部极限的唯一性相同。故 $A_\pm$ 的各阶导数带每种 $e^{\beta\theta}$ 权都平方可积。

逐阶用 $T_N$ 的形式逆，还原 $f$。对任意预定有限阶，其渐近式可写作
\[
        \sum_{\sigma=\pm1}\sum_{j=0}^{J}
              \rho^{-j} A_{\sigma,j}(\eta+\sigma\rho,
                                          \theta-\sigma k\log\rho,z), \tag{44}
\]
系数由 $A_\sigma$ 施以上述多项式算子得到，具相同指数权性质。严格地，先选 $N$ 大到让还原误差是所需任意逆幂，再删掉 $J$ 以后的项。有限阶 $P,D,\mathcal A$ 的导数同理，$\partial_\rho$ 导数由 $w'=Lw$ 和 (43) 递推，任一给定阶仍能先取足够大的 $N$。所以这是通常带导数的展开，不是对固定模数逐项取极限。

回到原坐标，$\sigma=-1$ 给 $A_{-,j}(x,\phi,z)$，$\sigma=+1$ 给
\[
                     A_{+,j}(x+2\rho,\phi-2k\log\rho,z).
\]
后者在任意 $\phi$ 内紧集上带全部固定阶导数快于每个逆幂衰减，因为 $k>0$ 且可取任意负的指数权。$\partial_u$ 只损固定的多项式。由此在 $u=0$ 得光滑迹及全部 Taylor 系数，命题证毕。


### 7.4　均值支只要在一小块有界，就必须完全消失

**命题 7.2。** 对 §7.2 同一类初值，若 $f$ 在 $(u,x,z,\phi)$ 的某一个非空开端片有局部分布迹，甚至只在每张 $u$ 片上作为该开片的分布有统一有限阶界，则初值两项必无 $\eta$ 零模。故在此精确模型的标量全空间，抵达任意一个开片的可延资料恰是无均值子空间。并非仅给出某一孤立失稳解。

令 $\tau=\log\rho$。零模 $f_0=e^{\tau/2}v$ 满足
\[
  v_{\tau\tau}+A v=0,\qquad A=-\partial_z(Q\partial_z)
                         -(V+k^2)D^2-\tfrac14 .                     \tag{45}
\]
$A$ 取 $z$ 的 Dirichlet 自伴实现。若 $Q$ 的两根是 $z_+>z_-$，则
$Q/(z-z_+)^2>1$ 在 $I$ 上一致。分部或配方给
$\int (z-z_+)^2 |l'|^2 dz\ge\frac14\int |l|^2 dz$。故在 $\theta$ 的频率 $\xi$ 上
\[
                 A_\xi\ge a+(k^2+v_0)\xi^2,\qquad a,v_0>0 .          \tag{46}
\]
对观察坐标 $\phi$，置 $w(\tau,\phi,z)=v(\tau,\phi-k\tau,z)$。其时间谱只落在
$\lambda=\pm\sqrt{\lambda_j(A_\xi)}-k\xi$ 上。因此由 (46)，存在 $\delta>0$ 使 $|\lambda|\ge\delta$。严格地，与任何固定 $L^2(\phi,z)$ 测试 $d$ 配对，$F(\tau)=\langle w(\tau),d\rangle$ 是一个有限复测度的 Fourier 变换，谱在该闭集。用 $A_\xi$ 的本征展开和两符号解式，对初始资料及 $d$ 在 $\xi,j$ 上取 Cauchy 即得总变差有限。

现给出所需的一侧谱隙事实。若 $F(t)=\int e^{-i\lambda t}d\mu(\lambda)$，有限测度的支撑避开某非空实开区间，而 $F(t)=O(e^{-\epsilon t})$ 于 $t\to+\infty$，则 $\mu=0$。确实其 Cauchy 变换在上半平面可由 $F(t)$ 在 $t>0$ 的 Laplace 积分表示，故延到实轴下方的条带。经谱隙继续，必与原测度的下半平面 Cauchy 变换在整个负侧条带相同。于是两侧差的分布边值为零。该差正是测度的 Poisson 卷积乘常数，故测度为零。

由命题 7.1，非零圆频部分已经光滑到端。故若在某小片上总和有界，取其中积形小片、对 $x$ 取积分一的测试以读出零模，便有对所有支撑在相应 $(\phi,z)$ 小片内的光滑 $d$，
\[
                         |F(\tau)|=O_d(e^{-\tau/2}).
\]
谱隙事实使其对所有 $\tau$ 为零。还须说明零模不能只在该片不可见。把 $w$ 在时间上作任意紧谱截断。由 (46)，仅有有界的 $\xi$ 和有限个 $j$ 可以出现，因 $|\lambda|\ge(\sqrt{k^2+v_0}-k)|\xi|$，且 $\lambda_j(A_\xi)\ge\lambda_j(A_0)\to\infty$。这些 $z$ 常微分本征函数在每个内紧区间可统一实解析延拓到小复邻域：本征值有界，方程系数解析且统一，初值由归一化与一维椭圆界一致控制。$\phi$ 亦是有界频率。故每个紧谱截断在每个时刻为 $(\phi,z)$ 实解析函数，既然在一小片为零，必恒零。逐次放开谱截断即 $w=0$。命题证毕。

这次否定尝试给出了一种可精确计算的局部稳定机制：非紧横向的**对数漂移**把所有非零圆频的反向振荡从观察片带走，而无需任何角频率间隙或解析初值。然而零模并非可以删去的规范条件，Dirichlet 墙也没有给出真实真空带外。特别不能把本节的标量结论转换成原题的反例。若要用此机制，还需处理真实真空的约束、非线性产生的均值、同向屏幕剪切以及非紧横向几何。


## 8　完整横向层的分类。漂移方向会自行闭合

上一节起作用的是一条**非紧**横向平移。若补成完整横向面的闭生成元退化带，真空方程会迫使内在横向轴对称，非平凡的漂移方向一定有闭轨道。这里不预设轴对称，也不从横向对称外推内部 Killing。

### 8.1　结论与几何输入

令 $(B,q)$ 为连通无边完整二维曲面，$K$ 是 Gaussian 曲率。给定光滑实一形式 $\sigma$ 和正函数 $l$ 满足
\[
  D_i\sigma_j+D_j\sigma_i=Kq_{ij}-2\sigma_i\sigma_j,\qquad
   |d\log l-2\sigma|^2\le K+|\sigma|^2 .                             \tag{47}
\]
这是 [R5-C §16](R5-C.md) 得到的闭生成元退化带两条方程，$2\pi l$ 是原归一参数下的周期。这里以 (47) 自身为假设。不处理有例外纤维的商奇点。

**定理 8.1。** 若 $B$ 紧，则 $q$ 平坦、$\sigma=0$ 且 $l$ 常数。若 $B$ 非紧，则也有这个平凡分支，除此之外 $B$ 共形于平面，存在实常数 $b,c,A$，$A\ge0$，及沿一个圆的坐标 $\theta$，使在唯一的轴点之外有
\[
 \begin{split}
      q&=\frac{dz^2}{E}+E\,d\theta^2,\qquad
       \sigma=\frac{z\,dz+b E\,d\theta}{z^2+b^2},\\
      E&=\frac{A(z^2-b^2)+c z}{z^2+b^2},\qquad z_+<z<\infty .       \tag{48}
 \end{split}
\]
$z_+$ 是最右非负根；当 $A=0$ 时须 $z_+=0,\ b\ne0,\ c>0$。$E$ 在此有单零点，$\theta$ 的周期取光滑封口所需的值。特别 $d\sigma$ 可以非零，但沿角向的运动不能取为沿完整实直线的平移。若 $l$ 有统一上界，只有平坦分支。

置 $\varphi=\log l$。由迹式 $K=|\sigma|^2+\operatorname{div}\sigma$ 及不等式得
\[
      \operatorname{div}(l^4\sigma^\sharp)
                         \ge l^4(2|\sigma|^2+|d\varphi|^2).          \tag{49}
\]
积分即得紧情形。非紧转至单连通 Riemann 覆盖，仍然完整且 (47) 保持。对紧支实函数 $\chi$ 有
\[
       \int (|d\chi|^2+K\chi^2)=\int |d\chi-\chi\sigma|^2\ge0 .
\]
应用 [Bérard–Castillon，定理 1.1](https://arxiv.org/pdf/1111.5928#page=2)，取非负号 Laplacian、参数 $a=1>1/4$、$W=0$，得至多二次面积增长、有限拓扑和紧 Riemann 曲面去有限点的共形类型。故单连通非紧覆盖共形于整个复平面。若 $l$ 有界，用通常在距离 $[R,R^2]$ 上关于对数线性衰减的截断 $\chi_R$，二次面积界给 $\int|d\chi_R|^2\to0$。用 $\chi_R^2$ 乘 (49)，交叉项由 Cauchy 一半吸收，故 $\sigma=d\varphi=0$。这一步不要求 $d\sigma=0$。

### 8.2　无周期上界时的曲率积分

还有
\[
    \int_B |\sigma|^2\,dA<\infty,\quad \int_B |K|\,dA<\infty,\quad
              \int_B K\,dA=\int_B|\sigma|^2\,dA\le 2\pi .           \tag{50}
\]
先把 $B$ 视为单连通覆盖。以一点为心令 $L(r)$ 为距离圆长。由 [同文径向分部估计](https://arxiv.org/pdf/1111.5928#page=6)（$L'(r)\le2\pi-\int_{B_r}K$ 的含割迹版本），用 $f=(1-r/R)_+$ 得
\[
                      \int K f^2\le 2\pi-2\,\frac{|B_R|}{R^2}.
\]
由 $\int f^2|\sigma|^2=\int f^2 K+2\int f\langle df,\sigma\rangle$ 及二次面积界即得第一式。因 $K\ge-|\sigma|^2$，同一径向上界给正部亦可积。最后用对数截断代入迹式取极限得 (50)。

以下设 $\sigma\not\equiv0$，$m=\int K/(2\pi)\in(0,1]$。用全局共形坐标 $w=\xi+i\eta$，$q=e^{2\lambda}|dw|^2$。在 $|w|\to\infty$ 有
\[
             \lambda(w)=-m\log|w|+U(1/w),                           \tag{51}
\]
其中 $U$ 在零点邻域为 $L^1$，其分布 Laplacian 为 $L^1$ 函数，不含原子。由 [Troyanov，Huber 定理 1.1(iii)](https://sma.epfl.ch/~troyanov/Papers/MathAnnalen92.pdf#page=5) 对完整光滑有限绝对全曲率面即得，变换端坐标只多光滑项。对数系数由 $-\Delta_{\rm eucl}\lambda=e^{2\lambda}K$ 在大圆积分确定，$U$ 无原子故小圆通量趋零。

记 $C_R=\{R<|w|<2R\}$，$\fint$ 为欧氏平均。对每个有限 $p$ 有
\[
   \left(\fint_{C_R} e^{p|\lambda+m\log R|}\right)^{1/p}
           \le R^{o(1)},\qquad
    \left(\fint_{C_R}|\nabla\lambda|^a\right)^{1/a}
                      \le C_a/R\quad (1\le a<2).                   \tag{52}
\]
进一步 $\lambda+m\log|w|$ 在固定比例环上减均值的振荡趋零于每一有限 $L^p$ 平均，且其正负指数的平均有界。可在 $1/w$ 盘写 $U$ 为 $L^1$ 密度的对数位势加光滑调和项。小环尺度为 $r=R^{-1}$，$|\zeta|\le4r$ 内的源质量趋零，核写成 $\log r+\log|z/r-\zeta/r|$，后者经 Jensen 的固定指数可积性一致，梯度的 $a<2$ 次方同样可积。外部源对小环的缩放振荡及缩放梯度由 $Cr/|\zeta|$ 支配，趋零。均值为 $o(|\log r|)$ 由截断核即得。固定改变环的比例不影响结论。


### 8.3　两个整函数的次数

令 $B_0=*d\sigma$，并在 $w$ 平面置
\[
         V=\sigma_\xi+i\sigma_\eta,\qquad \Psi=K+i B_0 .
\]
$\int_{\mathbb C}|V|^2d\xi d\eta<\infty$ 由 (50)。取光滑复函数 $F$ 使
\[
                   2\partial_{\bar w} F=V,\qquad
                      \nabla F\in L^2(\mathbb C).
\]
存在性由平面 Fourier 乘子求梯度再积分，差一复常数。其环均值至多 $O(1+\sqrt{\log R})$，按二进环的均值差由梯度 $L^2$ 控制后求和即可。环上减去均值的振荡在任意有限 $L^p$ 平均中趋零，且取任何固定指数后仍有一致平均界，由固定环上二维 Trudinger 不等式与梯度能量趋零得到。特别 $\fint_{C_R}e^{p|F|}\le R^{o(1)}$。

(47) 的无迹部分及一次交换导数给
\[
  2\partial_{\bar w}V=4\lambda_{\bar w}V-V^2,\qquad
                      2\partial_{\bar w}\Psi=-3V\Psi .              \tag{53}
\]
为核验第二式，可在点的定向正交标架中写
$D_i\sigma_j=K q_{ij}/2-\sigma_i\sigma_j+B_0\varepsilon_{ij}/2$。交换 $D_1,D_2$，实部和虚部的等式分别为
$K_1-(B_0)_2=-3K\sigma_1+3 B_0\sigma_2$、
$K_2+(B_0)_1=-3K\sigma_2-3 B_0\sigma_1$。故下列为整函数：
\[
                    H=e^{-2\lambda+F}V,\qquad
                       G=e^{3F}\Psi .                               \tag{54}
\]
第一式的无迹计算按 $\sigma_{\bar w}=V/2$，即
$\partial_{\bar w}(V/2)-2\lambda_{\bar w}V/2=-V^2/4$。这给出 (53) 第一式。

由 (52)、$V$ 平方可积及 Cauchy 不等式，
\[
          \int_{C_R}|H|\le R^{1+2m+o(1)}.
\]
按任意整函数的圆周 Taylor 系数估计再对半径积分，$H$ 是次数 $d\le2m-1\le1$ 的非零多项式。对 $G$ 不必先假设 $B_0$ 可积，因为由迹式及外微分，
\[
    e^{2\lambda}\Psi=2\partial_w V+|V|^2,\qquad
       G=e^{2F}\big(2H'+(4\lambda_w-2F_w+\bar V)H\big).
\]
(52) 的第二式可取 $a=3/2$，配 $e^{2F}$ 的第三矩平均即得
$\int_{C_R}|G|\le R^{1+d+o(1)}$。故 $G$ 为次数至多 $d-1$ 的多项式。因 $m>0$，$G$ 不可能恒零。只能
\[
             m=1,\qquad H=h\,w,\quad h\ne0,\qquad G=\mathrm{const}\ne0 ,
                                                                        \tag{55}
\]
其中已把唯一单零点平移到 $w=0$。

### 8.4　无穷端的非零角模指数消失

在穿孔平面取 $w=e^{s+i\theta}$。令
\[
         a=\lambda+s,\quad f=e^F/h,\quad
            f=p+i r,\quad L=\log f,\quad \psi=\Im L .
\]
$L$ 取由 $F$ 确定的全局支。于是 $q=e^{2a}(ds^2+d\theta^2)$，并有常数 $C\ne0$ 使
\[
  (\partial_s+i\partial_\theta)f=e^{2a},\quad
       \sigma_s+i\sigma_\theta=e^{2a}/f,\qquad
                 \Psi=C/f^3.                                       \tag{56}
\]
第一式由 $2\partial_{\bar w}e^F=e^{2\lambda}H$。令 $\partial_\pm=\partial_s\pm i\partial_\theta$。用上节迹和外微分关系在柱坐标中直接代入 (56)，得
\[
              \partial_+L=e^{2a-L},\qquad
                  \partial_-(a-i\psi)=C/(2f^2).                    \tag{57}
\]
确实 $C/f^2=\partial_-(2a-L)+e^{2a}/\bar f$，最后一项即 $\partial_-\bar L$。

先证明在末柱 $s\to\infty$ 上
\[
        |f|^{-1}+e^{2a}/|f|\longrightarrow0,\qquad
        a,L=o(s),\qquad
          \partial^\alpha a,\partial^\alpha L\to0\quad (|\alpha|\ge1).
                                                                        \tag{58}
\]
在固定长整圆窗上减各自均值 $\bar L,\bar a$，前述估计给 $L-\bar L,a-\bar a$ 的所有有限次平均趋零，所有固定绝对指数平均有界（$m=1$）。且 $\nabla L,\nabla a$ 的 $L^{3/2}$ 范数趋零。故 (57) 第二式的平均趋零，而
\[
                   \fint f^{-2}=e^{-2\bar L}(1+o(1)).
\]
$C\ne0$ 给 $e^{-\Re\bar L}\to0$。第一式同理给 $e^{2\bar a-\Re\bar L}\to0$。两式右边因而在任意有限 $L^p$ 都趋零。在稍小窗对第一式用 Cauchy–Riemann 算子内估计得 $L-\bar L\to0$ 于 $W^{1,p}$，继而第二式给 $a-\bar a$ 同样结论。取 $p>2$ 迭代即得 (58)。

再置 $U=\partial_\theta L,\ W=\partial_\theta(a-i\psi)$。两者在各圆周上均值为零。(57) 给
\[
     \partial_+ U=e^{2a-L}(2\Re W-U),\qquad
                     \partial_- W=-C f^{-2}U .                      \tag{59}
\]
因此二者带全部固定阶导数皆 $O(e^{-\epsilon s})$，可取某固定 $\epsilon>0$。给出证明以排除仅有沿子列衰减的漏洞。对 $s\ge S$ 上的非零圆频，$\partial_\pm$ 的齐次传播指数为正负整数。稳定模从 $S$ 积分，非稳定模用有界性自无穷积分。由 Parseval 和 Minkowski，$Y(s)=\|U(s)\|_{L^2_\theta}+\|W(s)\|_{L^2_\theta}$ 满足
\[
   Y(s)\le C e^{-(s-S)}Y(S)
           +\epsilon_S\int_S^\infty e^{-|s-v|}Y(v)\,dv ,
                         \quad\epsilon_S\longrightarrow0.
\]
右边积分算子在有界范数和乘 $e^{(s-S)/2}$ 的有界范数中均为严格收缩。先在无权范数迭代至余项趋零，再以有权范数估计级数，得 $Y=O(e^{-s/2})$。局部椭圆估计及 (58) 升至每个固定阶。于是 $a,f$ 的非零角模及其一切固定阶导数以某统一正指数消失，因 $f$ 本身至多次指数增长。在 (56) 的第一式取平均又见 $\Im f=r$ 的圆均值是常数。所以 $r$ 趋某常数且正阶导数均指数消失。



### 8.5　把渐近角向不变性提升为精确轴对称

由 $2\partial_{\bar w}f=e^{2\lambda}w$，
\[
                             D_{\bar w}D_{\bar w}f=0 .
\]
故在定向标准正交标架中两实无迹 Hessian 满足
\[
       (D^2p)^\circ_{ab}=\varepsilon_a{}^c(D^2r)^\circ_{cb}.
\]
例如若左边两独立分量为 $A,B$，则 $(D^2r)^\circ$ 的分量为 $-B,A$，取 $\varepsilon_{12}=1$。所以
\[
             |(D^2p)^\circ|^2=(D_aD_b p)\,\varepsilon^{ac}D_cD^b r .
\]
在 $|w|\le e^S$ 上分部 $D_a$，因反对称，内项只含交换曲率。即
\[
      \int |(D^2p)^\circ|^2 dA
          =\int_{\partial} n_a (D_b p)\,\varepsilon^{ac}D_cD^b r\,ds_q
                        \ \pm\int K\,dp\wedge dr .                  \tag{60}
\]
$K=\Re(C/f^3)$，而 $f$ 无零点，所以后一个二形式是
$d(-\frac12\Re(C/f^2)\,dr)$。按 §8.4，$S$ 圆上 $r$ 的各阶正阶导数指数消失，其余各系数及导数至多次指数增长，故两项边界均趋零。圆内中心处函数全部光滑，无内边界。于是两个无迹 Hessian 恒零。

特别 $e^{-2\lambda}\partial_{\bar w}r$ 为整函数。由 §8.4 的指数消失和 $e^{-2\lambda}=|w|^{2+o(1)}$，此整函数是 $O(|w|^{1-\delta})$，某 $\delta>0$，因此常值。若是非零常值，实函数 $r$ 的欧氏梯度处处平行某固定向量；沿垂直它的直线 $r$ 为常数，又在无穷远趋同一常数，矛盾。故 $r=-b$ 为常数。由 (56)，$p_\theta=0,\ p_s=e^{2a}>0$，所以 $a$ 也独立于 $\theta$。这一步是由完整横向数据直接产生的精确 Killing 圆，未对内部作任何假设。

### 8.6　解剩余常微分方程及等号分支

取 $z=p$，$E=e^{2a}$，$\Gamma=z^2+b^2$。由 (56)，$q,\sigma$ 恰为 (48) 的形式。我们已知 $|f|\to\infty$，故 $z\to+\infty$。由 $K=-E_{zz}/2$，$|\sigma|^2=E/\Gamma$，$\operatorname{div}\sigma=\partial_z(zE/\Gamma)$，迹式化为
\[
                  E_{zz}+\frac{2z}{\Gamma}E_z
                                  +\frac{4b^2}{\Gamma^2}E=0 .
\]
两独立解为 $(z^2-b^2)/\Gamma,z/\Gamma$，得 (48)。$w=0$ 为唯一轴点，那里 $f\ne0$ 且 $E\sim e^{2s+2\lambda(0)}$，故 $E$ 在 $z_+=p(0)$ 为单零点，取当前角周期 $2\pi$ 时 $E_z(z_+)=2$。在正无穷 $E>0$，故 $A\ge0$。若 $b=0$，$f$ 无零点给 $z_+>0$ 且 $A>0$；若 $b\ne0$，$A>0$ 时最右根正，而 $A=0$ 时 $c>0,\ z_+=0$。任何甲板变换保持 $\sigma$；它的唯一零点是轴点，故自由甲板作用平凡。定理 8.1 证毕。

还可精确看 (47) 的第二式。其中 $\varphi=\log l$。直接代入 (48) 有
\[
        K+|\sigma|^2=\frac A\Gamma+\frac{4b^2E}{\Gamma^2}.
\]
于是
\[
 E\left(\varphi_z-\frac{2z}{\Gamma}\right)^2
    +E^{-1}\varphi_\theta^2-\frac{4b}{\Gamma}\varphi_\theta
                                \le\frac A\Gamma .                  \tag{61}
\]
对 $\theta$ 平均，$A=0$ 时必 $l=\mathrm{const}\cdot\Gamma$。这种退化等号不能仅按类空切片排除，因二阶平均可能为零而每个正深度仍是严格不等。$A>0$ 时平均及 Cauchy 给
\[
          \left|\frac{d}{dz}\overline{\log(l/\Gamma)}\right|
                            \le\sqrt{\frac A{\Gamma E}} .
\]
右边为 $1/z+O(z^{-2})$，故 $\overline{\log l}\ge\log z-O(1)$。$E\to A$，横向面是渐近圆柱；$A=0$ 时 $E\sim c/z$，横向圆反而缩小。两者的轴向漂移都沿圆而不是非紧线。$A=0$ 时的缩放度量是
\[
 g_{\rm NH}=-2\Gamma\,du\,dx+\frac{dz^2}{E}
                               +E(d\theta+2b u\,dx)^2 ,             \tag{62}
\]
正好是 [R6-L (15)](R6-L.md) 的型式（可反转 $x$）。$A>0$ 时 (40) 的对应一般化在括号里多出 $A u^2 dx^2$ 的基项。


## 9　R6-L (15) 的例外，纯局部分类

这一节不依赖 §8 的完整性。它也解释为什么仅说非零横向 Killing 场仍不足以把例外全归作旋转型。对 [R6-L §§3–4](R6-L.md) 的极限
\[
     g_0=2dU\,d\xi+U^2 Fd\xi^2+2U A_i\,dy^i d\xi+q
\]
令 $x=-\xi,\ \sigma=-A/2$。由真空，满足 (47) 第一式和 $F=K+|\sigma|^2$，可直接代入，或用 R5-C §16 的精确零阶版本。这里场与 $\xi$ 无关，故不用周期条件。该稿 (15) 的特殊分支存在正函数 $l$ 和 Killing 场 $W$，使
\[
        W^\flat=dl-2l\sigma,\qquad |W|^2=l^2(K+|\sigma|^2).
                                                                        \tag{63}
\]
$l$ 这里是 (15) 的重标系数，不必是 §8 的原周期。以下在连通小片上计算。

**命题 9.1。** (63) 的局部模型只有以下三类（允许缩图）。
- $W=0$。或者 $q$ 平坦、$\sigma=0$，或者是静态型 $q=\frac{z}{d}dz^2+\frac d z d\theta^2,\ \sigma=d\log z$，常数 $d>0$。两者 $F=0$。
- $W\ne0$ 且 $Wl$ 不恒零。则 $q$ 平坦，$l$ 为正仿射函数，$W=-\nabla l,\ \sigma=d\log l$。含 §1 的平坦退化模型，按 $U=R^2 u$ 标准化后取 $l=R$。
- $W\ne0$ 且 $Wl=0$。这时恰为 (48) 中 $A=0,\ b\ne0,\ E=cz/(z^2+b^2)>0$ 的局部旋转型，不要求轴点或完整圆周。

**证明。** 置 $\psi=\sqrt l$。把 (63) 第一式代入 (47) 第一式，用 $D_{(i}W_{j)}=0$，交叉项抵消，得到
\[
          D^2\psi=\tfrac12 K\psi q
                       -\frac{W^\flat\otimes W^\flat}{4\psi^3},
      \qquad
          4\psi^2|D\psi|^2-4\psi W\psi+4\psi^4K-3|W|^2=0.           \tag{64}
\]
若 $W=0$，交换导数即 $K=C/\psi^3$，并有 $|D\psi|^2=-C/\psi$。常值或取 $z=\psi$，沿 $JD\psi$ 作坐标，即得第一类。

若 $W\ne0$，在非零开片取 $q=dt^2+a(t)^2d\theta^2,\ W=\partial_\theta$。混合 Hessian 方程给
$\psi=a(t)B(\theta)+C(t)$，$tt$ 项给
$\psi_{tt}=-(a''/(2a))\psi$。若 $B$ 非常，则 $a''=C''=0$，$K=0$。$\theta\theta$ 项除以 $a$ 是
\[
          B''+(a')^2B+a'C'=-\frac1{4(B+C/a)^3}.
\]
左边与 $t$ 无关，故 $C/a$ 常数，可吸入 $B$。令 $d=a'$，有
\[
            B'^2+d^2 B^2-\frac1{4B^2}=J
\]
为常数。由 (64) 第二式，
$4B^2(B'^2+d^2B^2)-4BB'-3=0$，即 $B'=J B-1/(2B)$。代回得 $(J^2+d^2)B^2=2J$，所以 $J=d=0,\ B^2=B_0-\theta$。故 $l=a^2(B_0-\theta)$，确为第二类。

剩下 $\psi=\psi(t)$。置 $dz=a\,dt,\ E=a^2$。用 (64) 的 $tt$ 与 $\theta\theta/a^2$ 分量相减，得
\[
              \psi_{zz}=\frac1{4\psi^3},\qquad
              \psi_z^2+\frac1{4\psi^2}=J>0 .
\]
平移 $z$ 后 $l=Jz^2+1/(4J)$。故 $\sigma=(z\,dz+b E\,d\theta)/(z^2+b^2)$，$b=-1/(2J)$。由 §8.6 的迹方程与 (63) 得 $E=cz/(z^2+b^2)$，即第三类。若 $W$ 有零点但非常零场，局部零点孤立，该片以周围的计算和光滑封口理解；第二类的平行平移不会有这种零点。在连通非零区上，任一非空 $Wl\ne0$ 分支都满足 $Wl=-|W|^2$，故相对开闭。证毕。

**补充。** 第二类中的平坦商不是 §7 的有漂移旋转型。平坦模型在 $U=R^2u$ 下 $F=1/R^2,\ \sigma=dR/R$，有 $l=R,\ W=-\partial_R$。这里的 $r=U/l$ 标记一族完全不依赖 $\xi$ 的零面，与 §4 构造的角向相位是两种不同对象。第三类正是 (62)；而 (40) 的参数 $A=1$，不在例外内。


## 10　例外并非虚设。任意整数高退化阶的精确真空开带

现在直接反试局部不可能性。在 §8 的平坦横向分支，二阶消失后可以继续至任意指定的整数阶。例子有完整的非紧横向平面，且生成元周期一致，但共同厚度的统一横向比较不成立。

### 10.1　柱波模型及端坐标

取整数 $m\ge3$，$p=m/2$。令 $t>0,\ 0\le r<t$，$\eta,\theta$ 两角均取周期 $2\pi$，$\theta$ 在 $r=0$ 处光滑封口。置
\[
 D=\sqrt{t^2-r^2},\quad
 \psi=p\log\frac{t+D}{2},\qquad
 \gamma=2p^2\log\frac{t+D}{2D},\quad B=e^{2\psi},\quad
                         A=e^{2\gamma-2\psi}.
\]
取向 $t$ 减小为未来，
\[
         g=A(-dt^2+dr^2)+B\,d\eta^2+r^2 B^{-1}d\theta^2 .           \tag{65}
\]
这是 Einstein–Rosen 型真空。直接代入可核验其真空条件
\[
 \psi_{tt}-\psi_{rr}-r^{-1}\psi_r=0,\quad
 \gamma_r=r(\psi_t^2+\psi_r^2),\quad\gamma_t=2r\psi_t\psi_r ,
\]
其中 $\psi_t=p/D,\ \psi_r=-p r/(D(t+D))$。轴上 $\gamma=0$，所有径向余量为偶次光滑，故轴点亦真空。这类柱波取法不作历史最早性主张。

置
\[
          u=t,\quad R=r/u^p,\quad
          \eta=x+\frac{u^{1-2p}}{1-2p}-\frac{pR^2}{2u}.
\]
在 $u>0$ 这是实际角平移。记 $s=u^{m-2}R^2,\ W=\sqrt{1-s}$，
\[
        B_0=((1+W)/2)^{2p},\qquad
        A_0=((1+W)/(2W))^{4p^2}B_0^{-1}.
\]
故 $A=u^{-m}A_0,\ B=u^m B_0$。变换后仅有以下可能非零的分量：
\[
\begin{array}{ll}
 g_{uu}=u^{-m}G(s),&
          G=-A_0+p^2s A_0+B_0(1+p s/2)^2,\\
 g_{uR}=(p R/u)\,[A_0-B_0(1+p s/2)],&
          g_{ux}=B_0(1+p s/2),\\
 g_{RR}=A_0+p^2s B_0,&g_{\theta\theta}=R^2/B_0,\\
 g_{xR}=-p R u^{m-1}B_0,& g_{xx}=u^m B_0 .
\end{array}                                                         \tag{66}
\]
最危险的是 $G$。展开有
\[
            G(s)=\frac{p(p+1)(2p+1)(2p-3)}8 s^2+O(s^3).
\]
故 $m\ge4$ 时 $g_{uu}$ 首幂 $m-4\ge0$；$m=3$ 时恰好二次系数也为零，三次项已给非负幂。$g_{uR}$ 首幂 $m-3\ge0$，其余无奇异。所有系数都是 $u$ 的非负整数幂解析展开，轴向 $R\,dR$、$R^2dR^2$ 项在 Cartesian 屏幕中光滑。于是 (66) 给真实解析真空穿界，$u=0$ 非退化，诱导退化度量正是完整平面 $dR^2+R^2d\theta^2$ 拉回，闭生成元为 $\partial_x$。同时
\[
                    g^{-1}(du,du)=-u^m/A_0,\qquad
                      g(\partial_x,\partial_x)=u^m B_0 .            \tag{67}
\]
$u>0$ 片严格类空。可见 $a=o(u^2)$ 不仅未被二阶极限排除，任意整数 $m\ge3$ 的衰减阶都能实际出现。若要求严格仿射横截零坐标，可在 $u=0$ 选择与 $\partial_x$ 配对为一、与屏幕正交的零向并取其光滑法射线。不过 (67) 是指给定的真实时间函数 $u$ 和原角 Killing 的几何量，不断言任意换时后第一项的消失阶不变。

### 10.2　模型本身整体双曲，原切片可由 $D$ 给出

以 $\alpha=t+r,\ \beta=t-r$ 记两条径向零坐标，$\alpha\ge\beta>0$，$D^2=\alpha\beta$。每条未来因果曲线二者均非增，过轴按距离的绝对连续性理解。$D$ 有类时梯度。若未来不可延长而 $D$ 有正下界，则沿这条曲线 $\alpha$ 有上界、$\beta$ 有正下界，故困在一个含轴的紧块，矛盾。若过去不可延长而 $D$ 有有限上界，同样由 $\beta$ 的正下界矛盾。所以每张 $D=D_0$ 都是 Cauchy 面，拓扑 $\mathbb S^1\times\mathbb R^2$。注意 $t$ 等值片一般不是 Cauchy 面；在有限正 $t$ 上也可有 $\beta\to0$ 的将来无穷远。

对任一从 $D<D_0$ 中固定点出发的未来不可继续类时线 $z_i$ 趋端序列，有子列及一个 $o$ 也在该带中，使 $d(o,z_i)\to\infty$，且曲线均可在带内取。确实 $\beta_i\to0,\ \alpha_i\to\alpha_*\ge0$。
- $\alpha_*>0$ 时，取略大的 $\alpha$ 和足够小的固定 $\beta$ 为出发位置，保持 $D<D_0$；取子列使两角收敛，先用短类时余量校正两角至终点角。后沿定角径向类时路，在 $\beta\in[\beta_i,2\beta_i]$ 用固定正幅的 $\alpha$ 下降。该段有 $A\asymp \beta^{-2p^2}$，故长度下界 $c\beta_i^{1/2-p^2}\to\infty$。
- $\alpha_*=0$ 时，可从固定早轴点出发，先调 $\eta$（取收敛子列即可），沿轴至 $t=2\alpha_i$，固有时下界为常数乘 $\int_{2\alpha_i}^{c}t^{-p}dt\to\infty$，再沿固定角径向类时段至目标。轴上 $\theta$ 任意。

特别在任何更大整体双曲时空中，若嵌入整段 $D<D_0$，它必为未来集，因任何第一次从内部退出的类时段会与上述无穷时距及大时空时距有限连续矛盾。


### 10.3　过去不完备，然而每一条有限过去端都有不受标架影响的曲率爆破

[R4-H H49](R4-H.md) 的过去类时完备假设在本模型不成立，因为轴线向 $t\to\infty$ 的固有时有限。这里以不可能有光滑端点代替它。

$Riem$ 当作二向量上的曲率算子，角面是其一条本征线；这是双一维翘曲的直接结果。其本征值差一统一符号为
\[
    -g(d\psi,d(\log r-\psi))
       =\frac1A\left(-\frac{\psi_r}r-\psi_t^2+\psi_r^2\right)
       =\frac{p(1-2p)}{A D(t+D)} .                                  \tag{68}
\]
轴上按连续极限仍是本征值。若过去端一列 $t\to\infty$ 且 $\beta/\alpha\ge c_0>0$，则 $D\asymp t,\ A\asymp t^{-2p}$，本征值绝对值趋无穷。因此不可能在任一光滑时空中有该端点。用本征值而不用某个 Lorentz 运动标架的分量很重要。

还需排除过去有限仿射类时测地线单向逸向 $\beta/\alpha\to0$。设单位速朝过去，角动量常数为 $P=B\dot\eta,\ L=r^2B^{-1}\dot\theta$。若最终 $\beta/\alpha$ 小，则已远离轴，$\dot\alpha,\dot\beta>0$，且
\[
 A\dot\alpha\dot\beta=J=1+P^2/B+L^2 B/r^2,\qquad
   \frac{d\log\dot\alpha}{d\alpha}
       =-\partial_\alpha\log A+
                       \frac{d\beta}{d\alpha}\partial_\beta\log J . \tag{69}
\]
第二式由径向测地线方程
$\ddot\alpha+(\partial_\alpha\log A)\dot\alpha^2=A^{-1}\partial_\beta J$
得到，偏导均固定两守恒量。于是
\[
        \alpha\partial_\alpha\log A\longrightarrow 2p^2-2p>0,
   \qquad \beta|\partial_\beta\log J|\le C_p\sqrt{\beta/\alpha}.
\]
第一式由 $A$ 为常数乘
$\alpha^{2p^2-2p}\beta^{-2p^2}(1+\sqrt{\beta/\alpha})^{8p^2-4p}$ 得，第二式逐项检验 $B$ 与 $B/r^2$ 即可。取尾段比值充分小，使第一项下界 $c>0$，第二上界 $c/2$。积分 (69) 给 $\dot\alpha\le C\alpha^{-c}\beta^{c/2}\le C\alpha^{-c/2}$，矛盾于 $\alpha$ 在有限固有时到无穷大。因此每条有限固有时的不可延过去测地线都有 (68) 爆破的子列。

### 10.4　整尾仍不能放入 AF 发展

**命题 10.1。** 对任意 $D_0>0$，整个 $0<D<D_0$ 不可能保时等距开嵌入标准 AF 资料的整体双曲真空发展。时间反向同理。不要求被嵌入的尾先在原 Cauchy 面上出现。

证明重述 [R4-H H49](R4-H.md) 中需要修改处。记整体模型为 $N$，嵌入尾为 $U\subset M$。由 §10.2，$U$ 为未来集。取 $S=\{D=D_1\},\ D_1<D_0$，则 $A_+=I_N^+(S)$ 在 $M$ 是未来集且 $\partial_M A_+=S$。事实上从边界向内走一条短类时测地线，反映至 $N$ 有有限过去段。若其在 $N$ 不能延至该端点，由 §10.3 曲率爆破，与 $M$ 光滑矛盾；若能延至端点，该端点 $D\le D_1$ 在 $U$ 内，故只能是 $S$ 的点。这样 $S$ 是 $M$ 的闭无边非因果类空面，$A_+\subset D_M^+(S)$，其余依赖域 $\mathscr D=D_M(S)$ 开且为未来集。

由真空 Cauchy 唯一性，$\mathscr D$ 与 $N$ 以相同 $S$ 标记嵌入同一最大整体双曲发展。实际上 $N$ 已是它的全部：若有真包含，从任何一端的第一次退出取短类时测地段，过去端与 §10.3 矛盾，未来端与 §10.2 的无穷时距矛盾。更直接地，在共同发展中 $N$ 内任一类时曲线不能从任一时间方向离开 $N$，故连通性即给相等。

若 $p\in\partial_M\mathscr D$，则 $p\notin\overline{A_+}$，一条从 $p$ 向 $\mathscr D$ 的短类时测地线在 $N$ 中也有端点 $p'$，仍由 §10.3。该线上 $p_j\to p$ 的全部 $J_M^+(p_j)\cap S$ 在同一标记下落在固定紧集 $J_N^+(p')\cap S$ 内。若从 $p$ 有未来不可延长因果线避开 $S$，它始终在 $\overline{A_+}$ 之外；其任一点略向未来仍可留在这一区，且已在某个 $p_j$ 的类时未来，故能到达上述紧集。因此整线被困在 $M$ 的紧菱形中，矛盾。于是 $p\in D_M^-(S)$ 也矛盾，故 $S$ 是 $M$ 的 Cauchy 面。其 $\mathbb S^1\times\mathbb R^2$ 的唯一端为环面型，与标准 AF 端不同。证毕。

这排除的是真正覆盖整个 $D$ 尾的尝试。若只在任意有限的 $R$ 盘上以趋零的正厚度局部出现 (66)，并不能据此推出包含该整尾。


## 11　从离散模型到自由函数。无限阶退化也可精确实现

§10 的角波并非孤立。在同一 Einstein–Rosen 系统中，令 $h(t)>0$ 为 $t>0$ 的任意光滑函数，写 $L=\log h$，置
\[
        \psi(t,r)=\frac1{2\pi}\int_0^{2\pi} L(t+r\cos v)\,dv,
        \qquad
        \gamma(t,r)=\int_0^r
            s(\psi_t^2+\psi_s^2)(t,s)\,ds.                         \tag{70}
\]
平均式为平面波沿圆周方向的旋转平均，所以满足轴对称二维波方程，且 $\psi(t,0)=L(t)$。由波方程直接得 $\gamma_t=2r\psi_t\psi_r$。故 (65) 是整个 $0\le r<t$ 上的光滑轴正规真空解，$D$ 切片的整体双曲性照旧。$L=p\log t$ 正是 §10（对其角平均关于 $t$ 求导即得）。

**命题 11.1。** 只要 $h$ 满足
\[
     h(t)=O(t^\infty),\qquad
       |\partial_t^j L(t)|\le C_j t^{-N_j}
                        \quad (j=1,2,\ldots)                        \tag{71}
\]
其中 $N_j$ 每阶可不同，(70) 有一个光滑退化端，平坦到无限阶，且在伸到边界的指定时间 $u$ 上沿轴精确有
\[
              g^{uu}(u,0)=-h(u)^2,\qquad
                    g(\partial_x,\partial_x)(u,0)=h(u)^2.
\]
例如可取 $e^{-1/t^a}$、$a>0$，或 $\exp(-(2+\sin(1/t))/t^2)$。每个固定有限横盘都得到真实真空延拓，内侧的 $x$ 方向保持原来角周期，不另作随 $u$ 收缩的局部取商。

**证明。** 作
\[
 u=t,\quad r=h(u)R,\qquad
 \eta=x+\int^u \frac{ds}{h(s)^2}-\tfrac12 L'(u)R^2,\qquad
 B_0=e^{2(\psi-L)},\quad A_0=e^{2\gamma}/B_0.
\]
在每个固定有限 $R$ 盘，$|r|<u/2$ 最终成立。记 $O_{\rm pol}(h^j)$ 表示原量连每个固定阶 $(u,R)$ 导数都至多为 $h^j$ 乘 $u$ 的某负幂，负幂可逐阶改变。Taylor 余项的各阶导数由 (71) 在 $[u/2,3u/2]$ 上直接控制，故
\[
 B_0=1+\tfrac12 h^2 L'' R^2+O_{\rm pol}(h^4),\qquad
 A_0=1+(h')^2R^2-\tfrac12 h^2 L''R^2+O_{\rm pol}(h^4).
\]
$\gamma$ 的二次首项为 $\frac12(h')^2R^2$。径向偶性保证这里的四次余项都还可提出 $R^4$，并在 Cartesian 屏幕坐标中作同样估计。

直接展开时间块有
\[
 \begin{split}
   g_{uu}&=h^{-2}
          [-A_0+(h')^2R^2 A_0+B_0(1-\tfrac12 h^2 L''R^2)^2],\\
   g_{uR}&=R L'[A_0-B_0(1-\tfrac12 h^2 L''R^2)],\\
   g_{ux}&=B_0(1-\tfrac12 h^2 L''R^2).
 \end{split}                                                        \tag{72}
\]
第一行括号的全部二次项精确抵消，故 $g_{uu}=O_{\rm pol}(h^2)$。第二行也是同阶。剩余分量为
\[
       g_{xx}=h^2B_0,\quad g_{xR}=-h^2B_0L'R,\quad
       g_{RR}=A_0+(h')^2 R^2B_0,\quad g_{\theta\theta}=R^2/B_0.
\]
遂得
\[
                   g=2du\,dx+dR^2+R^2d\theta^2+O(u^\infty).          \tag{73}
\]
向 $u\le0$ 取平坦模型即是光滑真空延拓。$g^{uu}=-h^2/A_0$ 直接从原式得到，轴上 $A_0=B_0=1$。证毕。

例如第一种 $h=e^{-1/t^a}$ 时，轴线到端固有时含 $\int_t^{t_0}ds/h(s)\sim t^{a+1}e^{1/t^a}/a$，因而远长于任何 $u$ 的固定逆幂。另一方面端上所有曲率射流恒零。内侧通常不平坦：按 (68) 第一等式，在轴上纤维本征值为 $h^2(-L''/2-(L')^2)$，该例不为零。无限阶终端正规性不能给出统一有限的时距增长阶。

### 11.2　允许任意轴上对数余量，仍有穿界

若 $h=t^p a(t)$，$2p=m\ge3$ 整数，$a$ 在 $0$ 光滑且 $a(0)>0$，则同一换标也给光滑真空一侧度量的光滑非退化延拓（无需对另一侧真空作要求）。确实分离 $\psi=p\log((t+D)/2)$ 与 $\log a$ 的圆平均。后者是 $t,r^2$ 的光滑函数至轴，$r^2=t^m a^2 R^2$。为看 $\gamma$，先用 $w=r/t$，$\psi_t$、$\psi_r$ 可分别写成 $t^{-1}$ 乘 $t,w$ 的光滑偶、奇函数；在 $\gamma$ 积分中 $s\,ds$ 恰给 $t^2$。因此 $A_0,B_0$ 为 $(t,w^2)$ 光滑函数。$g_{uu}$ 中括号在 $w$ 的零次与二次仍恒为零，四次项系数在 $t=0$ 为 §10 的 $p(p+1)(2p+1)(2p-3)/8$。$w^2=t^{m-2}a^2 R^2$，故 $m=3$ 时该系数的消失仍补足一阶。其余项同 (66)。每个 $m$ 因而有一个任意光滑正轴余量函数。

这两个族在指定的轴数据上有简单的稳定形式，但轴资料不是原先 Cauchy 资料，也不由任意一小片的 Cauchy 改动自由控制。尤其在 (70) 里从 $t$ 时刻向过去延长，越来越需要靠近侧锥 $r=t$ 的信息。


### 11.3　补足无限阶族的整尾阻碍与交接

若 $h=e^{-1/t^a}$ 于充分小 $t$，$a>0$，并在 $t\ge2$ 光滑接成 $t^p$，$p>1$，则 §10.4 的整尾排除仍成立。补查最关键的两处。对 $\alpha$ 在正内紧区、$\beta\downarrow0$，(70) 中平均的自变量为 $\alpha\cos^2(v/2)+\beta\sin^2(v/2)$。因此 $\partial_\beta\psi\gtrsim\beta^{-a-1/2}$，由 $|v-\pi|\lesssim\sqrt\beta$ 的正贡献及其余区域负部有界即得。$\partial_\beta\gamma=-2r(\partial_\beta\psi)^2$，故 $\gamma\gtrsim\beta^{-2a}$；$\psi$ 有上界，§10.2 的第一种时距更长，第二种用轴长即可。向过去，若 $\beta/\alpha$ 有正下界，最终完全是 §10 模型，因为角平均及 $\gamma$ 的径向积分都只用 $t-r\ge2$ 的区域。若 $\beta/\alpha\to0$，因 $\beta\ge\beta_0>0$，相对 §10 模型的轴余量在角平均中只落在 $|v-\pi|\lesssim\alpha^{-1/2}$。余量自身和 $\partial_\beta$ 为 $O(\alpha^{-1/2})$，$\partial_\alpha$ 为 $O(\alpha^{-3/2})$，由 $\cos^2(v/2)$ 因子。$\partial_\alpha\gamma=2r(\partial_\alpha\psi)^2$ 的改变量亦为 $O(\alpha^{-3/2})$。故 (69) 的两项估计保持。余下证明不变。

**本轮停点。** §§2–5 给固定管的真实线性真空第一纲障碍，§6 对有限非线性扰动排除超过平方根的稳定选择，但 (39) 不排除更粗的形式。§7 的非紧漂移可稳定全部非均值标量模，均值模仍致命；§8–9 在完整横向和 L 席的局部例外上各给分类。§§10–11 给真空中任意整数高阶乃至无限阶退化，排除整尾置入 AF，但不排除只出现局部片。原题未决，未作完整优先权查核。2026-12-27 UTC 07:56:03 写完 §11.2 后下一次短读为 08:01:16，按负责人自然时间规则不补，完成末项关键推导后交 R6，等下一轮。
