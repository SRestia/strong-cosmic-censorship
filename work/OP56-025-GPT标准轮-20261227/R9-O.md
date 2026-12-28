# R9-O　一般外部球面收到的散射量

2026-12-27 11:08 UTC 接新增 O 席，按 [R9 分工](R9-全局审视.md) 和 席位新口径 到 11:33:34 UTC。原题和 $X$ 如 [R1](R1-全局审视.md)。以下在实际光滑真空 MGHD 内取一个端和未来方向，$1/2<\sigma<1$。不假设 Kerr、Price 衰减、Bondi 展开或已有完整光滑事件视界。以一类实际能接收全端远信号的光滑零管为对象。用于一般原题的缺口在末尾。

## 1　零管、首达相位及测度

先取初面 $\Sigma$ 上一闭光滑分离面 $F$，指定 AF 端在其外侧，记内侧为 $B$。可在初面作紧重切片。以下取闭连通可定向 $F$，外侧可定向且除指定端外无其它端。普通外零管 $N$ 指 $F$ 的未来向外零法指数，仿射参数 $\tau$，初始频率 1，要求它无割无焦、光滑嵌入，每条生成线未来不可延续且每一 Cauchy 时间的有限段为紧，所在是 $\partial J^+(B)$ 的外支。只在 §2 的面积与剪切估计另用仿射完备性。若已有一般光滑外事件视界柱，且从早期切面到未来生成全柱无新入线，这些是合适的几何假设。也可以只对各个有限试验所及部分验证。**并未从真空初值推出存在这样的管。**

记 $A_R=\{r\ge R\}$，$S_R=\partial A_R$，$H_R=\partial J^+(A_R)$ 在初片上方的首达面。假设 $N$ 每条线都能接收任意大的 $R$，记首遇 $C_R$ 在 $N$ 上为 $\tau=f_R(z)$，$z\in F$。这只要求在同一初端收到任意远的信号。$H_R$ 的任意到达线与 $N$ 横截，否则两线同一，向过去至初片有矛盾。故第一次相遇后立即严格进入。$C_R$ 紧且 $f_R$ 局部 Lipschitz，角变量上半凹。事实上退到任一到达线末段的凸正规邻域，其前锥给 $N$ 上的上支撑，固定紧试验的到达线族紧、横截统一，故角二阶上界统一。见 [R8-B §10.2](R8-B.md) 的 Sard 论证，按 $N$ 侧初标几乎处处，$H_R$ 侧亦为正则割前。这允许 $H_R$ 在别处任意自割和聚焦。局部随 $R$ 的 Lipschitz 性可将每条到达线初端按初球径向移动，沿有限段作光滑零变分，再在末段使用同样的锥支撑。在紧参数范围内这些支撑的常数可统一。上、下 Lipschitz 比也由严格横截和初球法向速度的正下界给出。

$H_R$ 侧的初始仿射切向 $k_R=n_\Sigma-\nu$，$\nu$ 指向指定端，$N_0=|\nabla_\Sigma r|^{-1}=1+O(R^{-\sigma})$。在正则部分 $k=-\nabla R=k_R/N_0$，这里相位 $R$ 由嵌套首达面标定。记
\[
 L=f'_R(z)\partial_\tau,\qquad f'_R=\partial_R f_R>0,\qquad -g(k,L)=1,
 \qquad W=-\theta_k>0,\qquad p=f_R/f'_R .
\]
$\chi_V$ 是零方向 $V$ 的屏幕二基形，$\theta_V$ 是迹。$\mathcal A(R)=|C_R|$，$dA$ 是实际面积。因 $\tau$ 的图不改变屏幕度量，几乎处处
\[
   \mathcal A'(R)=\int_{C_R}\theta_L\,dA .                     \tag{1}
\]
不用按 $H_R$ 的初标微分接收区域的边界。令 $Y_R\subset S^2$ 为实际割前抵达的方向，$h(y)$ 为该次仿射长，$a^2d\omega$ 为 $H_R$ 侧的屏幕面积。则 $\mathcal A=\int_{Y_R}a(h)^2 d\omega$。$a''=-|\widehat\chi_{k_R}|^2 a/2$，$a(0)=(1+O(R^{-\sigma}))R$，$a'(0)=-1+O(R^{-\sigma})$。特别 $W\ge(2-o(1))/a(h)$。

## 2　沿固定零管的无红移假设估计，允许入射首达面带折痕

**命题 1。** 在上述管上，固定足够大的 $R_0$。对每层的正则部分有
\[
 \int_{C_R} W/p\,dA\le 2\pi\chi_{\rm top}(F)+
                 \int_F(\theta_{j_0})_-/f_R\,dA_F\le C,\qquad R\ge R_0,       \tag{2}
\]
$j_0$ 为初始另一未来零法向，$g(\partial_\tau,j_0)=-1$。若零管未来仿射完备，$f_R\to\infty$ 一致，(2) 右端第一界为 $2\pi\chi_{\rm top}(F)+o(1)$。并且
\[
 \int_{R_0}^T\int_{C_R}p|\chi_L|^2\,dA\,dR\le 5\mathcal A(T),\qquad
 \int_{R_0}^T\int_{C_R}\sqrt W\,|\chi_L|\,dA\,dR
                    \le C\sqrt{T\mathcal A(T)} .                \tag{3}
\]
这里 $|\chi_L|^2$ 含实际剪切平方。若 $\mathcal A=o(T)$，正则部分的加权绝对通量在整批晚层的平均就趋零。

**证明。** 先对光滑正函数 $f$ 取 $N$ 上仿射重标 $\tau=tf(z)$，$0\le t\le1$。$j$ 是另一法向，$g(\partial_t,j)=-1$。交叉聚焦式及 Gauss–Bonnet 给
\[
 \int_{t=1}\theta_j dA-\int_F \theta_{j_0}/f\,dA_F
       =-2\pi\chi_{\rm top}(F)+\int_0^1\int_{t}|\zeta|^2\,dA\,dt ,             \tag{4}
\]
$\zeta_A=-g(\nabla_A\partial_t,j)$。可对 [R6-I (1)](R6-I.md)。在 $\tau=f_R$ 的正则部分 $j=k/p$。对于半凹图，用光滑卷积以一致 Lipschitz 常数、二阶上界逼近，逐点几乎处处至二阶收敛。末项 $\theta_j$ 的最高项是 $f^{-1}\gamma^{AB}(\tau=f) f_{,AB}$，因为图切向是 $e_A+f_A\partial_\tau$，$-g(j,\partial_\tau)=1/f$。余项对固定试验有界。因此 $\theta_jdA$ 的密度有统一上界，反向 Fatou 给正则部分的积分至少为 (4) 给出的下界，正是 (2)。若有非正奇异膨胀，它只使正则积分更大。完全没用 $R$ 一致的横截角。仿射完备时每个固定仿射紧段在初面有紧影，所以 $f_R$ 一致趋无穷。

沿 $N$ 的仿射膨胀记为 $\theta$。仿射完备及无焦给 $0\le \tau\theta\le2$。写 $dA=J\,dA_F$，则
\[
 \partial_\tau(\tau\theta J)
    =\theta J-\tau|\chi_{\partial_\tau}|^2 J+\tau\theta^2 J .
\]
积分、用 $\tau\theta^2\le2\theta$ 和 $\partial_\tau J=\theta J$，再换回 $R$，即给 (3) 第一式。用 (2) 和 Cauchy–Schwarz 得第二式。此处无需 $L$ 的非仿射系数上界。

还有一个双向的面积检验。沿首达入射线 $W\ge c/a$，所以 (2) 给 $\int_{Y_R}a/p\,d\omega\le C$。若在这些角上 $a\le C_*$，可去掉 (3) 第二式中的权。若接收者用任意一组 $Z\subset F$ 固定初标，$N$ 的初末面积比有一致正下界，则
\[
 \int_Z\int_{R_0}^T p|\chi_L|^2\,dR\,dA_F
 \le\int_Z (2+\log[J(f_T)/J(f_{R_0})])\,dA_F .
\]
这是不乘 $J$ 的仿射式。$Z=F$ 时由 Jensen 右边仅为 $O(1+\log T)$，因 $\mathcal A(T)\le C T^2$。这些式子分别测仿射时间和初端时钟的相对倍率，不能直接去掉 $p$ 得未加权剪切平方可积。


## 3　正膨胀接缝的 ADM 预算

本节用 [R8-B §§1–5、13](R8-B.md) 的 Witten 代数。原来的内边界要求向外膨胀非正。从初面改在实际接缝处设零投影，可以保留**正**膨胀，把代价改成接收面积的增长率。为免混淆，接缝是正则 $N$ 和实际 $H_R$ 的首遇，后者自割的缝不作为内边界。$N$ 可无仿射完备性。设
\[
 U_0(y)=-2/\theta_{k_R}(0),\quad H=U_0-h,\quad
 P(R)=\int_{C_R}(\theta_L)_+\,dA .
\]
$N$ 仿射完备时 $P(R)=\mathcal A'(R)$ 对几乎处处 $R$ 成立。$\sigma>1/2$ 下的估计是
\[
 \boxed{\quad
 \int_{Y_R} H\,d\omega
       \le 8\pi E_{\rm ADM}+(1+O(R^{-\sigma}))P(R)
                   +O(R^{1-2\sigma})+O(R^{1/2-\sigma})\sqrt{1+P(R)} .
 \quad}                                                        \tag{5}
\]
因此同时控制抵达前的 $\int 2|\widehat\chi_{k_R}|^2/\theta_{k_R}^2\,d\lambda$ 和 $\int a(h)\,d\omega$ 的初角预算，因 $U'=-1-2|\widehat\chi|^2/\theta^2$，$a(h)\le(a(0)/U_0)H$。证明中最要紧的一步是不能事先拿一个光滑类空图的联络能量去控制其退化边界上的自由迹。以下给出相容的近似和吸收。

### 3.1　有限域及类空化

先固定大 $R$，以下所有局部常数可依赖它，取完图极限后才让 $R$ 增长。取光滑 Cauchy 时间 $t$，$t=0$ 为初片，取 $T_0>\max_{C_R}t$。在 $0\le t\le T_0$ 沿 $N$ 取其未来切零向量场 $Z$，$dt(Z)=1$，在外侧延成未来类时场，仍取 $dt(Z)=1$，靠近初球可取正交时间流。可用一侧领沿 $N$ 延长后加向未来类时量乘横向距离并归一，再作凸组合。该流从初片外侧给图坐标，$N$ 是固定的内边壁。有限时流存在由 Cauchy 性和不可延续因果线过每个时间层得到。保留的底域是 $\Omega=\Sigma\setminus(\operatorname{int} B\cup\operatorname{int}A_R)$，紧而连通。取 $J^+(A_R)\cup\{t\ge T_0\}$ 的下图 $t=b(x)$。它在 $F$ 上给 $C_R$，在 $S_R$ 上为零。

这个图是 Lipschitz 的。内侧壁上因 $Z$ 与所有入射向横截，局部光锥支撑给斜率界，离开壁后是通常类时流的图。还可以向内侧略微延长坐标和图，保持 $dt-db$ 为定向非类空协向量，因该处 $Z$ 与到达方向仍横截，图取自同一个首达面。初球外取零图。沿从初球到 $C_R$ 的每一条实际割前弧（不含另一端自割后），记
\[
 (t(\lambda),x(\lambda))=(b(x(\lambda)),x(\lambda)),
   \qquad 0\le\lambda\le h .
\]
$Z$ 处处与该弧横截，定向因果性和原图保证其到达之前未碰 cap $T_0$、未碰 $N$。弧在初球以外不会投到底域外，因为初球外投影的流线已在 $J^+(A_R)$ 内部。终点正则弧族的底投影一一，且
\[
              dx\asymp a(\lambda)^2\,d\lambda\,d\omega .         \tag{6}
\]
系数由体积与 $Z$ 的收缩给出，含 $|g(k_R,Z)|$，在固定紧试验有上下界。到达线在紧因果钻石族内有统一的仿射切向上下界，理由是单位坐标时间速度有界、仿射速度的对数满足系数有界的时间方程。

用光滑局部卷积和分割统一近似 $b$ 为 $\bar b$，尺度 $\delta=\epsilon^3$。有 $|\bar b-b|\le C\delta$，$d\bar b$ 一致有界，$dt-d\bar b$ 在原图度量下离同向因果协锥至多 $C\delta$，因为光滑度量在卷积球上变动 $O(\delta)$，协锥凸，分割求导的误差同阶。特别每条上面的弧上
\[
  \big(\partial_\lambda(\bar b(x(\lambda))-t(\lambda))\big)_+\le C\delta,
  \qquad
  \int_0^h|\partial_\lambda(\bar b-t)|\,d\lambda\le C\delta .    \tag{7}
\]
最后一式用两端值。这避免在靠近别支之处为了控制卷积而要求统一的无割角宽。

令 $b_\epsilon$ 为
$\big(\bar b-\epsilon(e^{c\bar b}-1)-\epsilon^2\big)_+$
的光滑版本，正部用导数在 $[0,1]$、负半轴为零、在 $[\,\epsilon^2,\infty)$ 与恒等相差 $O(\epsilon^2)$ 的函数。$c$ 先取大而固定。图在初球附近为零，在内边界仍落在 $N$，有
\[
 |b_\epsilon-b|\le C\epsilon,\quad |d b_\epsilon|\le C,\qquad
 b_*^2:=-g^{-1}(dt-db_\epsilon,dt-db_\epsilon)\ge c_1\epsilon .  \tag{8}
\]
确实将 $dt-d\bar b$ 向严格类时的 $dt$ 插值，余量 $\gtrsim\epsilon c e^{c\bar b}$ 压住图高度变动的 $C(\epsilon(e^{c\bar b}-1)+\epsilon^2)$，正部平滑只再增大插值。初球领的 $t\le C\epsilon^2$ 对每条弧只有 $O(\epsilon^2)$ 长。故记 $\beta=\partial_\lambda(b_\epsilon(x(\lambda))-t(\lambda))$，由 (7)
\[
        \int_0^h|\beta|\,d\lambda\le C\epsilon,\qquad
        \int_0^h|\beta|^2d\lambda\le C\epsilon^2 .               \tag{9}
\]
在每一固定割前光滑紧片（初棱除外）还有通常的 $C^1$ 压图估计。

### 3.2　对任意旋量的终迹估计

在图上写 $n$ 为未来单位法向，$h_\epsilon$ 为诱导正定度量，$\mathbb D$ 为时空旋联络。把沿原线的平行标架和旋架沿 $Z$ 短段平行搬到新图，标架范数称为 ref。用初球向内 $k_R$ 的投影行记为 $u$，即该架中 $P(k_R)=(k_R^0+\alpha(k_R^{\rm sp}))/2=\operatorname{diag}(1,0)$ 的第一行。设 $V$ 为原参数弧在新图的速度，$K$ 为平移后的 $k_R$。由图坐标和 (8)
\[
  h_\epsilon(V,V)\le C(|\beta|+\epsilon),\qquad
       0<-g(n,K)\le C(|\beta|+\epsilon)/b_* .
\]
第一式用 $V=K+\beta Z+O(\epsilon)$，第二式用 $-g(n,\cdot)=(dt-db_\epsilon)/b_*$。$dV_{h_\epsilon}\asymp b_*dx$。对任意旋量 $\xi$，
$|\xi|_n^2\ge c b_*|\xi|_{\rm ref}^2$，且 $|u(\xi)|^2\le C(-g(n,K))|\xi|_n^2$，后者只是在 $n$ 静止架写出零向投影的最大本征值。置
\[
 E_y=\int_0^h a^2 b_*\,|\mathbb D\Psi|_{h_\epsilon,n}^2\,d\lambda,\qquad
 E=\int_{\Omega}|\mathbb D\Psi|_{h_\epsilon,n}^2dV_{h_\epsilon}.
\]
(6) 给 $\int_{Y_R} E_y\,d\omega\le C E$。沿线 $a(\lambda)\ge a(h)$，所以由 (8)(9) 和 Cauchy–Schwarz
\[
 \begin{split}
 a(h)\int_0^h|\mathbb D_V\Psi|_{\rm ref}\,d\lambda
    &\le C E_y^{1/2}\left(\int_0^h (|\beta|+\epsilon)/b_*^2\right)^{1/2}
     \le C E_y^{1/2},\\
 a(h)\int_0^h|u(\mathbb D_V\Psi)|\,d\lambda
    &\le C E_y^{1/2}\left(\int_0^h (|\beta|+\epsilon)^2/b_*^2\right)^{1/2}
     \le C\sqrt{\epsilon}\, E_y^{1/2}.
 \end{split}                                                    \tag{10}
\]
沿 $Z$ 平移后的架在 $V$ 方向的联络系数为 $O(\epsilon)$，因为原线平行，沿 $Z$ 平行，余下由短带曲率公式，单条线无需控制角导。令 $\Psi_C$ 是新边界在同一底点的值。积分 (10) 给
\[
 \begin{split}
  \int_{C_R}|\Psi_C|_{\rm ref}^2\,dA
      &\le C_R(E+\|\Psi(0)\|_{L^2(S_R)}^2),\\
  \int_{C_R}|u(\Psi_C)-u(\Psi(0))|^2\,dA
      &\le C_R\epsilon(E+\|\Psi(0)\|_{L^2(S_R)}^2).              \tag{11}
 \end{split}
\]
$C_R$ 在常数下标中只表示可依赖整个固定试验。用初球 $\Psi(0)$ 时按实际抵达对应取值。由 $N$ 的屏幕面积公式，新旧边界面积之比 $1+O_R(\epsilon)$，只用高度差。角标零集仍为零集。没有需要在未知极限图上取迹的地方。


### 3.3　求解、吸收和尖锐常数

在新光滑类空图上求 [R7-B (13)–(15)](R7-B.md) 的 Witten 方程。两列取同手征，初球 $\Pi_-\Psi=\Pi_-\Phi$，其中 $\Phi$ 是端正交架的常正交两列；在内边界取 $\Pi_-\Psi=0$。各边界 $\Pi_-=(1-\alpha_\nu)/2$，$\nu$ 均指向图的**外侧**，所以在内壁 $n-\nu$ 是 $N$ 的未来生成方向。初球 $\Pi_-$ 恰给 (11) 的 $u$。内边界的分部项为
\[
           \frac12\int\theta_{n-\nu}|\Psi_C|_n^2\,dA_\epsilon .
\]
因该处只留 $\alpha_\nu=+1$ 一行，任一未来零向 $K$ 都有
\[
              |u(\Psi_C)|^2=\frac{-g(K,n-\nu)}2|\Psi_C|_n^2 .
\]
于是上面的边界项至多
\[
   \int_{C_R}\left(\frac{(\theta_L)_+}{N_0}
                                  +O_R(\epsilon)\right)|u(\Psi_C)|^2dA .     \tag{12}
\]
这里取正部以后只用了 $N$ 的固定生成向量和膨胀在新旧端的光滑比较，及 $-g(k_R,L)=N_0$。对固定试验逆交角有界，无须一致于大 $R$。尤其没有 $C_R$ 的二阶角导。

先证可解。齐次外投影时 $u(\Psi(0))=0$，初球有好号 $-c/R$ 乘剩余迹平方。由 (11)(12)，小 $\epsilon$ 下内侧项被体能量和初球好号吸收，核为零。边界主符号仍是 [R7-B §3.2](R7-B.md) 的椭圆投影。伴随将 $k_{\rm slice}$ 与自由投影符号同时取反，可在三维二分量旋丛用平行反线性四元数结构 $J$ 核对，$J\alpha_i=-\alpha_iJ$，恰将齐次问题和伴随核互换。故伴随核也零，按紧域椭圆理论得光滑解。

非齐次时初值第一行是单位行。固定 $R$，(11)(12) 先给
$C_R+o_\epsilon(1)(E+\|\Psi(0)\|_{L^2}^2)$，故传统一侧分部式给两量有界，再用 (11) 得极限上界 $\int(\theta_L)_+/N_0$。初球按 [R8-B §13.1](R8-B.md) 的静止权，若 $v(0)$ 是第二行，$v_0$ 是初端常旋量的对应行，得到
\[
 E+ (1-O(R^{-\sigma}))R\int |v(0)-v_0|^2d\omega
 \le 8\pi E_{\rm ADM}+O(R^{1-2\sigma})+
 C R^{1/2-\sigma}\left(R\int|v(0)-v_0|^2d\omega\right)^{1/2}
       +\int_{C_R}\frac{(\theta_L)_+}{N_0}dA+o_\epsilon(1).       \tag{13}
\]
交叉项不能在 $P$ 任意大时写成与 $P$ 无关的 $O(R^{1/2-\sigma})$。应先保留它。下文处理这一点。

在固定正则紧部用 [R8-B §§3、4、13](R8-B.md) 的光面极限。此处卷积图在正则内段的 $C^1$ 误差 $O_R(\epsilon)$，其严格类空余量和上界均与 $\epsilon$ 同阶，适用该极限。沿每个正则紧末片直至 $C_R$ 的迹由 (10) 第一式同样控制。具体地，在末端长度 $\eta$ 的条带上，(7)–(9) 给
$\int (|\beta|+\epsilon)/b_*^2\le C_R(\eta+\epsilon^2)$，故第二行在条带起点到终点的 $L^2$ 差至多 $C_R\sqrt{\eta+\epsilon^2}$。可先取固定紧角块，再耗尽。第一行是初端传来的 $u_0$，而内边界零投影使两列落在同一复直线，直线由 $N$ 的生成方向决定，和 $u$ 横截。因此极限第二行 $v(h)$ 为 $u_0$ 的倍数，$z(h)=v(h)v_0^*=0$。这些都是固定系数的弱迹关系，不把旋量的行列式作为非线性量过极限。

记 $d=1+O(R^{-\sigma}),\rho(0)\ge U_0,z_*(0)=1+O(R^{-\sigma})$ 如 R8-B (8)–(10)。其 (9) 的沿线配方给体能量在 $Y_R$ 上至少为
\[
  \int_{Y_R}\left[d(\rho(0)-h)
       -\tfrac12 a(0)^2(-\theta_{k_R}(0))|z(0)-z_*(0)|^2\right]d\omega .
\]
负项至多 $(1+O(R^{-\sigma}))X^2+C R^{1/2-\sigma}X+C R^{1-2\sigma}$，其中 $X^2$ 是 (13) 初端平方量的极限上界。因 $X^2\le C(1+P)$，严格所得为
\[
 \int_{Y_R}H\,d\omega\le8\pi E_{\rm ADM}
       +(1+C R^{-\sigma})P+C R^{1/2-\sigma}\sqrt{1+P}
                                  +C R^{1-2\sigma}.               \tag{14}
\]
这就得到 (5)。特别 $C R^{1/2-\sigma}\sqrt{1+P}\le C R^{1/2-\sigma}(1+P)$，可得统一的 $8\pi E_{\rm ADM}+o(1)+(1+o(1))P$。

### 3.4　避免保留不必要的误差

对 (14) 的交叉项用 Young，代价 $C R^{-\sigma}P+C R^{1-\sigma}$ 不适合小 $P$。有效的统一陈述是令 $\beta_0=\sigma-1/2>0$，则
\[
       \int_{Y_R}H\,d\omega\le
       8\pi E_{\rm ADM}+ C R^{-\beta_0}
             +(1+C R^{-\beta_0})P .                            \tag{15}
\]
尤其仿射完备外管在 $P\to0$ 的半径列有常数 $8\pi E_{\rm ADM}$。光滑紧切面的外端几何只经 (13) 进入。若只需 (15)，无需讨论端上 $P$ 的额外正则。

## 4　面积的宏观二择

以下 $N$ 未来仿射完备，因此 $\mathcal A$ 非减。所接收的每一条线与初片固定内球发出的外向线相交。在 $r$ 与 $R$ 可比且时空依赖域与内球分开的 AF 局部发展中，无法相遇。为写出精确速率，先将实际用到的几何输入列出
\[
             h(y)\ge R/2-C R^{1-\eta},\qquad y\in Y_R,\quad \eta>0.          \tag{16}
\]
下节给出在任意 $X$ 的 AF 端取某个 $\eta>0$ 的局部证明。不需外区晚时稳定。

写 $m(R)=\sup_{Y_R} a(h)$，则由凹性 $m\le R/2+C R^{1-\eta'}$，$\eta'=\min(\eta,\sigma)$。由 (15)
\[
  \mathcal A\le m\int_{Y_R}a\,d\omega\le
      \big(R/2+C R^{1-\eta'}\big)
               [8\pi E_{\rm ADM}+C R^{-\beta_0}
                                +(1+C R^{-\beta_0})\mathcal A'] .
\]
换言之，$d=\min(\eta',\beta_0)>0$ 时
\[
  \mathcal A'\ge(2/R-C R^{-1-d})\mathcal A-C .                  \tag{17}
\]
因此 $\mathcal A/R^2$ 有极限 $b\in[0,\pi]$，且
\[
          b=0\quad\Longrightarrow\quad \mathcal A(R)\le C R.    \tag{18}
\]
确实乘积分因子 $R^{-2}\exp[-(C/d)R^{-d}]$ 后导数下界可积，量有上界；极限为零时由无穷端反积分即可。若 $b>0$，在每个大倍比区间上除相对长度趋零的半径，可将 $a/R$ 的分布限制到 $0,1/2$ 两端。更精确地，置 $a=0$ 于未抵达方向，则
\[
  \lim_{T\to\infty}\frac1T\int_T^{2T}\int_{S^2}
             (a/R)\,|1/2-a/R|\,d\omega\,dR=0 .                  \tag{19}
\]
这是因为 (17) 的余项还可保留 $cR^{-1}\int a(R/2+C R^{1-\eta'}-a)d\omega$，其积分因子加权在无穷端可积。由面积归一极限，可见 $a/R\simeq1/2$ 的实在方向质量趋 $4b$，此处仿射到达时刻也有 $h/R\simeq1/2$。没有控制 $H_R$ 割迹时，$4b$ 还未必是全角。

在 (18) 的分支，(15) 给初角积分的平均一致有界，(3) 给有界的平均加权剪切。若另知 $m(R)=o(R)$，可由 $\mathcal A\le m[C+C\mathcal A']$ 和 $\mathcal A\le C R$，在 $[R,2R]$ 上取一层 $\mathcal A'\le C$，得 $\mathcal A(R)=o(R)$，(3) 的平均就趋零。更一般，只需 $\mathcal A'$ 有界的层上 $m=o(R)$。下文给一种无需预设 $m$ 的加强。


## 5　只从初值给 (16)

取 $\eta>0$ 使 $(1-\eta)\sigma>2\eta$，$s=R^{1-\eta}$。按 $s$ 为长度单位缩放。在 $r/s\ge2$ 取原 AF 初值，$r/s\le1$ 截断成 Minkowski，中间光滑插值。这里只给波化约系统构造辅助初值，不将违反约束的内块当作真空解。初始 lapse 一、shift 零，按波坐标条件指定相应时间导数。可在 $r>4R$ 再截断。对固定充分大 $m$，
\[
       \|\partial(g-\eta_{\rm flat})\|_{H^m}
                    +\|g-\eta_{\rm flat}\|_\infty\le C s^{-\sigma}.
\]
导数的零阶平方在外部按 $\int_1^\infty r^{-2\sigma}\,dr$ 控制，故常数无需依赖外截断。标准拟线性波能量估计在平坦小邻域给导数能量范数 $E_m$ 满足 $E_m'\le C E_m^2$，零阶量也可用齐次 $H^1,H^2$ 控制（或直接积一次时间）。因此缩放时间 $R/s=R^\eta$ 上 $|\partial g|\le C s^{-\sigma}$，零阶偏差至多 $C R^\eta s^{-\sigma}$。由真空 Cauchy 问题局部唯一性及有限传播，原端严格依赖域中的部分是原 MGHD 的真空外区。具体可取
\[
        2s+(1+C R^\eta s^{-\sigma})t<|x|
              <4R-(1+C R^\eta s^{-\sigma})t
\]
并在内外各留余量，这里换回物理单位。该域过去到原片不碰 $B$。原发射线在此区上用测地线方程逐次估计，$t,\ R-|x|$ 与其仿射长相差至多 $C R^{1+\eta}s^{-\sigma}=o(s)$。故至少到仿射长 $R/2-3s$ 均仍在此区，不能遇从 $F$ 出发的信号。这证明 (16)。这里没有用到接收者处的稳定性，也不涉及无穷远的完备性。

## 6　全角正则抵达时的进一步二择

本节加上每个充分大的 $R$，**从 $S_R$ 的全角入射均到 $N$ 才截断，且始终正则无割**。这允许一大段非线性外部，不要求轴对称，但确实没有处理实际黑洞外区可能出现的自割。令 $h$ 如前，按仿射 $\lambda=t h(y)$ 重标入射面。交叉聚焦 (4) 这次用于**相反方向**。初球另一零向 $j_0=(n_\Sigma+\nu)/2$，$\mu_0=\theta_{j_0}$。末层另一向是 $L/(N_0 h)$，所以
\[
 \mathcal T_R+\int_{S_R}\mu_0(1/h-1/U_0)dA_0
       =4\pi-\int_{S_R}\mu_0/U_0\,dA_0+\int_{C_R}\theta_L/(N_0 h)dA ,
 \quad
 \mathcal T_R=\int_0^1\int_t |\zeta_t|^2dA\,dt .                 \tag{20}
\]
第二项非负，右边前两项之和 $O(1/R)$。可由 Hawking 质量的初球展开，亦可直接见
$\mu_0/U_0=(H_{\rm sph}^2-(\operatorname{tr}_{S_R}K)^2)/4$，
$K$ 项和欧氏二基形无迹误差平方的积分为 $O(R^{-2\sigma})$，Gauss 公式把主要偏差化为初片切向截面曲率的球面积分。后者由初片标量约束 $\operatorname{Scal}_h=|K|^2-(\operatorname{tr}K)^2$ 和收缩 Bianchi 有 $O(1/R)$ 界。具体取初片 Einstein 张量 $G$ 与径向欧氏伸缩场 $X=x^i\partial_i$，$\operatorname{div}_h(G(X,\cdot))=\tfrac12 G:\mathcal L_Xh=O(r^{-2-2\sigma})$ 可积，故初球 $G(X,\nu)$ 的积分有界，换成 $R G(\nu,\nu)$ 误差 $O(R^{1-2\sigma})$。三维切向截面曲率恰为 $-G(\nu,\nu)$。因此
\[
 \mathcal T_R\le C(1+\mathcal A')/R,\qquad
 \int_{S^2}|\nabla h|^2d\omega \le C R(1+\mathcal A').          \tag{21}
\]
第二式使用 [R6-I §1.3 (7)](R6-I.md) 的标定变换，在 AF 固定比例的初领上
$\zeta_t=\zeta_{\rm old}+(I-\lambda\chi_{\rm old})d\log h$。$\gamma/R^2$ 一致正定，$\zeta_{\rm old}$ 的角协分量 $O(R^{-\sigma})$，取初领足够短使矩阵一致可逆。这都来自 $R$ 标度固定环带的 Cauchy 稳定性。由 (16)，所用 $t$ 区间长度有固定下界。这也证明第二式无需 $h$ 的点值梯度控制。

由 $|\nabla U_0|\le C R^{1-\sigma}$ 和 (15)，对 $H=U_0-h$ 用二维 Gagliardo–Nirenberg 不等式得
\[
 \mathcal A\le C\|H\|_2^2\le C\|H\|_1(\|\nabla H\|_2+\|H\|_1)
       \le C\sqrt R(1+\mathcal A')^{3/2}+C(1+\mathcal A')^2 .   \tag{22}
\]
若 $b=0$，(18) 给每个倍比区间上一层 $\mathcal A'\le C$，用单调性推出
\[
     \mathcal A(R)\le C\sqrt R,\quad
     \frac1T\int_T^{2T}\int_{C_R}\sqrt W\,|\chi_L|dA\,dR
                            \le C T^{-1/4}.                    \tag{23}
\]
第二式来自 (3)。顺便，(20) 的扭量通量也在平均意义下为 $O(1/R)$，无需先假定外部正则上界。

若 $b>0$，则事实上 $b=\pi$。取 $T_j\to\infty$，由 (17) 的可积余项和 (19)，在 $[T_j,2T_j]$ 可同时选层使 $\mathcal A'/R\to 2b$ 且 (19) 内积分趋零。因 $\int(a/R)^2\to b$，有 $\int a/R\to2b$。由 (15)，$H/R-a/R\to0$ 于 $L^1$，这里用了 $a\le(1+O(R^{-\sigma}))H$。所以 $h/R$ 趋近取值 $1/2,1$ 的两态函数，前者占初角量趋 $4b$。在 (20) 里初侧项 $\int\mu_0(1/h-1/U_0)\to4b$，而末项由 (16) 至多 $4b+o(1)$。故 $\mathcal T_R\to0$，由初领估计和 Poincaré，$h/R$ 的角方差趋零。两态只剩 $1/2$，即 $b=\pi$。此时由面积极限和 $a\le R/2+o(R)$，所有充分晚层都有 $a/R\to1/2$ 于任意有限次幂，$h/R$ 同样趋 $1/2$。

**结论。** 对这一类管，只要一列层上有固定正比例方向，其 $a/R$ 与 $1/2$ 相隔固定量，就已足以得到 (23)。无需先预设有界末面积。另一支确实不能仅凭“完整光滑零管能接收到无穷远信号”排除。在 Minkowski 初片上从半径 $r_0$ 球向外发出的零管就有 $h=(R-r_0)/2$，$a=(R+r_0)/2$，$\mathcal A=\pi(R+r_0)^2$，落在这一支，当然它不是黑洞事件视界。


## 7　无需面积假设的实际平均散射

本节可独立用。**只需 §1 的完整光滑零管及同端接收，$H_R$ 可有任意自割，不用 (5)、(16) 或全角正则，也不用 Witten 方程。** 令
\[
 E_p(R)=\int_{C_R}p|\chi_L|^2dA,\qquad
 D(R)=\frac1{\mathcal A(R)}\int_{C_R}|\chi_L|\,dA .
\]
因为入射首达面全程负膨胀 $W\ge c/R$，(2) 给
\[
             \int_{C_R}p^{-1}dA\le CR,\qquad
             \left(\int_{C_R}|\chi_L|dA\right)^2\le CR E_p(R).    \tag{24}
\]
由 (3) 及 Stieltjes 分部，
\[
 \boxed{\qquad
     \int_{R_0}^\infty D(R)^2\frac{dR}{R}
      \le C\int_{R_0}^\infty\frac{E_p(R)}{\mathcal A(R)^2}\,dR
      \le\frac{C}{\mathcal A(R_0)} .
 \qquad}                                                        \tag{25}
\]
此式不需要曾经有 $\mathcal A=o(R)$ 或者 $\mathcal A\to\infty$。事实上令 $G(R)=\int_{R_0}^R E_p$，$0\le G\le 5\mathcal A$，于是
$\int_{R_0}^T\mathcal A^{-2}dG\le 5/\mathcal A(T)+10\int_{R_0}^T\mathcal A'/\mathcal A^2$。更一般对减少到零的非负光滑 $\Phi$，若 $\int_{\mathcal A_0}^\infty\Phi(t)dt<\infty$，则
\[
 \int_{R_0}^\infty \Phi(\mathcal A(R))
       \left(\int_{C_R}|\chi_L|\,dA\right)^2\,\frac{dR}{R}<\infty .
\]
例如可取 $\Phi(t)=1/(t\log^{1+\epsilon}(2+t))$。若 $\mathcal A$ 有界可取 $\Phi=1$。

**固定出发角的加强。** 任取 $w\in L^2(F,dA_F)$，同样有
\[
 \int_{R_0}^{\infty}
    \left(\int_F |w(z)|\,|\chi_L(R,z)|dA_F\right)^2
                \frac{dR}{R}\le C\int_F |w|^2dA_F .             \tag{26}
\]
证明可以先按 $w$ 取截断。逐线
\[
 \partial_\tau(\tau\theta/J)=
       \theta/J-\tau|\chi_{\partial_\tau}|^2/J-\tau\theta^2/J ,
\quad
 \int_{R_0}^\infty p|\chi_L|^2/J\,dR\le3/J(f_{R_0})\le3 ,
\]
因 $J(0)=1$，$\theta\ge0$。对固定 $R$ 按 $dA$ 对 $(|w|/J)|\chi_L|$ 使用 (24) 同样的 Cauchy–Schwarz，再用该逐线式即证。故 (25) 测当前面积，(26) 同时测任何固定初标子集，均无需识别相隔很远的两张首达面的入射角。

对于任意固定 $b>1$，(25) 推出
\[
     \lim_{T\to\infty}\frac1T\int_T^{bT}
          \left(\frac1{\mathcal A(R)}\int_{C_R}|\chi_L|dA\right)^2dR=0 .       \tag{27}
\]
(26) 也有同样推论。因而真实端时钟下，剪切或膨胀大于任意给定正常数的面积比例在每个倍比窗中平均趋零，初标比例亦然。若不愿取绝对值平方的面积平均，可以直接解读为测度收敛。$|\chi_L|$ 是光滑物理零管的实际二基形随首达时钟的伸缩，不是比较时空或某个预置的 Kerr 权。用 $N$ 上固定光滑标号看屏幕度量 $q_R$，几乎处处有 $|\partial_R q_R|_{q_R}=2|\chi_L|$。因此对任意固定窗长 $d_0>0$，由 (26)、Fubini 和沿线长度估计，
\[
   \frac1T\int_T^{2T}\int_F\sup_{0\le s\le d_0}
       {\rm dist}_{\mathrm{SPD}}(q_R(z),q_{R+s}(z))dA_F\,dR
                   \longrightarrow 0 ,                          \tag{28}
\]
其中距离用正定二次型上的不变范数。可先沿线用积分上界，不需要定量一致横截角。$\chi_L$ 的张量值不通过折痕作微分；它是 $N$ 自己的形变乘测得的光学时钟导数。

(27)(28) 都不能直接给出 Price 型幂次、角导上界、剪切平方的未截断估计或某个固定球面上的极限 Kerr。物理尺度 $R$ 可能存在越来越稀少的坏层，且平方预算有权 $p$。这一步真正消除的是对 $p$ 及其导数、红移系数和总面积预设的一致控制。


## 8　不同层之间的仿射倍率还有一个角向能量界

沿用 §7，取任意 $S>R\ge R_0$。首达时钟的绝对标定可能很差，但两个实际截面的同一初标仿射长之比有下述界。记 $f=f_R$，$g=f_S$，$q_f=q(\tau=f,z)$，$J_f=J(f,z)$，$dA_f=J_f dA_F$，
\[
        u=\sqrt{f/g},\qquad
        \eta_f(z)=\left(\frac1f\int_0^f\frac{J_f}{J(\tau,z)}d\tau\right)^{-1}.
\]
则
\[
 \boxed{\quad
       \int_F |\nabla u|_{q_f}^2\,dA_F
       \ \le\int_F\eta_f|\nabla u|_{q_f}^2dA_f\le C .
       \quad}                                                   \tag{29}
\]
这里 $0<u\le1$，$1/J_f\le\eta_f\le1$。$C$ 不依赖 $g/f$ 的上界，两层可相隔任意久，不要求 $\nabla f/f$ 或 $\nabla g/g$ 预先可控。$dA_F$ 是初标上的面积，梯度仍用当前屏幕度量。若 $J_f$ 一致有界则同时得到当前面积的真正 $H^1$ 半范数界。

**证明。** (4) 在 §2 的半凹图极限还给
\[
    \int_F\int_0^f |\zeta^{[f]}|_{q(\tau)}^2 J(\tau)
                           \frac{d\tau}{f}\,dA_F\le C ,          \tag{30}
\]
$\zeta^{[f]}$ 为把终高 $f$ 重标到 1 后、在仿射点 $\tau$ 取值的扭量。扭量变换只含一阶导，逐点收敛，故可在 (4) 同时用 Fatou 保留它。$g$ 的类似估计亦成立。取沿每条线平行的屏幕正交架，$D(\tau)$ 将初标 Jacobi 场送到该屏幕，$D(0)=I$，$D'=\chi_{\partial_\tau}D$，$\det D=J$。按 [R6-I §1.3 (7)](R6-I.md)，在共同段 $0\le\tau\le f$，把扭量协向量写在该屏幕正交架中，
\[
  \zeta^{[f]}-\zeta^{[g]}
   =(I-\tau\chi_{\partial_\tau})D^{-\top} d\log(f/g)
   =\partial_\tau(\tau D^{-\top})\,d\log(f/g).
\]
此处 $d$ 是初标导数，最后的等式用了屏幕矩阵的对称性。两式相减消掉旧扭量。乘 $u/2$，平方后以 $J\,d\tau/f$ 积分。$g$ 项恰好变成 $J\,d\tau/g$，$f$ 项的额外因子不超过一。由 (30) 得
\[
 \int_F \frac1f \int_0^f
         \big|\partial_\tau(\tau D^{-\top})du\big|^2 J\,d\tau\,dA_F\le C .
\]
沿线 Cauchy–Schwarz 给内层量下界
$f |D(f)^{-\top}du|^2/\int_0^f J^{-1}d\tau$，即 (29)。特别，不能只在终点试图求逆 $I-\tau\chi$，它可退化，但沿全段有这个精确原函数。无角向导数的高阶假设，无须逐段控制 $D$ 的条件数。


## 9　允许有限仿射寿命的实际通信管

现在删去仿射完备性。保留闭连通 $F$ 及其光滑割前生成线。每线都在割前收到同一个端任意远的信号。记其实际未来仿射寿命 $b(z)\in(0,\infty]$，可以有有限和无限两类。只需管在每个 $C_R$ 及其过去为光滑，所有几何估计局部于各有限试验，无须管的光滑界一致延到寿命末端。由紧初影，每一点不可能在 $M$ 内已接收全部 $R$，所以 $f_R(z)\uparrow b(z)$。

**命题 2。** 对固定发射标定，
\[
   \sup_{R\ge R_0}\|f_R^{-1/2}\|_{H^1(F)}\le C,\qquad
                       b^{-1/2}\in H^1(F),                     \tag{31}
\]
无穷取零。若有限和无限两类都占正初面积，则必有
\[
  \lim_{T\to\infty} T\,|\{T<b<\infty\}|_F=\infty,\qquad
   \int_{\{b<\infty\}}\frac{b}{\log^2(2+b)}\,dA_F=\infty .       \tag{32}
\]
特别不能在一片上统一有限、另一片上仿射完备且几乎处处只含这两类。

**证明。** (30) 的证法未用完备性，因为 $f_R$ 的统一正下界由固定 $f_{R_0}$ 给出。取足够短的固定初领 $0\le\tau\le c_0$，其上 $D,D^{-1},\chi_{\partial_\tau},\zeta_{\rm old}$ 有界，$J$ 有正下界，$I-\tau\chi_{\partial_\tau}$ 的最小奇异值至少 $1/2$。扭量变换给
$\int_F f_R^{-1}|d\log f_R|^2dA_F\le C$，即 (31)，由弱下半连续性过极限。进一步 (30) 在 $f=b$ 的有限部分也保留，只需按 $b\le M$ 截断，$\tau\le c<b$ 的固定段上让 $f_R$ 先过极限。为严谨，在 $\{c+\epsilon<b\le M,\ f_{R_1}\ge c+\epsilon\}$ 上固定 $R_1$，$f_R\to b$，相关系数有界，$df_R=-2 f_R^{3/2}d(f_R^{-1/2})$ 弱收敛到相应导数。以可数矩形和单调逼近即得整个有限部分的同一平方上界。

置 $u=b^{-1/2}$。两类均有正初面积时，某固定小 $\epsilon_0>0$ 使 $\{u>\epsilon_0\}$、$\{u=0\}$ 同时有正面积。连通紧曲面的相对等周不等式给所有 $0<t<\epsilon_0$ 的 $\{u>t\}$ 周长统一正下界，按有限周长意义几乎处处使用。共面积及 Cauchy–Schwarz 给
\[
   c\epsilon\le\int_{0<u<\epsilon}|du|dA_F
    \le|\{0<u<\epsilon\}|_F^{1/2}
               \left(\int_{0<u<\epsilon}|du|^2dA_F\right)^{1/2}.
\]
末因子趋零，取 $\epsilon=T^{-1/2}$ 给 (32) 第一式。将共面积乘 $1/(t|\log t|)$，从 $0$ 到足够小的 $\epsilon_0$ 积分发散，再用 $du\in L^2$ 即给第二式。没有从某个初角上单条线的无穷寿命推得正面积。

此结论适用于实际弱出口前的混合情形，但需要**同一闭发射面全部方向在割前能不断收到该端**。若只知 [R9-B §§2–3](R9-B.md) 的正测度发射标号，(4) 在未知角边界上会有边界项；不能据此跨过发射侧的任意割迹。这里一直允许入射侧首达面的折痕。


### 9.1　从面积零到容量零，及一条连续的完备线族

有限寿命方向集若面积零，则它的 $H^1$ 容量也是零。事实上 $u_R=f_R^{-1/2}$ 连续、在 $H^1(F)$ 弱收敛到零，而在任一紧集 $\{b\le M\}$ 上 $u_R\ge M^{-1/2}$。这些集紧是因为 $b=\sup_R f_R$ 下半连续。Mazur 引理的凸组合强收敛到零，仍给同一逐点下界；乘 $2\sqrt M$ 就在该紧集的一开邻域大于 1。由容量定义和可数次可加上界得结论。特别在这一情形下，有限寿命标号不能含非平凡连通紧集。

反过来，若有限寿命方向占正面积，完备方向只需含一非平凡连通紧集 $K$，则 (32) 也成立，**无需完备方向有正面积**。只有 $K$ 面积零且全部完备方向面积零时还需说明。此时 $U_t=\{u<t\}$ 是包含 $K$ 的开集，面积随 $t\downarrow0$ 趋零。其周长仍有正常数下界。取 $z_0\in K$，在小于单射半径的固定环带 $r_1<d(z_0,\cdot)<r_2$，使 $K$ 连通穿过所有半径。每张距离圈与 $U_t$ 的交都有正长度；只有总长度趋零的一批半径可让几乎整圈都在 $U_t$。在其余几乎每个半径上，截集在圆上的一维周长至少 2。对距离函数作有限周长切片即可。用 $U_t$ 替代原来的超水平集重复共面积证明。这里用的是实际点值的上半连续性，避免将某个 $H^1$ 代表在一条曲线上任意重定义。


## 10　正则全角非宏观支上的无权幂次

最后把 §§6、7 合起来。取 §6 的 $b=0$ 分支（此处 $b$ 是 $\lim\mathcal A/R^2$），$d\pi_R$ 可取当层概率面积 $dA/\mathcal A(R)$，也可取固定初标概率面积 $dA_F/|F|$。对每个 $0<q<1$，
\[
 \frac1T\int_T^{2T}\int_{C_R}|\chi_L|^q\,d\pi_R\,dR
        \le C_q\left(\frac{\log T}{T}\right)^{q/4},\qquad
 \frac1T\int_T^{2T}
       \left(\int_{C_R}\min\{|\chi_L|,1\}\,d\pi_R\right)^2dR
        \le C\sqrt{\frac{\log T}{T}} .                          \tag{33}
\]
指数 $q<1$ 只用于容许面积很小的角峰；这里去掉的是 $\sqrt W$ 和 $p$，不把小幂积分当作平方通量。

证明。$\mathcal A'>1$ 的半径总长 $O(\sqrt T)$，由 (23)。在余下每层，(21) 和 (15) 给 $\|\nabla H\|_2^2\le CT$，$\|H\|_1\le C$。单位球面 Moser–Trudinger 不等式得
$\int\exp(cH^2/T)d\omega\le C$。任给固定大 $N_1$，取充分大的 $B$，则 $H>B\sqrt{T\log T}$ 的初角质量至多 $C T^{-N_1-2}$，在当前实际面积和 $F$ 初标面积下均至多 $C T^{-N_1}$，因 $a\le CT$ 且 $J\ge1$。以下称其余部为正常部。在正常部 $W^{-1}\le C\sqrt{T\log T}$。以 (2) 代入 (24)–(26) 的同一证明，把 (24) 右端的 $R$ 换成 $C\sqrt{T\log T}$，便有
\[
   \frac1T\int_T^{2T}
       \left(\int_{\rm 正常部}|\chi_L|\,d\pi_R\right)^2dR
       \le C\sqrt{\log T/T}.
\]
这里全坏层的正常部取空，另一因子仍用全部 $E_p$ 或 (26) 的固定标号积分。由此和坏时、坏角的测度立即得截断式。对于小幂式，正常部用 Jensen，坏角部分用
$\int_D|\chi_L|^q\,d\pi_R\le\pi_R(D)^{1-q}(\int|\chi_L|d\pi_R)^q$
和 (25)(26)，让 $N_1$ 依 $q$ 选大；坏时部分由同一全层平方平均上界及时间 Hölder，代价 $O(T^{-1/2+q/4})$。三项合并给 (33)。特别每个充分晚的倍比窗中，真实时空层上有定量的多数面积形变小量，没有假设末态质量或角动量的存在。


## 11　全局假设的删减与核对

§§1–2、7–9 不用初始分离面、外侧定向、单端或 $N$ 的单射性。精确地，可取从一紧连通光滑抽象二面 $F$ 在初片的类空浸入及所选未来零法向出发的仿射族。要求它到每次所用接收以前是零超曲面浸入，即无焦，不要求无自割；每条线收到同端所有充分大的 $R$，并以初片标记而非环境点计重。$F$ 紧且与大初球不交，故与任一入射到达方向仍横截，若相切则同一零线在初片有两个不同足点。固定 $R$，每个方向略过接收后就严格进入 $I^+(A_R)$，附近的方向也能走到该点所在的小开邻域，由紧性便得所用闭仿射段组成紧集。每一局部浸入片的上支撑和 Sard 论证照旧；层面积、Gauss–Bonnet 和积分都在抽象曲面计算。式 (24) 只用 $a\le C R$ 与逐点 $W\ge c/a$，不需要入射角一一覆盖。若改用这一浸入版本，§2 末段的 Jensen $O(\log T)$ 推论须另给总面积的多项式上界，不能直接用无重数面积式；(2)(3)(25)–(32) 均不依赖这个推论。§3 用到带内壁的真实域，§§4、6、10 的宏观面积估计仍按各自原假设。

两处容易混淆的逻辑也单列。第一，(23) 的 $\sqrt R$ 是物理**面积**上界，并非半径估计；由 (18) 的 $\mathcal A=O(R)$ 再用 (22) 选层才得到。第二，(30) 使用 $\tau$ 从同一固定截面起算的端点重标。若把 $p$ 直接改成剩余仿射长度除时钟导数，另一端会出现不同号且未知的边界贡献，在不完整管上不能因此套 (25)。

相关已有方法有 [Mars–Soria 关于零超曲面上 Penrose 不等式的工作](https://arxiv.org/abs/1511.06242)。本稿未声称证明一般 Penrose 不等式；(4) 采用标准仿射交叉聚焦，沿用本组 R6-I 的扭量变换和 R8-B 的入射旋量代数。本文各式为本次推导候选，尚未系统核对等价形式的优先权。


### 11.1　可局部化的一种边缘条件

还有一个不需闭管的情形。取固定初标开盘和紧支光滑 $0\le\psi\le1$，在 $\operatorname{supp}\psi$ 都有各次接收及无焦，只在 $\operatorname{supp}d\psi$ 的一小领要求统一
\[
                  f_R\le C,\qquad J(f_R)\ge c>0 .                \tag{34}
\]
这些边缘条件例如可由一致有界的有限仿射寿命及一致正的末面积比推出。内盘允许 $\sup f_R\to\infty$。则在 $\{\psi=1\}$ 上有 (2) 第一项的常数上界、(30)(31)，并在其内部连通小圆盘有 (32) 的局部结论（周长取相对周长）。

证明用 [R6-I §§1–2](R6-I.md) 消去 Gauss 曲率角导的等式。在 $\tau=t f_R$ 标定下，取平行屏架角联络 $\alpha$，$Z=\alpha-*\zeta$，
\[
   \partial_t(\theta_jdA)=d(2*\zeta+Z)+|\zeta|^2dA,\qquad
   \partial_t Z=2*(\chi_{\partial_t}\zeta).
\]
乘 $\psi^2$ 积分，左端终值非正，初值有界。半凹图先按 §2 光滑化，固定 $R$ 取极限，最高角导奇异部分符号仍有利。边领中以 $J(0)=1$，Raychaudhuri 给
$\int_0^1(1-t)|\chi_{\partial_t}|^2dt=\theta_{\partial_t}(0)-\log J(1)\le C$。
这里初始膨胀可正可负，仅在边领用了 $f_R$ 上界。因此屏幕最大最小长度比 $\delta(t)$ 至多 $C\exp(C\sqrt{|\log(1-t)|})$。置 $A=J^{1/2}|\zeta|$，按固定初标范数
\[
 \int_0^1(|*\zeta|+|Z-Z(0)|)dt
 \le C\int_0^1\sqrt\delta(1+(1-t)|\chi_{\partial_t}|)A\,dt
 \le C\|A\|_{L^2_t}.
\]
$Z(0)$ 中的未知项是 $-*_0d\log f_R$，与 $d(\psi^2)$ 配对后在固定初标分部，只需边领上的 $\log f_R$ 有界。遂将侧面代价界为
$C+C(\int\psi^2 A^2)^{1/2}$，吸收即得。全程无需边缘的高阶角导，也没使用 $J$ 在中心的下界。若仅有面积正的有限寿命标号而无 (34) 的边领，尚无法直接局部化。


### 11.2　另一种可容许完整边线的条件

若在同一边领 $\chi_{\partial_\tau}\equiv0$，则 (34) 也可删掉。重标不改变零形变，$q$ 不变，角标架可选成与 $t$ 无关的屏幕架，$Z_t=0$。这时侧面仅有固定角联络和一次 $\zeta$ 项，直接按 Cauchy–Schwarz 吸收。此情形包括边领生成线仿射完备且起始膨胀为零，因 Raychaudhuri 迫使其全部形变为零。若内盘也完整，§7 的固定初标检验 (26) 于是对所有支在内盘的 $w$ 成立。此处并不假定这些边线存在于一般动态事件视界。


边领的一个直接替代是逐线
$\int_0^1(1-t)|\chi_{\partial_t}|^2dt\le C$
并且存在随 $R$ 变化的常数 $c_R$ 使 $\int_{\operatorname{supp}d\psi}|\log f_R-c_R|dA_F\le C$。这两项正是 §11.1 控制 $\delta$ 和最后一次分部所需的量，因 $\int_F\Delta_F(\psi^2)dA_F=0$。单凭初膨胀非负推不出这两项。

## 12　交接与首个缺口

本次优先可复用的是 (2)(25)(26)(29)。它们把同一端的实际迟到信号所给的时钟直接用作零管参数。无需外部趋 Kerr、总面积有界、非仿射率符号或入射首达面无自割。§11 允许固定出发面上的非焦自交按初标计重。其次，(11) 的自由迹估计使 R8-B 的内球 ADM 方法在正膨胀接缝处只多付面积正增长，见 (5)(15)。光滑完整全入射面且不是宏观饱和的支上才有 (23)(33) 的幂次界。有限寿命方向与完整方向共存的必要条件见 (31)(32)，包含与实际弱出口紧邻但未假定出口全局穿越的情形。

**离原题的首个缺口。** 尚未从任意弱延拓或一个坏初值开球得到贯通同端所有大信号的闭出发面无焦列，或有 §11.1 边领的局部角盘。即便给出这些，(25) 是真实剪切绝对值的面积平均，尚不控制平方尖峰、足够高角阶和内部非线性传递，不能代替有限实验的反向下界。首达方向有折痕时也未从 (18) 自动得到 (23)，更未由此得到 Kerr 背景像在一般 $X$ 中稠密。没有原题完整证明或反例。后续最具体的是在固定出发面自割前，用实际可见标号取得允许分部的角边缘，或把 (29) 和 (25) 用于控制初端时钟上的真实束宽。


一个直接给后续实验的选窗量词。固定有限个初标测试 $w_i\in L^2(F)$、有限个固定长度 $d_j$ 及任给 $\epsilon>0$。由 (25)(26) 对 $[T,3T]$ 的尾积分趋零和 Fubini，在 $[T,2T]$ 相对长度趋一的一批起始层 $R$ 上，以下所有量同时小于 $\epsilon$：
\[
   \int_R^{R+d_j}\!\left[D(s)^2+
       \sum_i\left(\int_F |w_i|\,|\chi_L(s,z)|\,dA_F\right)^2\right]ds .
\]
这个选择对测试的有限合并有效，不能让初标函数随未知坏角作无界范数的自适应选择。这里也未声称每个窗的全部时间层同时好。


**R9 停点。** 2026-12-27 11:08 UTC 起，2026-12-27 11:33:18 UTC 写停点，新增席约 25 分钟自然经过，按本轮负责人至 11:33:34 的滚动安排收笔。无单独核实的故障补时。未另开研究轮或终审。
