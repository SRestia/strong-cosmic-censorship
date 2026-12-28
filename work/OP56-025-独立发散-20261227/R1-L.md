# R1 负责人　首点与反向选角

## 1　反向概率

取 [主攻 R10-M §§7–8](../OP56-025-GPT标准轮-20261227/R10-M.md) 的真空 Bel–Robinson 流，$J(k)=-Q^\sharp(\cdot,k,k,k)$，沿 $J$ 水平平移未来零向量 $k$。各类空片以任意未来单位场 $U_i$ 规定单位频率，$n_i$ 为片的未来单位法向。记
\[
 d\Lambda_i=-g(n_i,J(k))\,dA_i\,d\omega_{U_i},\quad
 d\rho_i=\int_{S^2}d\Lambda_i,\quad
 \mu_{i,x}(d\omega)=d\Lambda_i/d\rho_i,\quad k=U_i+\omega .
\]
零密度点任选。由主攻组 (25) 逆向，若 $e_i$ 为从第 $i-1$ 片单位频率平移至第 $i$ 片的频率，$b$ 为反向映射，则
\[
 b_*(e_i^5\,d\Lambda_i)\le d\Lambda_{i-1}.                   \tag{1}
\]
即水平散度为零、壳体积 $\lambda d\lambda d\omega$、穿面密度三次齐次。在光滑紧前缀，停滞例外按 (25) 以相体积消去。域向过去不漏，测度差来自前向丢失。

固定任意有限列类空片，在顶片从子测度 $dm\le d\Lambda_N$ 按 (1) 反行，每到一片可在原点**重抽方向**，转移核只须保持 $\mu_{i,x}$。例如忘掉来向，独立按 $\mu_{i,x}$ 再抽，或分区后只在原区内重抽。则
\[
 \int dm\ {\mathbb E}\big[\prod_i e_i^5\big]\le \rho_0(\Sigma_0).       \tag{2}
\]
逐片将带权测度压至下片，(1) 给 $\le d\Lambda_{i-1}$，保持核仍有此界，归纳即可。核可依位置和旧方向，不使用未纳入状态的未来历史。非负球多项式 $-g(n_i,J(U_i+\omega))$ 次数至多三，有限维范数等价给 $\mu_{i,x}(A)\le C |A|/(4\pi)$，与 Petrov 型和快度无关。

## 2　首点迫使任意切法下绝大多数反向链有幂次增益

用 [R6-E §7.3 (20)](../OP56-025-GPT标准轮-20261227/R6-E.md) 作曲率集中输入。取深度 $r$ 板内试验尺度 $a$，$V_q$ 从合格起点 $o$ 到 $q$ 的极大终速，起点体积 $\gtrsim a^4$。如 [R10-M §8 (31)–(32)](../OP56-025-GPT标准轮-20261227/R10-M.md)，用原图时 $t$ 及有界轴 $U$，在末层取
\[
 dm_r={1_{\rm 合格}\over r a^4}
 { -g(V_q,J(k))\over dt(J(k))}\ [-g(V_q,k)]^{-5}
  \ d\Lambda_t\,dt\,d^4o,\qquad -g(U,k)=1 .                     \tag{3}
\]
由 (26)、(28) 的球积分及 (20)，$m_r(1)\gtrsim 1/r$。最后一段的 $e_N$ 按起点单位频率前运至 $V_q$ 量得，故 $e_N^5$ 恰消去 (3) 的负五次幂并给出该段 (1) 的换元。余下因子沿每条流线积分有统一界，比值为 $d_t l_o(q(t))$，合格时该单调时距至多 $Ca$，长度 $O(r)$ 的光速有界路对应的 $o$ 总体积至多 $Cra^3$。故反推至板以前任一中间片的测度 $\le C d\Lambda_{N-1}$。

将 (3) 归一，任意板前分割及上述核得到常数不随切片数增加的结论。以 $G=\prod_i e_i^{-1}$ 记频率倒数乘积，
\[
 {\mathbb E}[G^{-5}]\le C r\,\rho_0(\Sigma_0),\qquad
 {\mathbb P}\{G< r^{-1/5+\epsilon}\}\le C r^{5\epsilon}\rho_0(\Sigma_0).
                                                               \tag{4}
\]
独立再抽时每次可避开 $\mu$ 质量至多 $\delta_i$ 的任意指定方向，只要 $\prod_i(1-\delta_i)\gg r^{5\epsilon}$，仍有同时避开且获上述增益的链。$N\asymp\log(1/r)$ 时能每次避开固定小比例。证明只用条件概率。可删的是试验 $k$，不是 $J(k)$ 的球面积，纯 N 型下后者为一点。重抽后 $G$ 也不是一条路的净平移。尚缺从弱出口强迫某一切法下重抽后无增益的定理。

## 3　保留净平移，任意旋转三个内方向

以下不用 §§1–2 的重抽。取正交架丛，记架 $F:\mathbb R^{1,3}\to T_qM$，$T=Fe_0$。内部任意固定三根非零未来因果向量 $a_i$，时间分量 1。用
\[
     X(F)=-Q^\sharp(\cdot,Fa_1,Fa_2,Fa_3)
\]
的水平提升，加竖直分量 $F\,A(q,F)$。要求 $A$ 取值于固定 $e_0$ 的旋转代数，给定 $q,T$ 时在旋转纤维上无散。例如右乘系数只依 $q,T$，或在一条轴上作速度不随该轴旋转相位变化的剪切。允许任意大的光滑系数。若三个 $a_i$ 严格类时且 Weyl 非零，则 $X$ 未来因果且非零，纯辐射时可为零传向量（指模长为零）。若全用零向量则 $X$ 非零时为零模，由 Weyl 旋量分解。

**性质。** 此流对 $dV_g\,dF$ 无散，$dF$ 为 Haar 测度，且 $T$ 确实沿轨道平行。水平部分在正规标架下只对 $Q$ 求散度，其余用右不变性和 $Ae_0=0$。在任意光滑紧前缀，反行的 $T$ 相对于固定时轴的快度变化有界（常数可依前缀），因坐标光速有界且 $T$ 平行。余下是紧旋转纤维，故除穿面通量零集外，回溯击中底片。若原参数无限就会扫过无限体积，与上述前缀上的有限相体积矛盾。

令 $B=-g(U_0,T_{\rm 底})$，$U_0$ 是底片法向。取末板测度
\[
 dM={1_{\{\rm 合格,\ -g(T,V_q)\le 2\}}\over ra^4}
       [-g(V_q,X)]\,dF\,dV_g(q)\,d^4o.                    \tag{5}
\]
对固定 $T$ 作归一旋转平均。由 $Q$ 无迹，三重旋转平均为
\[
 \int X\,dR=\left(1+\tfrac13\sum_{i<j}\mathbf a_i\cdot\mathbf a_j\right)
                   (-Q^\sharp(\cdot,T,T,T)).
\]
三阶旋转不变量的全反对称部分由 $Q$ 对称性消失，系数介于 $1/2$ 与 $2$。$T$ 在 $V_q$ 定半径双曲球中时，后一个向量与 $-V_q$ 缩并和 $Q(V_q^4)$ 一致可比，由因果正性即可。故 $M(1)\gtrsim1/r$，常数与内方向和转速全无关。

由无散及 (3) 的同一时距单调性，(5) 压回底片至多为 $C[-g(U_0,X)]dA_0dF$。这里沿实际运动架取 $d_t l_o$，对任意给定的无散转动律只算一次。在 $B\le b$ 上该通量密度 $\lesssim b^3 Q(U_0^4)$，Haar 体积 $\lesssim b^2$。因此
\[
 \boxed{\quad {\mathbb P}_{M/M(1)}\{B\le b\}
             \le C r b^5\int_{\Sigma_0}Q(U_0^4)\,dA_0 .\quad}      \tag{6}
\]

若 $a_i$ 均在同一严格类时紧帽中，(5) 的密度还可逐点换为 $Q(V_q^4)$，代价是固定常数。故同一个与转动律和三内向均无关的概率空间，对任意预列的 $o(r^{-5\epsilon})$ 套选择，存在占比趋一的共同终架，在所有这些真路上净平移快度因子同时超过 $r^{-1/5+\epsilon}$。内方向全零模时，(5) 至少对任意多种转动律相同。任意依 $r$ 所选的转动律亦可用，根本无需估计系数导数或总旋转量。不能回溯后才逐架另挑转动律，除非先付出相应的并集代价。

和 §2 的区别是 (6) 只用同一条受控路径上一根平行的真时间轴。例取 $a_1=a_2=e_0,\ a_3=e_0+\delta e_1$，$0<\delta<1$，则流向在每点受可转动的空间应力列调制，$T$ 仍完全平行。纯 N 型时三槽的方向调制全部失去作用。对一般 Weyl，仍须找能使 (6) 失败的转动律。

## 4　无源零面附近的横向对数振幅

参照 [主攻 R7-L §2 式 (2)–(4)](../OP56-025-GPT标准轮-20261227/R7-L.md) 的仿射零图及 [R1-D §2](R1-D.md)。考察 [主攻 R11-P §1 的 (N)](../OP56-025-GPT标准轮-20261227/R11-P.md) 所遇的从内侧逼近的非负膨胀图。条件是实质性的。

**命题。** 设
\[
 g=2\,dr\,dv+H\,dv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^B dv)
\]
在 $r>0$ 光滑真空，至 $r=0$ 连续非退化且 $W^{1,2}$，$H_0=b_0=0$，$\partial_v\mu_0=0$，$\mu=\sqrt{\det q}$。设 $R(v,y)>0$ 为统一 Lipschitz 的内图，位于固定略小盒，切口 $r=R$ 的未来零法向膨胀密度 $\Theta_R\ge0$（分布意义，法向与 $\partial_r$ 配对为一）。则每个内紧柱 $I\times D$，$D$ 为圆盘，都有
\[
 \int_I\!\int_D|\log R-\dashint_D\log R(v,z)\,dz|\,dy\,dv
       +\int_{I\times D}|d_yR|^2/R \le C_{I,D}.               \tag{7}
\]
常数与正下界无关。无需图本身为零图。若 $R_j$ 一致收敛于 $R_\infty\ge0$，则几乎每个 $v$ 要么 $R_\infty(v,\cdot)$ 全零，要么零集为面积零集。对数振幅界对两点差积分再用 Fatou 即得。

**第一步，移动切口。** 记 $N=\partial_r$，$L=\partial_v-b^A\partial_A-H\partial_r/2$，$U=q^{-1}\partial_rq/2,\ \ell=\mathrm{tr}U,\ \omega_A=q_{AB}\partial_r b^B/2$。在 $v$ 固定、$r=h(y)$ 的切口，使用 $E_A=\partial_A+h_A N$，$L_h=L-(d_yh)^\sharp-|d_yh|^2N/2$，度量 $q_h=q(h,v,y)$。由 $\nabla_{E_A}N$ 的 $N$ 系数得到法联络 $\Omega_h=\omega(h)-U(h)d_yh$，此处 $(Ud h)_A=U_A{}^B h_B$。令 $\Theta_h=\mu_h\theta_{L_h}$。沿 $N$ 平移切口和对高度作一般变分，分别得
\[
 \delta_1\Theta_h=\mu_h(K_h-\mathrm{div}_{q_h}\Omega_h-|\Omega_h|^2),\qquad
 \delta_f\Theta_h=f\delta_1\Theta_h-\mu_h(\Delta_{q_h} f+2\Omega_h\cdot df).
\]
第一式是 R7-L (4)，在 $r'=r-h$ 仍是同型仿射图。第二式也可直接在该图看一阶项，倾斜法向给 $-\Delta f$，两次交叉槽各给 $-\Omega_h\cdot df$。从而取 $h=\lambda R$、$Z_\lambda=\Omega_{\lambda R}+d_y\log R$，
\[
 {1\over R}\partial_\lambda\Theta_{\lambda R}
 =\mu_{\lambda R}\{K_{\lambda R}-\mathrm{div}_{q_{\lambda R}} Z_\lambda-|Z_\lambda|^2\}.        \tag{8}
\]
核心在对全部比例的切口使用本身的几何。

$\lambda$ 离零时光滑逼近 Lipschitz 的 $R$，用 $\Theta_{\lambda R}$ 的散度表达及下步曲率原函数传递。对固定 $R>0$，$\Theta_{\lambda R}$ 在 $\lambda\downarrow0$ 二进平均下分布趋零，包括乘固定 Lipschitz 的 $1/R$。由
\[
 \Theta_h=\partial_v\mu_h-\partial_A(\mu_h b_h^A+\mu_h q_h^{AB} h_B)
 +(\partial_r\mu)_h[-h_v+b_h\cdot dh+|dh|_{q_h}^2/2-H_h/2]
\]
前两项极限是 $\partial_v\mu_0=0$。最后一项中 $h_v,dh=O(\lambda)$ 且 $|H_h|\le\sqrt{h\int_0^h|\partial_r H|^2}$，在 $\lambda\in[\eta,2\eta]$ 作 Cauchy 估计即趋零。先固定内柱上 $\min R>0$，不用极限关于 $R$ 一致。

**第二步，移动曲率。** 对内紧光滑 $\phi$，有 $|\int \phi^2\mu_h K_h\,dv\,dy|\le C_\phi$，$h=\lambda R$。用二维定向正交标架的联络一形式，曲率密度是其外微分。取正定矩阵平方根给标架，一形式各项为 $B(q_h)\partial_i q_h$ 的线性组合。这也定义 Lipschitz 情形的分布曲率。每项从固定内层 $r_*$ 积至 $h$，
\[
 B(q_h)\partial_i q_h=[B(q)\partial_iq]_{r_*}
 +\partial_i\int_{r_*}^{h} B(q)\partial_rq\,dr
 +\int_{r_*}^{h}(\partial_r B\,\partial_i q-\partial_i B\,\partial_r q)\,dr .
\]
故与固定光滑函数配对一致有界，无须切口上一阶导数迹。对 (8) 乘 $\phi^2$ 积分，散度用平方吸收，以下限二进平均趋零，得
\[
 \int_{I\times D}\!\int_0^1 |Z_\lambda|^2\,d\lambda\,dy\,dv\le C_{I,D}.       \tag{9}
\]
由于 $|d_y R|$ 有界，$R\int_0^1|\Omega_{\lambda R}|^2d\lambda\lesssim\int_0^R|\partial g|^2dr$，(9) 已给 (7) 第二项。

**第三步，除去法联络。** R7-L (4) 第二式给
\[
  \partial_r\omega_A=\partial_B(-U_A{}^B+\delta_A^B\ell)+O(|\partial g|^2).
\]
从 $r_*$ 积到 $\lambda R$，再在 $\lambda\in(0,1)$ 平均。导数移出积分的上限误差和 $\Omega_{\lambda R}-\omega(\lambda R)$ 同受
\[
 C\left(\int_0^R|\partial g|^2dr\right)^{1/2}|d_yR|/\sqrt R
\]
控制，故均为局部一致 $L^1$。保留导数的项为角散度作用在局部一致 $L^2$ 的场上。和 (9) 合并，
\[
 d_y\log R=F+\operatorname{div}_y G,\qquad
    \|F\|_{L^1(I\times D)}+\|G\|_{L^2(I\times D)}\le C_{I,D}.    \tag{10}
\]
每个 $v$ 在盘内对有界零均值测试取 Bogovskiĭ 解，$W^{1,4}_0$ 范数受一致控制，故自身一致有界。将 (10) 与此解配对再积 $v$，即得 (7)。证毕。

第一处未证是任意弱出口未给这种仿射坐标。即便满足条件，(7) 也允许零面积的接触线。仅有 (N) 在脱开区成立时，不可把公式 (8) 直接除以零，只能在有严格正逼近或另有零集处理时使用。

## 5　接触角点的尖锐阻断

延用 §4 的仿射无源图，取屏幕上接触角标 $y_0=0$。给出 [R11-P §4](../OP56-025-GPT标准轮-20261227/R11-P.md) 内图一个可用的排除。在包含 $v_0$ 的小区间 $I$ 上，假定角扇形 $0<|y|<c,\ \theta\in J$ 全在脱开区，$J$ 的开角（按 $q(0,v_0,0)$ 度量）严格大于 $\pi/2$。仅须 $R$ 在扇形内部局部 Lipschitz，满足
\[
 \Theta_R\ge0,\qquad R_v\ge c_1 |d_yR|^2-C R,\qquad 0<R\le C |y|^2 .       \tag{11}
\]
再设对某个覆盖所用小柱的固定径深 $r_*$，
\[
 \int_{I\times B_\rho(0)} E\,dv\,dy=o(\rho),\qquad
 E=1+\int_0^{r_*}|\partial g|^2\,dr .                              \tag{12}
\]
**结论是不存在这样的图。** 特别，脱开区若有内切圆盘，其切点必在由图卡单独决定的 $\mathcal H^1$ 零测角集内。这里取可数内区间，(12) 失败集的一维零测性由有限绝对连续测度的密度覆盖引理。不能从这点径直断言不存在任何切点。

**证明。** 线性改角坐标使冻结度量为单位阵，取 $s=-\log|y|$、极角 $\theta$。定非负光滑内支 $\psi$ 于 $J$，$\int\psi^2=1,\ \int|\psi'|^2<4$，可由首 Dirichlet 特征函数逼近。限缩时间区间，使 $q_h$ 任意接近单位阵，记近似误差为 $\epsilon$，取非负光滑内支 $w(v)$，$\int w=1$。令 $Z_s,Z_\theta$ 为 §4 中 $Z_\lambda$ 作为一形式在圆柱坐标的分量。除曲率密度外，(8) 测试与积分均用 $ds\,d\theta\,dv\,d\lambda$，二维 Dirichlet 积分在平直极坐标下无权。

在每个单位长度的 $s$ 区间，$\rho=e^{-\lfloor s\rfloor}$，选常层 $r_0\in[\rho,2\rho]$ 使 $\int_{I\times B_{2\rho}}|\partial g(r_0)|^2=o(1)$。在 (12) 中放大固定倍数不影响结论。把 §4 第二步的 $r_*$ 换为 $r_0$，$h=\lambda R\le C\rho^2$。凡支撑在该角环、角笛卡尔导数零至二阶 $\le C\rho^{-j}$ 的测试，曲率密度配对一致为 $o(1)$。事实上固定层代价 $o(1)$，余项由
\[
 C\rho^{-2}\int_{I\times B_{2\rho}}\int_0^{2\rho}|\partial g|\,dr\,dv\,dy
  +C\rho^{-1}\int_{I\times B_{2\rho}}E=o(1)
\]
控制。

取 $s$ 上在 $[s_0,S]$ 为一、两端各添一个单位平滑过渡带的 $\chi$。用 $w\chi^2\psi^2$ 测 (8) 再积分，角环光滑分解给全部曲率项 $o(S)$。先以 Cauchy 得 $\int w\chi^2\psi^2|Z|^2\lesssim 1+S$。再在平直主项中只对角分量配方，利用 $2\psi\psi' Z_\theta-\psi^2 Z_\theta^2\le|\psi'|^2$。两端 $\chi'$ 项代价 $O(\sqrt S)$。冻结误差至多 $C\epsilon S+o(S)$，其中 $C$ 只用 $\psi$ 及固定椭圆界，因主项中 $w$ 不被微分。故
\[
 \int_{s_0}^S\int w\psi^2 Z_s^2
 \le S\big(\int|\psi'|^2+C\epsilon\big)+o(S).                     \tag{13}
\]

要点是去掉可能极大的法联络。置 $M(s)=\int w\psi^2(-\log R)\,dv\,d\theta\ge0$。有
\[
 \left|\int\!\int \chi^2 w\psi^2(\Omega_{\lambda R})_s\right|
 \le o(S)+O(1)+\sum_{j=s_0-1}^S C e^{-j/2}(\int_j^{j+1}M)^{1/2} .                          \tag{14}
\]
说明细节。每个角环用同一个 $r_0$ 和 §4 第三步的 Codazzi。若测试在该环厚度方向光滑截断，固定层和散度积分与上述移动曲率一样为 $o(1)$，因为折返到 $dy$ 时测试一形式大小 $O(\rho^{-1})$、一阶 $O(\rho^{-2})$。


余下的 $U\,d_yR$ 和变上限误差总计每环至多
\[
 {C\over \rho}\left(\int E\right)^{1/2}
 \left(\int \chi^4 w^2\psi^4\,|d_yR|^2/R\,dy\,dv\right)^{1/2}
 \le C\sqrt\rho\,\left(1+\int_j^{j+1}\chi^4 M\,ds\right)^{1/2}.
\]
最后一步用 (11) 除以 $R$，乘 $w^2$ 沿时间分部，$|(w^2)'|\le Cw$。因此 (14) 实际可在求和内保留 $\chi^4$。可取整数 $s_0,S$；对 $\chi$ 的角环分解在交界有固定重叠，以上对各整环的上界仍成立。

为避免对 $M$ 有任何先验增长要求，取最后过渡带上 $\chi^2=\xi(s-S)$，$\xi$ 光滑单调从 1 至 0，令 $L_S=\int_S^{S+1}(-\xi')M$。

令 $\xi$ 在 $(0,1)$ 上严格递减且 $-\xi'\ge c\xi^4$ 于 $[1/4,1)$，两端平滑到常数（如归一化积分核 $\exp[-1/(t(1-t))]$ 的尾函数）。将 $S$ 遍历半整数，同一证明对末环只积到 $S+1$。在 $[s_0,S+1]$，
\[
 \int_{\text{任一单位段}}\chi^4 M\le C(1+\max_{s_0\le k\le S}L_k),
\]
常数项容纳固定起始区间。事实上每个过渡带的中半段上 $-\xi'$ 有固定下界，这些中段连续覆盖到 $S+3/4$，最后部分由 $-\xi'\ge c\xi^4$ 收尾。于是由 $Z_s=(\Omega_{\lambda R})_s+\partial_s\log R$、(13) 的带 $\chi^2$ 版本、(14) 及在 $s$ 方向分部，
\[
 L_S\le S\sqrt{\int|\psi'|^2+C\epsilon}+o(S)+C\sqrt{1+\max_{k\le S}L_k}.
\]
先取运行最大值即得 $\max_{k\le S}L_k=O(S)$，代回并将 $\epsilon$ 预选充分小，得 $\limsup L_S/S<2$。但 (11) 直接给 $M(s)\ge2s-C$，矛盾。证毕。


**R2 复核。** 由 $r'=r-h$ 得 $b'=b+q^{-1}d_y h$，故 $\Omega_h=\omega-Ud_yh$，已按 D 席提醒更正最初稿的加号。R7-L (3) 的 $\nabla_A N$ 径向项应为 $+\omega_A N$，因它与 $\nabla_A L$ 的 $-\omega_A L$ 由度量相容性相消。这里用 (4) 的 $\partial_r\omega,\partial_r(\mu\theta)$ 符号不变。
