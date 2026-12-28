# R2-D　低正则零图的接触与横截高度

UTC 2026-12-27 13:33:44 接续 R2。原题与量词同 [R1-D](R1-D.md)。以下是对 [R1-L §4](R1-L.md) 和 [R1-D §8](R1-D.md) 的加强。仍只在物理侧使用真空。

## 1　正高度逼近不需要共同 Lipschitz 界

设有仿射图
\[
   g=2dr\,dv+H\,dv^2+q_{AB}(dy^A+b^Adv)(dy^B+b^Bdv),\qquad
   H_0=b_0=0,\quad\partial_v\mu_0=0,\quad\mu=\sqrt{\det q}.
\]
内区 $r>0$ 光滑真空，至底 $C^0\cap W^{1,2}$，仍记 $m=\log\mu$，
$U=q^{-1}q_r/2$，$\ell=m_r$，$\omega_A=q_{AB}b_r^B/2$。取正高度 $R_j(v,y)$，逐张在内紧柱上 Lipschitz，值有固定上余量，$R_j\to R_\infty\ge0$ 局部一致。对 $h=\lambda R_j$ 令
\[
  \Omega_h=\omega(h)-U(h)d_yh,\qquad
  Z_{j,\lambda}=\Omega_h+d_y\log R_j .
\]
假定 $R_j$ 的未来膨胀密度 $\Theta_{R_j}\ge0$，意义同 R1-L §4；实质只用其 (9)，即对任意内紧柱
\[
       \int_{I\times D}\!\int_0^1 |Z_{j,\lambda}|^2\,d\lambda\,dv\,dy
                                     \le C_{I,D}.                \tag{1}
\]
核实去掉共同斜率的影响时，R1-L §4 的第一步仅对每个固定的 $j$ 单独将 $\lambda$ 送至零，曲率密度在固定光滑测试上的一致界由其第二步的上下限分部得到，完全不花图的导数。由此取得 (1) 无需共同斜率。

**定理 1。** 上述条件下有
\[
            \sup_j\int_{I\times D}|d_y R_j|^2/R_j\,dy\,dv<\infty. \tag{2}
\]
若 $R_\infty(v,\cdot)$ 在所论连通角域内有严格正点，则除了一组零测的 $v$，其零集有 $\mathcal H^1=0$。这里无需 $R_\infty$ 在全部变量上 Lipschitz，只要求在固定的 $v$ 上于接触集附近有局部统一的幂次上界，即在紧接触集 $K$ 邻近有 $R_\infty(v,y)\le C_K\,\operatorname{dist}(y,K)^\alpha$，$\alpha>0$。该上界只用于一维 Hausdorff 结论，不用于 (2)。若 $R_\infty$ 对每根角标满足 $e^{Cv}R_\infty$ 非减且幂次上界在几乎每个 $v$ 成立，零集结论对每一内时刻成立。

### 1.1　径向加权能量一致小

由真空 Raychaudhuri，$\ell_r=-|U|_q^2$。因 $m$ 连续，凹函数的内差商界给
\[
    \delta|\ell(\delta,v,y)|=o(1),\qquad
    \int_0^\delta r|U(r,v,y)|_q^2\,dr=
                 m(\delta,v,y)-m(0,v,y)-\delta\ell(\delta,v,y)=o(1).
                                                               \tag{3}
\]
两个 $o(1)$ 都在每个内紧 $(v,y)$ 块上一致。具体第一式由 $\delta/2,\delta,2\delta$ 的割线斜率夹住，第二式从正内层起分部。这里尤其不必假定任一角标上未带权 $U$ 平方可积。

固定 $(v,y)$ 写 $R=R_j$。取 $0<\lambda_0<1$ 充分小，使 $\lambda_0 R$ 落在 (3) 的统一小邻域，则
\[
  \lambda_0^{-1}\int_0^{\lambda_0} |\lambda R U(\lambda R)|^2\,d\lambda
                          \le \int_0^{\lambda_0R}r|U(r)|^2dr\ll1 .
\]
故 $Z_{j,\lambda}-\omega(\lambda R)=(1-\lambda R U(\lambda R))d_y\log R$ 在该 $\lambda$ 区间的平方平均有下界 $c|d_y\log R|^2$。乘 $R$ 后用 $\int_0^1R|\omega(\lambda R)|^2d\lambda\le C E$，其中 $E=\int_0^{r_*}|\partial g|^2dr$，即得 (2)。另一个将反复使用的推论是
\[
           \int_b^\delta |\partial_r q|^2 dr
                           \le o_\delta(1)/b,\quad 0<b<\delta. \tag{4}
\]

### 1.2　非一致斜率下的半阶紧迹

由 (1)–(2) 的和与 Fatou，对几乎每个固定 $v$，可取一列 $j$ 使这两个积分不积 $v$ 时仍共同有界；用稍大盘留余量。还要求 $E(v,\cdot)\in L^1$。固定此 $v$，略去它。于是
\[
                  \int_D |d_y h|^2/h\le C
\]
对所有 $h=\lambda R_j$ 一致。下面证明整族 $q(h(y),y)$ 在稍小盘上于 $H^{1/2}$ 强预紧。

在径向厚度固定的窄柱 $s\ge0$ 上作提升 $q(s+h(y),y)$，令 $q_\delta$ 是在 $r<\delta$ 冻结到 $q(\delta,y)$ 的系数。可取 $\delta\downarrow0$ 使 $\delta\int_D|d_yq(\delta,y)|^2dy\to0$。则
\[
 \sup_h\|(q-q_\delta)(s+h(y),y)\|_{W^{1,2}_{s,y}}\longrightarrow0.
\]
的确，无链式因子的角导数用刚才的选层与体能量绝对连续性，$s$ 导数直接用体能量。唯一的链式项代价至多
\[
  \int_{h<\delta}|d_y h|^2\int_{h(y)}^\delta|\partial_rq(r,y)|^2\,dr\,dy
                         \le o_\delta(1)\int_D|d_yh|^2/h=o(1)
\]
由 (4)。以上对每个图的普通 Lipschitz 链式法则先在正内层进行。于是 $s=0$ 的迹误差一致小。固定 $\delta$ 后 $q_\delta(h(y),y)$ 的 $W^{1,2}_y$ 界只需 $d_y h$ 的 $L^2$ 界，紧性即得。逆分量与 $m$ 同理。

### 1.3　去掉法联络

由 R1-D (26)，
\[
 (\Omega_h)_A=\mathcal W_A(h)-\ell(h)h_A
             -\tfrac12 q_h^{BC}\partial_B(q_h)_{CA}+\partial_A m_h,
 \qquad \sup_r|\mathcal W|\in L^1_y .
\]
不再把第二项按斜率上界估计。其 $\lambda$ 积分的绝对值至多
\[
           C E(y)^{1/2}\, |d_y R_j|/\sqrt{R_j}.
\]
这是由固定的 $L^2$ 函数乘有界的 $L^2$ 族，故一致可积。用 [R1-D (27)–(28)](R1-D.md) 的 Frostman 检验向量场除以 $1+|\log\epsilon|$，此项仍一致趋零。余项用 §1.2 和原乘积差商估计。在卷积接触测度支撑上，令 $j$ 充分大使 $R_j\le C\epsilon^\alpha$，故对数散度配对下极限至少为 $\alpha$，矛盾。逐刻版同 R1-D 推论 8。证毕。
