# OP56-025 第五轮 H 席　光滑圆管的有限真空扰动

2026-12-27 UTC 05:49:10 领题，按 [R5-全局审视](R5-全局审视.md) 主攻至约 06:49，遵循 席位说明 末段。本轮首先把 [R4-L §§5–7](R4-L.md) 的解析构造改成光滑，并考察如何用于没有全局对称性的内部扰动。初值和弱延拓量词沿用原题，以下均为研究候选。

## 1　去掉渐近初值的解析性

### 1.1　命题

**命题 H56。** 在二维角盘上给定光滑资料
\[
   q_0>0,\quad P=P^{*q_0},\quad \operatorname{tr}P=1,\quad
   a>0,\ b,\ W_0,\quad \omega_*=\mathrm{const},
\]
满足
\[
 1-\operatorname{tr}P^2=2a^2,\qquad
                  \operatorname{div}_{q_0}P=2a\,d b.             \tag{1}
\]
若 \(P-I/2\) 一致充分小，则在较小角盘及统一的 \(0<t<t_0\) 上存在光滑三维 Lorentz 度量 \(h\) 与映射 \(\Phi=(\phi,\omega)\)，满足
\[
 \operatorname{Ric}(h)=\Phi^*\mathfrak h,\qquad
    \square_{h,\mathfrak h}\Phi=0,\qquad
 \mathfrak h=2d\phi^2+\tfrac12 e^{-4\phi}d\omega^2.                \tag{2}
\]
它到任意固定阶都与下面构造的 Gaussian 形式的近似解相合，特别
\[
 \begin{split}
 h&=-dt^2+q_{\rm app}+O(t^\infty),\qquad
 q_{\rm app}=t^{P^\top}(q_0+O(t^{1/2}))t^P,\\
 \phi&=a\log t+b+O(t^{1/2}),\qquad
 e^{-4\phi}D\omega=W_0+O(t^{1/2}),\\
        e^{-4\phi}(\omega-\omega_*)&=W_0/(4a)+O(t^{1/2}),
                      \qquad D=t\partial_t .                     \tag{3}
 \end{split}
\]
所有误差容许任意固定阶的 \(D,\partial_x\) 和光滑有限维参数微分。资料可在紧参数盒中光滑变化，结论包括共同正深度上的光滑参数依赖。若零参数时已有一个 Gaussian 规范的 (2) 解，满足 (3) 及下面 (5) 关于 \(K,V\) 的估计，则所得解在该参数可取为给定解本身。这里不要求最终 \(h\) 在非零参数时仍精确 Gaussian。

**方法。** [R4-L §7](R4-L.md) 已验证约化方程、极限约束与解析路线。下面不用弱双曲的 Gaussian 演化作 Cauchy 能量。只用它产生任意精度的渐近近似，再对一个有界标架中的相对波规范系统做正时间能量极限。这样增加的时空规范误差为任意高阶小量，足以保留有限初相见证。

### 1.2　先求全阶近似

以下 \(O_\infty(t^\lambda)\) 意指允许任意固定阶的 \(D,\partial_x\) 与参数导数后仍有该界；\(O(t^\infty)\) 指对所有 \(\lambda\) 成立。先缩小角盘并把资料光滑延拓到环面。只须在内盘满足动量约束，环面上可取 \(P-I/2\) 经截断和关于延拓 \(q_0\) 的自伴无迹投影，\(a\) 由 (1) 正根确定，偏离 \(I/2\) 的小量仍统一。之后会截断误差项，不假定任意局部全纯二次微分有全环面的全纯延拓。

沿用 R4-L (29) 的 Gaussian 变量。设 \(K=\tfrac12 q^{-1}Dq,\ T=\operatorname{tr}K,\ V=D\phi,\ W=e^{-4\phi}D\omega,\ Z=e^{-4\phi}(\omega-\omega_*)\)。以
\[
 G=t^{-P^\top}q\,t^{-P},\quad
 M=t^{-P^\top}qK\,t^{-P},\quad L=G^{-1}M,\quad
 U=(G,M,\phi-a\log t-b,V,W,Z)
\]
作变量，\(G,M\) 对称。形式演化可写
\[
 DU=\mathcal A(x,U)+\mathcal S(t,x,U,\partial U,\partial^2 U),    \tag{4}
\]
其中 \(\partial=\partial_x\)。\(\mathcal A\) 的六个块为
\[
  2M-P^\top G-GP,\quad
  (1-T)M+2MG^{-1}M-P^\top M-MP,\quad
  V-a,\quad(1-T)V,\quad(1-T)W,\quad W-4VZ .
\]
其余项是 R4-L (29) 的空间部分和 \(DV\) 中的 \(-e^{4\phi}W^2/2\)，用
\(d_x\omega=e^{4\phi}(d_x Z+4Z\,d_x\phi)\) 代入。对 \(U\) 在下述极限的固定小邻域、任意有界的有限阶角射流，\(\mathcal S\) 及其射流微分和任意固定个显式 \(D,\partial_x\)、参数导数均为 \(O(t^{3/4})\)。理由是 \(P=I/2\) 时每个空间项至少有 \(t\) 因子；一般情形每个矩阵幂或其逆只多损 \(t^{-\delta}\)，\(\delta=\sup|P-I/2|_{q_0}\)，矩阵幂的角及参数微分由指数的积分公式只另损有限对数幂。同一项中未微分前的矩阵幂总数固定，微分中分开的指数段长度总和不变。对射流作反复导数也可先把有界的 \(G^{\pm1}\) 与这些幂分开再求导。故 \(\delta\) 足够小时这条 \(3/4\) 界通用于每个固定阶，常数可变。

置
\[
 U_0=(q_0,q_0 P,0,a,W_0,W_0/(4a)),\qquad
        B=\partial_U\mathcal A(x,U_0).
\]
有 \(\mathcal A(x,U_0)=0\)。改用 \(G,L\) 检查 \(B\)，\(DL=(1-\operatorname{tr}L)L+[P,L]\) 是无空间项时的方程。故 \(\delta L\) 的自作用为
\(-\operatorname{tr}(\delta L)P+[P,\delta L]\)，在 \(\delta G\) 上的自作用为 \(\delta GP-P^\top\delta G\)。其余块三角，实谱上界为 \(\max(0,-4a)\)。在对称约束子空间的谱实部仍全小于 \(1/8\)。取
\[
          \mathcal I F(t)=\int_0^1 s^{-B} F(st)\,\frac{ds}{s}.
\]
则 \((D-B)\mathcal I F=F\)，并且 \(\mathcal I\) 保持 \(O_\infty(t^\lambda)\) 对一切 \(\lambda\ge1/2\)。这是因为 \(s^{-B}\) 在紧参数集上连同各固定导数均为 \(O(s^{-1/4})\)，可用包围共同谱且右界为 \(1/4\) 的复轮廓积分证明。此阶上的齐次解必为零。

从 \(u_0=0\) 开始，依次令
\[
 u_{j+1}=\mathcal I\big(\mathcal A(x,U_0+u_j)-Bu_j+
                            \mathcal S(t,J_x^2(U_0+u_j))\big).
\]
这里 \(J_x^2\) 包括所需角射流和显式 \(x\)。则
\(u_{j+1}-u_j=O_\infty(t^{(j+1)/2})\)，用射流处的 \(3/4\) 界及二次项归纳即可。各有限阶近似只需在某个充分小 \(t\) 区间有定义。用随 \(j\) 缩小的深度截断求和这些差，得 \(u_{\rm app}\) 在每阶均有此渐近展开。具体取截断 \(\chi(t/t_j)\)，近零为一，在 \(t>t_j\) 为零，\(t_j\) 取小使第 \(j\) 项在至 \(j\) 阶导数下除 \(t^{j/2}\) 后有界于 \(2^{-j}\)。于是任一固定余阶的尾和有相应界，代回 (4) 的残差为 \(O(t^\infty)\)。这个求和对参数也光滑。

由所得 \(U\) 定义 \(q_{\rm app}=t^{P^\top}G t^P,\ \phi_{\rm app}=a\log t+b+U_3,\ \omega_{\rm app}=\omega_*+e^{4\phi_{\rm app}}Z\)。用 (4) 前三、末行，按实际微分重算 \(K,V,W\) 的误差均为 \(O(t^\infty)\)，且
\[
         K=t^{-P}(P+O_\infty(t^{1/2}))t^P,\qquad
                   V=a+O_\infty(t^{1/2}).                        \tag{5}
\]
任一真正 Gaussian 解若具有上述阶别的渐近，减去 \(U_0\) 后也满足同一个积分方程；逐次比较知它与 \(U_{\rm app}\) 之差为 \(O(t^\infty)\)。若已有给定零参数解，直接将它与零参数近似的差加回整族的 \(h_{\rm app},\Phi_{\rm app}\)（在已知内域作，外侧以角截断延零）。余差仍为 \(O(t^\infty)\)，且在零参数时参考解逐点就是原解。

### 1.3　约束残差和相对波规范

对 \(h_{\rm app}=-dt^2+q_{\rm app}\) 及相应映射，(4) 已给空间 Ricci 和波映射方程任意阶残差。以下只在 (1) 成立的稍大角盘工作。取
\(H=(\operatorname{Ric}-\Phi^*\mathfrak h)_{tt}\)，
\(M_i^c=(\operatorname{Ric}-\Phi^*\mathfrak h)_{ti}\)，
\(\mathcal H=t^2H,\ \mathcal M_i=t M_i^c\)。
Gaussian 标量及动量约束在 (3)(5) 下给
\[
                  \mathcal H,\mathcal M=O_\infty(t^{1/4}).
\]
确切地，标量约束首项为 \(1-\operatorname{tr}P^2-2a^2\)。动量项中 \(\operatorname{div}_q K\) 有首项
\(\operatorname{div}_{q_0}P-\tfrac12\log t\, d\operatorname{tr}P^2\)，见 R4-L §7.1 的行列式计算，恰消 \(2a(da\log t+db)\)。其余空间项损失至多 \(t^{-C\delta}\) 和有限对数幂。缩小 \(\delta\) 即得。由 Bianchi 及波映射恒等式，
\[
 D\mathcal H=(2-2T)\mathcal H+2t^2\operatorname{div}_q\mathcal M
                              +O(t^\infty),\qquad
 D\mathcal M=(1-T)\mathcal M+\tfrac12 d\mathcal H+O(t^\infty).
\]
即使残差求一次导数，仍是 \(O(t^\infty)\)。\(1-T=O_\infty(t^{1/2})\)，\(t^2\operatorname{div}_q\) 的系数为 \(O_\infty(t^{3/4})\)。若两未知量先有 \(O_\infty(t^\lambda)\)，第一式从零积分先提升 \(\mathcal H\) 半阶，第二式随即把 \(\mathcal M\) 也提升半阶。因此 (2) 的全部残差为 \(O(t^\infty)\)。

对真解取
\[
 C^\mu=h^{\alpha\beta}(\Gamma[h]-\Gamma[h_{\rm app}])^\mu_{\alpha\beta},
 \qquad
 \operatorname{Ric}(h)_{\mu\nu}-\nabla_{(\mu} C_{\nu)}
                           =(\Phi^*\mathfrak h)_{\mu\nu}.          \tag{6}
\]
波映射方程保持不变。先在环面上求解 (6) 及波映射方程，只要求它们在内盘完全成立。做法为减去近似解的方程，在差方程中把已知的零阶残差乘以一个支于上述较大盘的固定截断，在所需较小盘取一。因此环面外区只解一个辅助双曲系统，均匀小源在全环面成立。

取 \(q_0\) 的光滑正交余标架 \(e_0\)（环面上用固定平凡化），令
\[
 \theta^0=dt/t,\quad \theta^a=t^{-1}(e_0 t^P)^a{}_A dx^A,
 \qquad E_0=D,\quad E_a=t(t^{-P}e_0^{-1})^A{}_a\partial_A
\]
为对偶标架。置 \(\phi_b=a\log t+b\)。未知量用
\[
 U=\Big(t^{-2}h(E_i,E_j),\ \phi-\phi_b,\
                 e^{-2\phi_b}(\omega-\omega_*)\Big),              \tag{7}
\]
本节以后的 \(U\) 与 (4) 不同。\(U_{\rm app}\) 第一块趋于 \(\operatorname{diag}(-1,1,1)\)，其余块趋零。各自的任意 \(D,\partial_x\) 及参数导数一致有界。下列检查保证系统无隐含的 \(t^{-c\delta}\) 零阶损失。

* \(E_a^A\) 及全部固定导数为 \(O(t^{1/2-2\delta})\)（可取任何略大的正 \(\delta\)）。\([D,E_a]=(I-e_0 P e_0^{-1})^b{}_a E_b\)，矩阵下标按列取；\([E_a,E_b]\) 的框架系数为 \(O_\infty(t^{1/2-4\delta})\)，由两个 \(E\) 分量和一个逆标架直接得出。\(E_i\log t,E_i\phi_b\) 及其固定阶导数有界。
* 在此标架中令 \(G_{ij}=t^{-2}h(E_i,E_j)\)。Koszul 式说明 \(h\) 的联络系数由 \(G^{\pm1}, EG,E_i\log t\) 及结构系数光滑构成，无额外 \(t\) 的负次幂。Ricci 的标架分量同理，增加一次标架微分。(6) 中参考联络同样受控，降指标的 \(C_i\) 中 \(t^2\) 与逆度量的 \(t^{-2}\) 抵消。最高阶项为 \(-G^{ij}E_i E_j G_{kl}/2\)，交换标架只产生一阶项。
* 写 \(\psi=e^{-2\phi_b}(\omega-\omega_*)\)，则 \(e^{-2\phi}E_i\omega=e^{-2(\phi-\phi_b)}(E_i\psi+2\psi E_i\phi_b)\)。波映射的两式分别乘 \(t^2,\ t^2 e^{-2\phi_b}\) 后，主算子均为 \(G^{ij}E_i E_j\)，余项为上述受控量及至多一阶未知量的光滑函数。例如 \(\omega\) 方程是 \(\square_h\omega-4h^{-1}(d\phi,d\omega)=0\)。没有以趋零的 \(q\) 成分作无补偿的除法。

### 1.4　全阶小源的双曲极限

记 \(u=U-U_{\rm app},\ v=D u,\ v_a=E_a u\)。上述检查使差系统化为对称双曲一阶问题。可直接用
\[
 \begin{split}
     D u&=v,\\
     -G^{00}D v-2G^{0a}E_a v-G^{ab}E_a v_b&=B_1(t,x,Z)Z+F_1,\\
     G^{ab}(D v_b-E_b v)&=G^{ab}[D,E_b]u,\qquad
                      Z=(u,v,v_1,v_2).
 \end{split}                                                     \tag{8}
\]
交换 \(E_a,D\) 的误差并入 \(B_1 Z\)。在 \(Z\) 一致小的固定邻域内，主时间矩阵 \(\operatorname{diag}(I,-G^{00}I,G^{ab}\otimes I)\) 一致正定；显式 \(D,\partial_x\)、参数微分和任意固定阶未知量微分的系数全有界；\(F_1=O(t^\infty)\) 是截断后的近似残差。\(v_b-E_bu\) 满足齐次常微分，正深度取零初值时恒为零。

用 \(\log t\) 作时间，从 \(t=\sigma>0\) 取 \(Z=0\) 向大 \(t\) 解。在任意 \(m_0\ge4\) 阶、\(\|Z\|_{H^{m_0}}\le c\) 的区间内有对所有 \(m\ge m_0\) 的能量估计
\[
      D \mathcal E_m\le C_m\mathcal E_m+C_{m,N} t^N,\qquad
     \mathcal E_m\asymp \|Z\|_{H^m(\mathbb T^2)} .                 \tag{9}
\]
\(\mathcal E_m\) 取各坐标角微分的对称能量平方和之根。具体用 \(\partial_x^\alpha\) 对方程求导，空间主部按 \(E_a^A\partial_A\) 作普通分部。乘积估计把高阶系数微分与至多一个 \(\partial_x Z\) 的 \(L^\infty\) 界配对，反向用 \(\partial_x\) 系数的 \(L^\infty\) 界配高阶 \(Z\)。时间矩阵导数用 \(D Z\) 的 \(L^\infty\) 界和显式导数界，交换子中 \(D Z\) 的 \(H^{m-1}\) 界由 (8) 先求出。所有常数可依赖于固定阶，不依赖 \(\sigma\)。故取 \(N>C_m\) 后，积分给 \(\mathcal E_m\le C'_{m,N}t^N\)。先用 \(m_0\) 的估计统一选小 \(t_0\)，由局部存在延拓到 \(t_0\)，再逐阶得到全体 \(O(t^\infty)\) 估计，不必随 \(m\) 改变 \(t_0\)。

比较两起层 \(0<\sigma'<\sigma\)。在 \(t=\sigma\) 的初差对任意 \(N\) 为 \(O(\sigma^N)\)，差能量用已知的高一阶界得从 \(\sigma\) 至 \(t\) 的放大至多 \((t/\sigma)^{C_m'}\)。故在每个正深度闭带的所有阶收敛。对参数求导时，最高参数阶满足同类线性化系统，其源由低参数阶的 \(O(t^\infty)\) 及较高角阶组成，逐阶用 (9) 即得相同结论。\(D\) 导数由 (8) 归纳。极限为 (6) 的内盘解且余项全阶小。当参考解在零参数已精确，取误差截断支于其精确区；此时零参数 \(F_1\) 在全环面恒零，故解正是给定背景。

最后在内盘使用 (2) 的波映射方程及 (6) 的 Bianchi 恒等式，得
\(\square_h C_\nu+\operatorname{Ric}(h)_{\nu\mu}C^\mu=0\)
（曲率号随约定）。\(C_i\) 在标架中及所有一阶标架导数均 \(O(t^\infty)\)。乘 \(t^2\) 化到标架后，此向量丛线性波方程有与 (8) 相同的主部及有界低阶系数；Ricci 一项只用已求得解的二阶界。在小内盘随 \(t\) 向内收缩的区域作能量，取半径 \(r_0-Ct^\lambda\)，其中 \(0<\lambda<1/2-2\delta\)，使边界速度超过所有 \(\log t\) 时间的坐标特征速度。由齐次版 (9) 从任意小正层积分，初能量衰减快于固定负幂，故 \(C=0\) 于固定较小盘。得到 (2) 并证明 H56。

## 2　从远端补齐所有局部 KID

这是独立于圆管的初值结论。允许初始面紧片外也发生趋零的 AF 改变，原题拓扑恰允许。不能把本节用于同时要求外部精确固定或守住 ADM 荷的版本。

**命题 H57。** 在标准 \(X\) 任一数据 \(d=(h,K)\) 上，取紧三维子域 \(B\) 有光滑边界，\(\Sigma\setminus B\) 连通。更一般允许每个补分量至少含一个 AF 端。对 \(B\) 固定小邻域内的光滑真空约束数据 \(d'\)，只要与 \(d\) 充分接近，就可在同一 \(\Sigma\) 上改成全局完整真空约束数据，精确保有 \(B\) 内的 \(d'\)，且落入 \(d\) 在 \(X\) 的任意给定邻域。这里的充分接近只需给定稍大紧片上的有限个足够高阶范数，阶数随目标邻域而定。若 \(d'\) 为过 \(d\) 的光滑有限参数族，可取全局族在所需有限阶意义下光滑。对光滑 \(d'\to d\) 可令全局数据在 \(X\) 收敛。**不要求过渡区没有 KID，也不要求 \(d'\) 保留任何对称性。**

### 2.1　两个已用局部和全局逆

记约束映射为 \(\mathcal C\)，\(P=D\mathcal C|_d\)，\(P^*\) 与配对均用固定背景密度及固定纤维识别。KID 指 \(P^*(N,Y)=0\) 的解。与 [R2-B §§14–15](R2-B.md) 相同，取 \(\sigma<\beta<1\)，\(p>3\)，约束指标空间为
\(\mathcal Y=L^p_{-2-\beta}\)，数据修正空间用
\(W^{2,p}_{-\beta}\times W^{1,p}_{-1-\beta}\)。
该稿 §14 的增广椭圆逆给有界线性右逆 \(\mathcal R:\mathcal Y\to W^{2,p}_{-\beta}\times W^{1,p}_{-1-\beta}\)，即 \(P\mathcal R=I\)。光滑紧支源的像光滑，具有逐阶快于原权的界。这里需要的是全局线性右逆，其值没有局部支撑要求。使用该稿时可以固定标量、共形向量椭圆系统和有限维增广空间在核的闭补上的逆。

第二个输入为 [Chruściel–Delay 定理 5.9 与推论 5.11](https://arxiv.org/pdf/gr-qc/0301073#page=25)。只用在固定光滑紧带 \(T\) 上。固定正内边界定义函数 \(x\) 及 \(s>0\)，在紧带内拼接两组近于 \(d\) 的数据，设其残差零于边界的固定邻域。可用指数权伴随像作小修正，延零光滑，修正后
\[
                \mathcal C(d_{\rm new})\big|_T
                              \ \in\ e^{-2s/x}\mathcal K ,
                \qquad \mathcal K=\ker(P^*|_T).                   \tag{10}
\]
等价地，残差乘 \(e^{2s/x}\) 后在固定 KID 余核补上的投影为零。该定理的边界小量 (5.10) 由光滑紧带立即满足，(5.11) 取负的原残差为源。正则性用其推论 5.11。只需对充分高有限阶使用其证明中可逆的加权伴随限制及 Banach 隐函数定理，因而修正和剩余的有限维矩对光滑种子参数可微，原点修正为零。若约束采用不同密度规范，(10) 也可用文中原规范作全程的 \(\mathcal C\)；以下只要求对背景 \(\mathcal K\) 取矩在残差空间上可逆。该点是 \(e^{-2s/x}\) 正权 Gram 矩阵的正定性。KID 在光滑紧带边界上有界，由一阶 Killing 延拓沿法向短段得到。

### 2.2　增广外侧的有限个矩方向

取 \(T\) 为从 \(B\) 边到各 AF 端充分大坐标球的紧带，必要时略扩大 \(B\) 使目标内片有留白。每个带分支都有一个外端球。取光滑函数 \(\chi,\rho\) 从内向外，\(\chi=0\) 在 \(B\) 和附近，\(\chi=1\) 在每个外球的宽双侧领内及以外，\(\rho\) 在此宽领的稍外段才从零升起，并在外球的窄双侧领及以外取一。因而每个端都有一片在球内的开环，其中 \(\chi=1,\rho=0\)，且这个开环可在 \(\chi=1\) 的开区中接到无穷远。

对 \(W\in\mathcal K\)，记
\[
       \Lambda_W(G)=\int_T\langle W,P(\chi G)\rangle\,d\mu .
\]
它是数据修正空间上的有界泛函。对任意光滑紧支数据对 \(G\) 作
\[
       Y(G)=G-\mathcal R(\rho P G),\qquad P Y(G)=(1-\rho)P G.     \tag{11}
\]
故 \(P Y(G)\) 支于全部外球以内且离外球有固定余量。关键断言是
\[
            \{\,W\mapsto\Lambda_W(Y(G)):G\in C^\infty_c\,\}
                                =\mathcal K^* .                   \tag{12}
\]
证明只须消去对偶。若 \(W\) 消去所有这些方向，则令 \(Z=\mathcal R^*\Lambda_W\in\mathcal Y^*=L^{p'}_{\beta-1}\)（以通常 \(d\mu\) 配对）。有分布等式
\[
                 \chi P^*(\mathbf1_T W)=P^*(\rho Z)              \tag{13}
\]
于整片 \(\Sigma\)。这是因为 \(\Lambda_W(G)=\langle Z,\rho P G\rangle\) 对全部紧支 \(G\) 成立。于是 \(\mathbf1_T W-\rho Z\) 在 \(\chi=1\) 的外端开区是分布 KID，**包含跨外球的接缝**。超定椭圆正则性使之光滑；端上为 \(-Z\)，负权使它逐阶衰减。由 R2-B §14 的从无穷远反积分，衰减 KID 在该端为零。具体地，缩放内估计给 \(X=O(r^{-\nu}),\,F=O(r^{-1-\nu}),\ \nu=1-\beta>0\)，\(X\) 为时空 Killing 场限制，\(F=\nabla X\)。沿径向从无穷远积分 \(\nabla F=\mathrm{Rm}*X\)，背景空间方向联络 \(O(r^{-1-\sigma})\)，时空曲率 \(O(r^{-2-\sigma})\)，得到上述加权上界中的 \(F\) 项小于 \(C R^{-\sigma}\) 乘总上界；再积分 \(\nabla X=F\) 对 \(X\) 同样。故大端消失，沿路径输运得在该外端开区全为零。于 \(\chi=1,\rho=0\) 的球内开环就有 \(W=0\)。每个带分支都可这样做，得到 \(W=0\)，证 (12)。

### 2.3　先造外端族再拼接

选有限个 \(Y_i=Y(G_i)\) 使 (12) 的矩方阵可逆。先在全 \(\Sigma\) 上求
\[
     d_\theta=d+\sum_i\theta_iY_i+O(|\theta|^2),\qquad
                 \mathcal C(d_\theta)=\sum_i\theta_i P Y_i .      \tag{14}
\]
用 §2.1 的全局增广椭圆逆作隐函数修正即可，目标残差的一阶项特意如此选，故修正无一阶项。各 \(Y_i\) 及目标光滑，端上目标恒零，按 R2-B 的端上缩放正则性有光滑族及全部所需快权界。于是 (14) 在外球附近及外侧确为真空。

以角或一般空间截断 \(\lambda\) 支于 \(d'\) 的给定定义域内，在 \(B\) 邻域为一，且与 \(\chi\) 支集分离。在 \(T\) 内外先取
\[
             d+\lambda(d'-d)+\chi(d_\theta-d).
\]
残差在两端边界附近严格为零。按 (10) 在 \(T\) 内修正成投影解，最后只剩对 \(W\in\mathcal K\) 的有限个矩。它们在 \(d'=d,\theta=0\) 处的 \(\theta_i\) 导数恰为 \(\Lambda_W(Y_i)\)。因为紧带修正的导数延零衰减，分部与 \(W\) 配对为零。故有限维隐函数定理令矩同时消失，得到全局真空解。

对一般趋近的 \(d'\) 也可把带上背景种子及原残差作为高有限阶的 Banach 参数，前者只在固定 \(T\) 上输入，后者支于固定内紧区。投影解对这两项和 \(\theta\) 连续，对 \(\theta\) 的偏导亦连续，故选出的矩修正趋零。局部高阶逆选到满足目标有限个半范数的阶即可，全局端保持快权。正定和完备由相对于 \(d\) 的一致小量，取逐级邻域给全阶趋近。证毕。

**适用面。** 光滑实心环面 \(S^1\times\bar D^2\) 嵌在连通非紧三流形中时补连通，因为边界连通且每个补分量都必须遇到某个边界领。故此情形无需额外拓扑假设。与紧支形变不同，(14) 允许所有物理端的荷随参数变化。本节并未给这些外部变化的小支撑或指定多极矩。

## 3　零参数的光滑辨认及有限扰动

### 3.1　奇异约化坐标的正规化

**引理 H58。** 给定光滑到边的 R4-L (17) 圆管，
\[
      g=2\,dv(dr-\psi\,dv)+\gamma(dx-\beta\,dv)^2,\quad
      v\bmod\tau,\quad\partial_v g=0,\qquad
 \psi(0)=0,\quad\psi_r(0)=-\kappa<0,\quad\beta(0)=0.              \tag{15}
\]
\(x\) 在二维角盘。其内侧有圆约化 (2) 的 Gaussian 坐标，满足 H56 的精确零参数条件，且
\[
 q_0=2\kappa\gamma_0,\qquad
  P=I/2,\quad a=1/2,\quad b=\tfrac12\log(2\kappa).
\]
扭转常数和 \(W_0\) 如 R4-L §7.3，无需解析。

**证明。** 取 \(e^{2\phi}=L=g_{vv}=2\kappa r+O(r^2)\)，三维度量
\(h_{ij}=L g_{ij}-g_{vi}g_{vj}\) 及圆联络 \(A_i=g_{vi}/L\)。\(h_{rr}=-1,\ h_{rA}=O(r),\
 h_{AB}=2\kappa r\gamma_{0,AB}+O(r^2)\)，这些余项除相应幂后都光滑。逆度量的 \(rr,rA,AB\) 块分别为 \(-1+O(r),O(1),O(r^{-1})\)，同样有光滑因子。找 \(t=r+r u\) 使 \(|dt|^2_h=-1\)。代入 \(t_A=r u_A\)，对 \(t_r\) 取正根，由普通隐函数定理得
\[
                    D_r u+u=r F(r,x,d_xu),\qquad D_r=r\partial_r,
                                                                    \tag{16}
\]
\(F\) 在零处附近光滑。由 \(r^j\) 系数递推，或 §1.2 的积分迭代，得 \(u_{\rm app}=O(r)\) 光滑到零且残差 \(O(r^\infty)\)。形式角导数 \(p=d_xu\) 满足运输方程
\[
       D_r p_i+p_i=r F_{x_i}(r,x,p)
                           +r F_{p_j}(r,x,p)\partial_j p_i .
\]
它有标量对称主部；减去 \(d_xu_{\rm app}\) 后按 (9) 有一致的全阶小量解。可先从 \(\sigma>0\) 用 \(u_{\rm app}(\sigma)\) 作为 Hamilton–Jacobi 初值，梯度初始为 \(d_xu_{\rm app}(\sigma)\)；梯度的有界性保证特征微分在短时间一致正则，因为速度的普通 \(r\) 时间空间导数有界。因此 \(p\) 为实际梯度。也可先解上式，以 \(\partial_i p_j-\partial_j p_i\) 满足齐次输运且初值为零，后由 (16) 解标量。各阶余项对 \(D_r\) 全阶小，故换成 \(\partial_r\) 后也全阶小。所得 \(t\) 光滑，\(t=r+O(r^2)\)。沿 \(-\nabla^h t\) 输运角标，\(r\) 分量 \(1+O(r)\)，角分量光滑有界，因为 \(t_A=O(r^2)\)。于是 \(h=-dt^2+q\)，\(q=tq_0+O(t^2)\)。

就圆坐标而言，\(A\) 只需先去掉 \(dr/(2\kappa r)\) 这一常系数极点，再以光滑圆平移令 \(A_t=0\)。对 \(r>0\) 这些都是合法的全周期变量。真空给扭转势 \(d\omega=\pm e^{4\phi}*_h dA\)，符号随取向一致选择。在此坐标 \(A_x\) 光滑，故 \(\partial_t\omega=t\cdot C^\infty,\ d_x\omega=t^2\cdot C^\infty\)。端值为常数 \(\omega_*\)，\(W=e^{-4\phi}D\omega\) 光滑且 \(Z(0)=W(0)/2\)。\(K=I/2+O(t),\ V=1/2+O(t)\)。这些正是 (3)(5)，证明完毕。

### 3.2　固定圆管的光滑有限扰动

**命题 H59。** 若某标准 AF 发展内有 (15) 的一片整圈管，且足够晚一张正 \(t\) 层的稍大实心环面是可作 Cauchy 片的紧内片（沿 R4-L §5.4 的晚片假设），则原 \(X\) 任意邻域中有真实光滑 AF 真空数据，使其中一个小角盘的整圈终端满足 R4-L (32) 的非平坦 I 型 Kasner 缩放。无需解析性，过渡带允许任意额外 KID。并且对任一预给的潮汐原函数平方上界、任一预给的小正体积损失，在这些数据附近存在原 \(X\) 中的非空开集，仍在相应初相小盒的其余部分给同一有限深度破坏见证，开放扰动不限制对称性。有限闭试验见下面量词。

**证明。** 在小角盘上取 \(q_0\) 的光滑等温坐标，使 \(Q\) 为一项不消失的常系数实全纯二次微分的实部。它对 \(q_0\) 无迹、无散。取
\[
 P_\epsilon=I/2+\epsilon q_0^{-1} Q,\qquad
              a_\epsilon=\sqrt{\tfrac14-\tfrac12\epsilon^2 |Q|_{q_0}^2},
\]
保持 \(q_0,b,W_0\) 不变，由 (1) 可用 H56。这里 \(b\) 为常数是 H58 给出的。同 (2) 取圆联络
\(dA=\pm e^{-4\phi}*_h d\omega,\ A_t=0\)。
因为 \(H^2\) 的局部上同调平凡，也可直接按 \(t\) 积分。空间二形式的端值为 \(\pm W_0\,dA_{q_0}\)，由 \(\sqrt{\det q_{\rm app}}=t(\sqrt{\det q_0}+O_\infty(t^{1/2}))\) 与 \(W\) 的定义。取 \(A_x(0)\) 为原来的端值，旋度匹配。\(t\)-角分量为
\(O_\infty(t^{-C\delta}(1+|\log t|)^m)\)（若统一容许各阶对数，可再略加 \(\delta\) 损失），由 \(d_x\omega=e^{4\phi}(d_xZ+4Z d_x\phi)\) 得出。故 \(A_x-A_x(0)=O_\infty(t^{1-C'\delta})\)。波映射方程保证二形式闭合。于是
\[
                   g_\epsilon=e^{-2\phi}h+e^{2\phi}(d\theta+A)^2
                                                                    \tag{17}
\]
为真空，零参数恰为原管。所有初值在固定 \(t=t_*>0\) 逐阶趋于原初值。

取留白够大的内闭盘。由 \(h\) 的 Gaussian 全阶小量形式，因果投影用 \(t\) 参数有 \(|dx/dt|\le C t^{-1/2-C\delta}\)，小 \(t_*\) 时总行程在留白内。于 \(t_*\) 层用 H57 固定 (17) 的内实心环面数据，改其外围直至 AF 端。此时须在含该环面的原 AF 晚 Cauchy 面上用 H57；若由原片作紧变形取得，晚面端仍为原端。**外端的小量并不紧支。** 将数据带回原片时取覆盖两片不同处的较大紧因果夹层，仅在这里作有限时间正反向演化；在两面原来相同的外部直接取新面数据。可用相同空间标记，先在紧变形外的重叠区固定变形函数为零，再以局部波规识别紧夹层。原片在新解中的像仍类空，在外面恰与新晚面重合，故是同一发展的 Cauchy 面。后一结论也可用原 Cauchy 时间对紧变形过渡，外面不改切片，参照 R2-B §15、R3-L §5.1 中的切片方法。连续依赖只用紧夹层，端上直接有 H57 的快权小量。由此落入原 \(X\) 的任意指定邻域。这个推论不要求新初值在远端完全等于旧初值。

内侧小管属于上述新初值的发展，由投影角行程及 Cauchy 唯一性。取 \(p_i\) 为 \(P_\epsilon\) 的两个特征值，固定非零充分小 \(\epsilon\)。在每个内紧盘 \(a<1/2\) 有严格余量。以 \(\ell=e^{-b}t^{1-a}\) 作尺度，用中心 \(q_0\) 正交主轴及水平圆向取坐标重标，三空间宽度为 \(t^{1-p_i}\) 和 \(e^{-2b}t^{1-2a}\)。由 H56 在每个紧正时间比盒有任意给定有限阶的 Kasner 极限，指数为
\[
                   \Big(\frac{p_1-a}{1-a},\ 
                        \frac{p_2-a}{1-a},\ \frac{a}{1-a}\Big).   \tag{18}
\]
具体地，在重标变量中角改动乘主轴比的损失至多 \(O(t^{1/2-C\delta})\) 再乘有限个对数；\(A\) 的水平差多乘 \(t^{1-p_{\max}-(1-2a)}\)；(3) 的 \(O(t^\infty)\) 经过有限阶重标仍全阶小。用 (1) 验算指数和及平方和均为一，三个电 Weyl 特征值 \(p_i'(1-p_i')\) 两两不等，磁部为零，故 I 型。曲率二次标量趋无穷，不能在光滑发展中直接穿过该端。若采用 [R4-C §11](R4-C.md) 的连续图判据，则指定小盘的终端甚至无趋于连续真边界的点列。这个最后引用不参与下一步有限试验。

## 4　非对称初值的多项式宽度见证

仅说由连续依赖得到某个开放集，会留下其半径在零参数附近可能比任意幂次小的疑问。此处证明可取幂次宽度。时间与矩的统一估计利用 \(b\) 为常数和 \(a-1/2=O(\epsilon^2)\)。特别不需要让 \(t^{1-2a}\) 在 \(\epsilon\to0\) 的联合极限趋零。

### 4.1　定量说法

**命题 H60。** 取 H59 中正层 \(t=t_*\)，内盘余量固定，在该层用空间余切的坐标
\((x,\theta,p_A,m)\) 编号单位类时初相，时向取 \(t\) 下降，\(m=p_\theta\)。在一个有余量的固定紧初相盒中，先取 \(|m|\ge m_0>0\)，其余余切量有界。可取有限的整数 \(k,M\) 及 \(c,\epsilon_0>0\)，使对每个 \(0<|\epsilon|<\epsilon_0\)，下列结论成立。

* 正层上任何光滑真空约束数据，只要在稍大整圈内带上的 \(C^k\) 误差相对于 (17) 的诱导数据至多 \(c|\epsilon|^M\)，不要求任何 Killing 场，其光滑发展均有一个有限观察区。上述初相对应的全部类时测地线到达这个区。
* 令 \(\mathcal T\) 在平行正交标架中读类时潮汐矩阵，\(s\) 为固有时。每条线上有一个短段 \(I\)，使**每个** \(\mathcal T\) 的原函数 \(\mathscr A\) 都满足
\[
                     \int_I|\mathscr A|^2\,ds
                               \ge c_1 |\epsilon|^{-6}.          \tag{19}
\]
\(I\) 落在相对波规的 \(t\in[t_w,2t_w]\) 中，\(t_w=|\epsilon|^8\)。结论只用这片正深度，未预言非对称解在此后是否继续到相同端面。

对任意小的预定损失份额，可以先在原初相盒中去掉 \(|m|<m_0\) 的薄片，其体积份额可按要求小，再取上述常数。若初相以另一较早光滑片标记，只要原有有限段到 \(t_*\) 的映射在内相盒有余量，就可先在其像中去掉 \(|m|<2m_0\) 再用稳定性。故 (19) 对整盒的余下部分统一破坏一切固定上界的潮汐原函数测试。所有常数可依赖于固定盒和 \(m_0\)。

### 4.2　共同几何尺度和误差

写 \(e_i(x)\) 为 \(q_0^{-1}Q\) 的两个光滑 \(q_0\) 单位特征方向，可缩角盘定号。记 \(p_i=1/2+\epsilon\lambda_i\)，\(\lambda_1=-\lambda_2\) 远离零，\(\lambda_i\) 及任意固定阶导数有界。在中心 \((r,z,\theta_0)\) 处取 \(\ell_r=e^{-b}r^{1-a(z)}\) 和局部坐标
\[
 t=r y,\quad x=z+\sum_i r^{1-p_i(z)}e_i(z)\xi_i,\quad
 \theta=\theta_0-A_x(0,z)(x-z)+e^{-2b}r^{1-2a(z)}\vartheta .
                                                                    \tag{20}
\]
\(A_x(0,z)\) 表示圆联络在端面角槽上的一形式。即使 \(a\to1/2\)，圆尺度仍有统一上界，故 \((\xi,\vartheta)\) 的固定小盒可取在同一局部提升中。\(y\) 限于 \(1/2\le y\le2\)。由 (3) 和 H59 联络估计，任一固定 \(j\) 上有
\[
 \left\|\ell_r^{-2}g_\epsilon-
        \Big(-y^{-2a}dy^2+\sum_i y^{2(p_i-a)}d\xi_i^2+
                                        y^{2a}d\vartheta^2\Big)\right\|_{C^j}
                        \le C_j r^{1/4}.                          \tag{21}
\]
右边模型指数取中心值。为明确联合极限，这里每个求导落到变动的中心外参数或主轴时至少有 \(r^{1/2-C\delta}\) 的角位移，抵消有限对数幂和主轴比 \(r^{-2\delta}\)。直接把 \(t^P\) 用两副光滑主轴分解，任意阶导数只是主轴的导数和 \(t^{p_i}\) 乘对数多项式，不随阶数再损一次主轴比。联络角差在 \(d\theta+A\) 中另乘 \(r^{1-p_i-(1-2a)}\)，也有正幂余量。框架时间误差是 \(O(t^\infty)\)。尤其 (21) 对 \(\epsilon=0\) 的模型就是平坦 Milne 形式；在 \(t\asymp t_w\) 时右端 \(O(\epsilon^2)\)。

### 4.3　用固定短时真空能量拼出幂次时间

以下记录定量连续依赖的用法。以 \(g_\epsilon\) 为波映射参考，任一满足约束的邻近数据在 \(t_*\) 给定相同初始 lapse 与 shift，余分量及法向导数由初值和波规确定。每张 (20) 的定尺度盒中参考度量、逆和固定任意阶导数一致有界，\(dy\) 一致类时。将实际度量和参考一同除 \(\ell_r^2\) 不改变真空和相对波规。故对某个 \(n\ge8\)，若初差的局部 \(H^n\times H^{n-1}\) 在稍大空间盒小于统一常数，则可在固定 \(y\) 时间 \(h_0>0\) 内向前解，稍小空间盒上的同阶差至多乘固定 \(C_0\)；且有至三阶时空差的 \(C^0\) 界。这里是标准局部拟线性波能量，也可对两解作差，在参考背景上写成
\[
    G^{\alpha\beta}\partial_{\alpha\beta}U
                         =B_1(G,\partial G) \partial U+B_0(G,\partial G)U
\]
（系数还含参考度量至二阶），用空间微分至 \(n-1\) 的波能量，控制高阶系数时用已知参考的高阶界与实际小量的 Sobolev 乘法，Gronwall 取小时间闭合。初始波规与约束保证波规量和法导数的零初值，故所得为真空。只用定尺度紧盒，数据外填仅在有限传播余量外使用。

说明逐层迭代不会因盒数增加而损失更高次增长。在共同深度 \(r\) 上，中心相距至多固定倍盒宽时，(20) 的变换及逆在共同内片各阶一致有界。对角矩阵，其非对角主轴差 \(O(r^{1/2-\delta})\) 吸收 \(r^{-2\delta}\)，相近指数的比值至多 \(e^{C r^{1/2-\delta}|\log r|}\)。圆坐标混合项和 \(\ell_r\) 之比同 (21)。当两深度之比在 \([1/2,2]\) 也同样。故下一层每个定半径盒只需固定数目的前层小盒控制，变换 \(H^n\) 范数至多乘固定常数。局部唯一性使各共同解在交集一致。空间盘的外边每层留 \(C r^{1/2-C\delta}\) 的角行程，和可求，取 \(t_*\) 小于预定常数即可；圆方向用全圈，无侧壁。由几何级数的时间层 \(r_j=t_*(1-h_0)^j\) 得
\[
 \sup_{\text{第 }j\text{ 层盒}}\|\ell_{r_j}^{-2}(\widetilde g-g_\epsilon)\|
                        \le C_2 e_* (t_*/r_j)^{C_3}              \tag{22}
\]
只要右侧保持小。此处为 (20) 坐标下上述 Sobolev 和时空 \(C^3\) 界，\(e_*\) 是固定初片带上的 \(C^k\) 数据误差，\(k\) 取大于所用局部阶数。层数只与 \(|\log r_j|\) 同阶。这个拼接也可看成从初片向内取收缩的依赖域：速度在 (20) 内一致有界，分层留白保证过去因果线不从侧面进入，故相应片属于实际数据的 Cauchy 发展。这里“过去”按 \(t\) 递减为未来。没有把全部发展假定在同一长期坐标内。

恢复任意固定至三阶的原 \(t,x,\theta\) 坐标及逆度量，只再损固定次幂。因此可选 \(M\) 足够大使 (22) 在 \(t\ge t_w/2\) 全程闭合，并使两种坐标中的所需误差均 \(\le C|\epsilon|^3\)，甚至 \(\le C|\epsilon|^J\) 对任一事先固定的 \(J\)。后面只对有限个原坐标的 Hamiltonian 系数再付有限幂。可在开始即将 \(M\) 选到覆盖这些幂。

### 4.4　无需非对称测地流的长期导数界

用 \(t\) 作参数，空间余切为 \(p,m\)。对参考解，忽略定向总号和可任取高幂小量的三维 shift/lapse，单位类时 Hamiltonian 为
\[
   \mathcal H=\Big(e^{-2\phi}+m^2e^{-4\phi}
               +q_{\rm app}^{-1}[p-mA,p-mA]\Big)^{1/2}.            \tag{23}
\]
精确式中 \(q\) 为 \(h\) 的空间块，三维 lapse 乘根号，加上带定向号的 shift 与 \(p-mA\) 配对。故略项及其空间导数为 \(O(t^j)(1+|m|+|p|)\) 对任意固定 \(j\)，与 \(\theta\) 无关。\(t\ge t_w/2\) 时实际 Hamiltonian 的一阶空间及余切导数相对于精确参考的误差可统一取为 \(\le|\epsilon|^2(1+|p|+|m|)\)。这是 (22) 后的选择，对一般类空切片 Hamiltonian 先写为 lapse 乘 \(\sqrt{1+\text{空间余切模平方}}\) 加 shift 配对，系数和逆均只呈固定幂次，根号至少一且以至多固定负幂因子控制 \(1+|p|+|m|\)。

特别
\[
 \begin{split}
 |dm/dt|&\le |\epsilon|^2(1+|m|+|p|),\\
 |dp/dt|&\le C\big[t^{-1/2-C\delta}(1+|\log t|)^C
                       +\epsilon^2 t^{-1}|\log t|\big](1+|m|+|p|).
 \end{split}                                                        \tag{24}
\]
第二式对 (23) 根号内的三组分量分别求导向量的模。对中间项用 \(d_x a=O(\epsilon^2)\)、\(b\) 常数和 \(d_x(\phi-a\log t-b)=O(t^{1/2})\)，并用 \(a\le1/2\)。不能在该项用 \(t^{-1-C\delta}\) 的粗界。对最后一项可直接微分 \(G^{-1/2} t^{-P^\top}(p-mA)\)。从 \(t_*\) 到 \(t_w/2\)，第二行系数积分一致有限，其中新增项为 \(O(\epsilon^2|\log\epsilon|^2)\)。Gronwall 首先给两种余切一致有界，第一行再给 \(|m|\ge m_0/2\)。所有线保持在内盘的结论只用 §4.3 的速度界，不涉及它们是否绕圆无穷多次。

在 \(t\in[t_w,2t_w]\) 的局部重标盒，以 \(E\) 记单位类时速度相对物理切片法向的 Lorentz 因子。参考度量给
\[
 E^2=1+m^2 e^{-2\phi}
               +e^{2\phi}q^{-1}[p-mA,p-mA].
\]
由 (22)(24) 及 \(t^{O(\epsilon)}=1+o(1)\) 于此带内，实际 \(E\asymp |m| t^{-a}\)，空间单位方向趋于中心圆轴之一，横向分量至多 \(C t^{1/2-C\delta}\)。\(1/E^2=O(t^{1-C\delta})\)。因此
\[
       E/\ell\asymp t_w^{-1},\qquad |ds/dt|\asymp 1               \tag{25}
\]
在给定盒一致，第二式用 \(ds/dt\) 的绝对值等于 lapse 除以 \(E\)，lapse 与 \(e^{-\phi}\) 相当。所有这些判断均在实际轨道位置作，未比较实际和参考的长时轨道相位。

### 4.5　取得有限见证

(21) 的 Kasner 模型在 \(\epsilon=0\) 平坦，故重标标架中的曲率及其协变一阶导数均 \(O(|\epsilon|)\)。在 (18) 记第一、二指数为 \(p'_1,p'_2\)，则
\[
 |p'_1(1-p'_1)-p'_2(1-p'_2)|
                    = |p'_1-p'_2|\,|a/(1-a)|\ge c|\epsilon| .
\]
固有时标量的固定因子一致远离零。因磁部为零，沿圆轴方向的零潮汐正有此阶的非零屏幕分量，两个轴向皆同。由 (21)(22) 的联合误差 \(O(\epsilon^2)\) 及 §4.4 的速度方向，实际类时矩阵在平行正交标架满足
\[
       |\mathcal T|\ge c |\epsilon| E^2/\ell^2,\qquad
       |\mathcal T'|\le C|\epsilon| E^3/\ell^3 .                 \tag{26}
\]
上界用 \(U\wedge e_i\) 对法向背景标架的欧氏模至多 \(CE\)，因为对应 Lorentz boost 仅有一个伸长奇异值。下界在速度方向的正交屏幕中取一对横向分量即可。

取带中点附近普通固有时长 \(c_0 t_w\)，由 (25) 取 \(c_0\) 小保证在带内。由 (26) 在起点矩阵单位方向上的投影沿段同号且至少 \(c|\epsilon|t_w^{-2}\)。任意原函数的该分量在两端各四分之一段之间的差都至少 \(c|\epsilon| t_w^{-1}\)。两段的平方积分和至少 \(c\epsilon^2/t_w=c|\epsilon|^{-6}\)，证 (19)。H60 和 H59 的有限试验部分得证。

**直接后果。** 对这样的背景和固定有余量的相盒，在原 \(X\) 的任意开邻域中，对每个给定有限上界都可以找到一个非空开子集，在该相盒去掉预定小份额后突破该上界。H57 先给中心数据，(22)–(26) 给其周围无需圆对称的初片邻域。也可再与 H29 的剩余集相交，使其中的发展在任何开片均无 Killing 场。这里并未声称这些有限深度试验指向同一个已知延拓图，或一个开子集同时突破所有上界。

## 5　用缩放 Weyl 的非增长性，将开球扩大到一阶宽度

本节起给更强的非对称估计。核心是把两个零坐标当作未知几何的坐标，**不**沿固定 Gaussian 时间控制两个不同解的奇点位置。双零标架中背景的 Weyl 演化在适当权下耗散，联络系数另有无角微分损失的输运。

**目标命题 H61。** H59 的共同初始带可稍改为背景的适配光层。对每一充分小 \(0<|\epsilon|<\epsilon_0\)，可把 H60 的初始容差提高到 \(c|\epsilon|\)，即中心偏移的一个固定比例。仍允许任意非对称真空初始扰动。下面将给出直接用初始 \(\mathrm{Rm}\)、初始标架和联络检验的版本，(17) 的小参数族只用于保证这种开条件非空且在原 AF 邻域可实现。

### 5.1　双零标架及不含联络导数的演化

本节另用 \(u,v\) 作两个光坐标，
\[
 \tau=(u+v)/2,\quad z=(u-v)/2,\quad
 g=-2a\,du\,dv+\gamma(dx-\beta\,dv)^2,\quad
 a=\Omega^2/2,\quad \Omega=\rho_* e^{-\tau+\lambda}.              \tag{27}
\]
\(z\) 周期，\(\tau\) 增为未来，\(v\) 与 (15) 的圆参数不同。可在展开上取 \(u,v\)，所有分量在 \(z\) 周期。记
\[
 L=\partial_u,\quad N=\partial_v+\beta,\quad
 D_0=L+N=\partial_\tau+\beta,\quad D_3=L-N=\partial_z-\beta ,
\]
\(\beta\) 在算子中指 \(\beta^A\partial_A\)。令 \(e_0=D_0/\Omega,\ e_3=D_3/\Omega\)，\(e_i=E_i^A\partial_A\), \(i=1,2\) 为角正交标架，选 \(\nabla_L e_i\) 角投影为零。下文 \(i,j,k\) 局部指 1、2，谈 Weyl 时空间标号用 \(1,2,3\)。设
\[
 \chi_{ij}=g(\nabla_i L,e_j),\quad \underline\chi_{ij}=g(\nabla_i N,e_j),
 \quad A=L\log a+1,\quad B=N\log a+1.
\]
两角矩阵对称，因为角面可积。定义角向一形式 \(C,\underline C\)、旋转矩阵 \(w\) 和角联络 \(\Gamma\)，由以下联络表一并固定符号：
\[
\begin{array}{ll}
 \nabla_iL=\chi_{ij}e_j+C_iL,&
 \nabla_iN=\underline\chi_{ij}e_j+\underline C_iN,\\
 \nabla_LL=(-1+A)L,&\nabla_NN=(-1+B)N,\\
 \nabla_LN=a C_i e_i,&\nabla_NL=a\underline C_i e_i,\\
 \nabla_L e_i=C_i L,&\nabla_N e_i=\underline C_i N+w_{ij}e_j,\\
 \nabla_i e_j=\Gamma_{ijk}e_k+
                     a^{-1}(\underline\chi_{ij}L+\chi_{ij}N).
\end{array}                                                        \tag{28}
\]
确实 \(g(L,N)=-a,\ C_i+\underline C_i=e_i\log a\)；\([L,e_i],[N,e_i]\) 纯角，\([L,N]=\partial_u\beta\) 纯角。这些及相容性给全表，\(w,\Gamma_{i\cdot\cdot}\) 反对称。坐标方程为
\[
 L E_i^A=-\chi_{ij}E_j^A,\qquad
 L\beta^A=a(C_i-\underline C_i) E_i^A,\qquad
                         D_0\lambda=(A+B)/2 .                    \tag{29}
\]
在真实光学坐标上还始终有 \(D_3\log\Omega=(A-B)/2,\ e_i\log\Omega=(C_i+\underline C_i)/2\)。

用 \(\mathcal R(X,Y,Z,T)=g(R(X,Y)Z,T)\)，\(R=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}\)，角标可代向量。直接从 (28) 得
\[
\begin{split}
 L\chi_{ij}&=(-1+A)\chi_{ij}-(\chi^2)_{ij}+\mathcal R(L,i,L,j),\\
 N\underline\chi_{ij}&=(-1+B)\underline\chi_{ij}
     -(\underline\chi^2)_{ij}
     +w_{ik}\underline\chi_{kj}+w_{jk}\underline\chi_{ik}
                                      +\mathcal R(N,i,N,j),\\
 L\underline C_i&=a^{-1}\mathcal R(L,N,L,i)+(C_j-\underline C_j)\chi_{ji},\\
 N C_i&=a^{-1}\mathcal R(N,L,N,i)+(\underline C_j-C_j)\underline\chi_{ji}
                                                              +w_{ij}C_j,\\
 N A&=a(2 C\cdot\underline C-|C|^2)+a^{-1}\mathcal R(L,N,L,N),\\
 L B&=a(2 C\cdot\underline C-|\underline C|^2)+a^{-1}\mathcal R(N,L,N,L),\\
 L w_{ij}&=\mathcal R(L,N,i,j)
             -a(\underline C_i C_j-C_i\underline C_j)
                           +a(C_k-\underline C_k)\Gamma_{kij},\\
 L\Gamma_{ijk}&=\mathcal R(L,i,j,k)-\chi_{ij} C_k+C_j\chi_{ik}
                                            -\chi_{ip}\Gamma_{pjk}.
\end{split}                                                        \tag{30}
\]
例如 \(R(L,N)L\) 的角分量为 \(a(L\underline C_i-(C_j-\underline C_j)\chi_{ji})\)，沿 \(L\) 的系数为 \(a(2 C\cdot\underline C-|C|^2)-N A\)。\(L\Gamma\) 式用 \(\nabla_L(\chi_{ij}N/a)\) 的角分量为 \(\chi_{ij} C\)，而 \(\nabla_i(C_j L)\) 的角投影不含 \(C_j\) 的导数。此处尤其无需求角标架的二阶偏导。

记
\[
 \begin{split}
   F&=(\chi,\underline\chi,\Omega C,\Omega\underline C,\Omega\Gamma),\\
   J&=(A,B,w),\qquad
   \mathcal U=\Omega^2(\mathrm{Electric},\mathrm{Magnetic})
 \end{split}
\]
其中电磁部在 \((e_0,e_1,e_2,e_3)\) 中按同一定向读取 Weyl。因 \(L=\Omega(e_0+e_3)/2,\ N=\Omega(e_0-e_3)/2\)，(30) 在缩放后每个曲率项都是 \(\mathcal U\) 的常系数线性组合。故 \(F\) 的各项沿各自 \(L,N\) 有阻尼 \(1\) 或 \(1/2\)，其余右端仅为 \(\mathcal U\) 和 \(O((|F|+|J|)|F|)\)；\(J\) 的各项沿各自 \(L,N\) 有右端 \(\mathcal U\) 线性项及 \(O(|F|^2)\)。所有字母式界均由恒定系数多项式给出。这是选择此标架的第一处作用。

### 5.2　Bianchi 主能量的轴向消失项

在空间无迹对称张量上置 \(P_3=\operatorname{diag}(0,0,1)\)，\(P_3\circ U=(P_3 U+U P_3)/2\)。在两块电磁部上同样定义
\[
                    \mathscr D U=3(P_3\circ U)^{\rm tf}.
\]
真空 Bianchi 方程有形式
\[
   D_0 \mathcal U=\mathscr C_3 D_3\mathcal U+
         \sum_{i=1}^2\mathscr C_i\,\Omega E_i^A\partial_A\mathcal U
                  -\mathscr D\mathcal U+\mathcal L(F,J)\mathcal U .       \tag{31}
\]
\(\mathscr C_\alpha\) 为常对称矩阵，\(\mathcal L\) 为线性函数。最高阶由真空电磁部的互旋度给出：对固定导数方向，在单块无迹对称矩阵上是叉乘矩阵作用于一指标后取对称部，关于 Frobenius 配对为反对称；两块以相反号耦合即对称。若定向翻转，同步改两符号。

核对关键零阶。把 (28) 换到单位标架并把联络乘 \(\Omega\)。除 \(F,J\) 线性项外只余
\[
       \Omega\nabla_{e_3}e_3=-e_0,\qquad
       \Omega\nabla_{e_3}e_0=-e_3 .
\]
这里用到前述 \(D_0,D_3,e_i\) 对 \(\log\Omega\) 的导数式。取未缩放电部 \(U_{ij}=R_{0i0j}\)（此处 \(i,j=1,2,3\)）。在
\(\nabla^\mu R_{\mu i0j}=0\) 中计算空间导数的第 3 项，基准联络贡献为
\[
               U_{ij}-\delta_{i3} U_{3j}+R_{3i3j}.
\]
真空代数式 \(R_{3i3j}=-\varepsilon_{3ik}\varepsilon_{3j\ell}U_{k\ell}\) 给
\(U_{ij}+\delta_{ij}U_{33}-\delta_{i3}U_{3j}-\delta_{j3}U_{i3}\)。
取对称部，加上 \(D_0(\Omega^2)\) 的基准 \(-2\Omega^2\) 项，即得 (31) 的 \(-\mathscr D\)。磁部由对偶曲率同算。于是
\[
        \langle U,\mathscr D U\rangle=3\sum_i |U_{3i}|^2\ge0 .
                                                                    \tag{32}
\]
尤其纯横向无迹电矩阵是零空间，若不依赖 \(z\)，其基准演化不随 \(\tau\) 改变。**没有**用一般的正指数上界代替这个符号，后面容纳 \(c|\epsilon|\) 的初始噪声依赖于此。

### 5.3　从正层读出初值及背景

取 \(t_*\) 充分小，\(\rho_*=2e^{-b}\sqrt {t_*}\)，\(\tau_0=-\tfrac12\log(t/t_*)\)，\(z_0=\kappa\theta\)。在 (15) 背景中令
\[
 u=\tau_0+z_0+f_+(t,x),\qquad v=\tau_0-z_0+f_-(t,x),\qquad
 f_\pm(t_*,x)=0 .
\]
这里 \(x\) 暂用 (17) 旧角标。两光学方程为
\[
  \partial_t f=\frac1{2t}-
     \sqrt{s^2 e^{-4\phi}+q^{-1}[d_x f-sA,d_x f-sA]},
                   \qquad s=\kappa,\ -\kappa.                    \tag{33}
\]
因 \(q/t,\phi-\tfrac12\log t,A\) 光滑到零且 \(e^{2b}=2\kappa\)，右端在 \((t,x,d_x f)=(0,x,0)\) 附近光滑。故由通常短时特征法，余量内至 \(t=0\) 有光滑解，任意固定阶 \(d_x^j f=O(t_*)\)。这是背景的构造，**没有**对一般扰动从奇点指定光学函数。

设 \(a=-1/g^{-1}(du,dv),\ L=-a\nabla v,\ N=-a\nabla u\)。则 \(L u=N v=1,\ L v=N u=0,\ \Omega^2=2a=4e^{-2b}t(1+O(t))\)。由 (33) 可见 \(L,N\) 的原角分量为 \(O(t)\)，作用于 \(t\) 各为 \(-t+O(t^2)\)，除 \(t\) 后光滑到零。沿 \(L\) 从正初层传输初始角标即得 (27) 的 \(x\) 坐标。它们与原角标相差 \(O(t_*)\)，变换光滑，所有系数不依赖 \(z\)。\(\tau=\tau_0+O(t_*)\)，\(r=\rho_* e^{-\tau}\) 与 \(2e^{-b}\sqrt t\) 一致相当。初始正交角标架取与 \(q_0^{-1}Q\) 特征标架同向的 Gram–Schmidt 结果，之后按 (28) 运输。对所得背景系数加标号 \({\rm b}\)，有
\[
 \begin{split}
 |E_{\rm b}|+|E_{\rm b}^{-1}|&\le C,\qquad
 |\lambda_{\rm b}|\le C\rho_*^2,\quad |\partial_\tau\lambda_{\rm b}|\le C r^2,\\
 |\beta_{\rm b}|+|\partial_\tau E_{\rm b}|+|J_{\rm b}|
   +|\chi_{\rm b}|+|\underline\chi_{\rm b}|&\le C r^2,\qquad
 |F_{\rm b}|\le C r,\qquad |\mathcal U_{\rm b}|\le C r^{1/2}.
 \end{split}                                                       \tag{34}
\]
这些界含任意指定有限阶 \(x,z,\tau\) 导数，\(C\) 可一致于小 \(\rho_*\)。具体地，\(\beta\) 为 \(N\) 作用在新角标上的结果，上述计算给 \(O(t)\)。\(\gamma\) 光滑到 \(t=0\)，\(\chi,\underline\chi\) 是一半的角度量 Lie 导数，故 \(O(t)\)。沿 \(L\) 的角正交标架运输式 (29) 除 \(t\) 后光滑。同一标架的 \(w_{ij}\) 由 \([N,e_i]\) 和 \(\underline\chi\) 给出，故 \(O(t)\)。\(C+\underline C\) 由 \(a\) 给出，\(C-\underline C\) 由 (29) 给出，均有界。最后一界可用 (21) 在零参数上的平坦模型。其角、时间导数也可直接在 \(g=-c\,dt^2/t+\gamma'(dx)^2+t c'(dz+\alpha)^2\) 中计算，其中 \(c,c',\gamma',\alpha\) 光滑，\(4c(0)=c'(0)=4e^{-2b}\)。例如令 \(\rho=2e^{-b}\sqrt t\)，则 \((d\rho,dx,\rho dz)\) 余标架中系数与极限相差 \(O(\rho)\)，对 \(\rho\partial_\rho,\partial_x,\partial_z\) 同样。把 \(\rho\) 乘单位标架联络，其与平坦 Milne 的差为 \(O(\rho)\)，故 \(\rho^2\) 乘曲率亦为 \(O(\rho)\)，已足 (34)。

对邻近真空数据只需要在正层 \(\tau=0\) 解普通局部光学方程。初值取同样的 \(u=z_0,v=-z_0\) 及未来方向，角标取同样的初值，标架同一规则正交化。在此层 \((x,z)=(x,z_0)\) 上的三维初值记 \((h_3,K_3)\)，约定 \(K_3(X,Y)=g(\nabla_X e_0,Y)\)。由
\[
 h_3=\Omega^2dz^2+\gamma(dx+\beta dz)^2,\qquad
                         e_3=(\partial_z-\beta)/\Omega
\]
先读出 \(\lambda,\beta,E\)。设 \(k_{ij}=h_3(\nabla_i^{h_3}e_3,e_j)\)，余下初值由
\[
 \begin{split}
 \chi_{ij},\ \underline\chi_{ij}
      &=\tfrac12\Omega(K_{3,ij}\ \pm k_{ij}),\\
 C_i+\underline C_i&=2 e_i\log\Omega,\qquad
 C_i-\underline C_i=2 K_{3,i3},\\
 A+B&=2+2\Omega K_{3,33},\qquad A-B=2D_3\log\Omega,\qquad
 w_{ij}=-\Omega h_3(\nabla^{h_3}_{e_3}e_i,e_j)
 \end{split}                                                       \tag{35}
\]
及角 Levi-Civita 联络给出。由真空 Gauss 和 Codazzi 直接读 \(\mathcal U\)。因此对固定 \(t_*>0\)，这些初值的 \(H^n\) 差由 \(C^{n+2}\) 数据差控制，常数可依赖 \(t_*\)。

在 (17) 的精确族的正层，记初值参数导数为上点。对任意固定的高有限阶有
\[
 \begin{split}
 |(\dot F,\dot J,\dot E,\dot\lambda,\dot\beta)|_{H^n}
      &\le C(1+|\log\rho_*|)^d=:L_*,\\
 \|\dot{\mathcal U}-V(x)\|_{H^n}&\le C\rho_*^{1/2},\qquad
 V=(\operatorname{diag}(-2\lambda_1,-2\lambda_2,0),0).
 \end{split}                                                       \tag{36}
\]
此处 \(\lambda_i\) 为 §4 的特征值，电部的符号用 (31) 的 \(R_{0i0j}\)，若取相反潮汐号同步翻转。验证第一行可在 \((dt/t,dx,dz)\) 中用 (17)：在零参数，时间槽和圆槽的系数是 \(O(t)\)，圆角槽也是 \(O(t)\)，角槽 \(O(1)\)，逆按相应幂次，时间混合槽全阶小。对 \(\epsilon\) 求一次导保持这些界至多乘对数幂，\(t\partial_t,\partial_x\) 微分亦然。因 \(\partial_z=0\) 作用于所有系数，空间单位标架联络乘 \(\Omega\) 后有上述对数界，\(\Omega K_3\) 也一样，代 (35) 即得。第二行可将 (20) 中心取 \((t_*,x,\theta)\)，对 (21) 同时作一次参数导数和至 \(n\) 次**中心**角导数。其证明所用的正幂余量 \(1/2-C\delta\) 足以容纳这些有限对数并保留指数 \(1/4\)。在 (20) 的中心，单位法向和正交标架对齐模型标架，误差含上述导数为 \(O(t_*^{1/4})\)：圆联络在此尺度上的角混合系数就是 \(O(t_*^{1/2-C\delta})\)。模型中心处的 Kasner 固有时间为 \(\ell_{t_*}/(1-a_\epsilon)\)，其与 \(\Omega\) 的比在零参数为 \(1+O(t_*^{1/4})\)。由于零参数平坦，求导时这个比的导数不贡献主项。Kasner 电部乘固有时平方为 \(p'_i(p'_i-1)\)，其中 \(p'_i\) 如 (18)，磁部为零，故得 (36)。尤其 \(V\) 是纯横向、无迹、与 \(z\) 无关，且在闭内盘上处处离零有余量。

### 5.4　长时间能量

写 \(p=|\epsilon|\)，固定 \(n\ge7\)。先规定 \(\eta>0\) 小而与 \(p,\rho_*\) 无关。正层上要求
\[
 \begin{split}
 \|(\delta F,\delta J,\delta E,\delta\lambda,\delta\beta)(0)\|_{H^n}
                         &\le 2L_*p,\\
 \|(\mathcal U-\mathcal U_{\rm b})(0)-\epsilon V\|_{H^n}
                         &\le \eta p/4,
 \end{split}                                                       \tag{37}
\]
其中 \(\delta\) 指与背景之差。可先由 (36) 选小 \(\rho_*\)，再选小 \(p\)，使精确族满足 (37) 且有余量。若需 (37) 对邻近数据成立，由 (35) 再取 \(c(\rho_*,\eta)>0\) 即可允许初始 \(C^{n+2}\) 误差 \(c p\)。固定 \(t_*\) 后 \(c\) 不随 \(\epsilon\) 变化。

取 \(\mathcal V=\delta\mathcal U-\epsilon V\)，令
\[
           T=4\log(1/p)+2,\qquad l=1+\tau,\quad r=\rho_*e^{-\tau}.
\]
在 \(0\le\tau\le T\) 上有
\[
 \begin{array}{ll}
 \|\mathcal V\|_n\le\eta p,\qquad &
 \|\delta F\|_n+\|\delta\beta\|_n\le C L_*p,\\
 \|\delta J\|_n+\|\delta E\|_n\le C L_*p\,l,\qquad &
 \|\delta\lambda\|_n\le C L_*p\,l^2 .
 \end{array}                                                       \tag{38}
\]
这里 \(\|\cdot\|_n\) 是全圈、变半径角盘上的普通 \(H^n\) 范数。半径可取
\[
         R(\tau)=R_0-C_0\rho_*(1-e^{-\tau})-C_1 L_*p\,\tau ,
\]
以 \(C_0,C_1\) 大于下述估计中出现的速度常数。所有特征和真实因果速度的角分量都被 \(C(|\beta|+\Omega|E|)\) 控制。故可在能量积分中舍弃侧壁通量。对固定内盘半径和留白，先小 \(\rho_*\)、再小 \(p\)，可使变盘始终包含所需内盘。普通微分、乘积和嵌入常数在这些盘上一致。

为说明 (38) 的闭合细节，先假设右边的后四个常数都放大到 \(M\)，第一项放至 \(2\eta p\)。以下 \(C\) 依赖于背景光滑界、域及 \(n,\|V\|_{H^{n+1}}\)，不依赖于 \(M,\rho_*,p\)，可设 \(L_*\ge1,\ \eta\le1\)。记 \(q=M L_* p\)。则
\[
 \|\Omega E\|_n\le C r,\qquad
 \|\delta(\Omega E)\|_n\le C r q l^2,\qquad
 \|\beta\|_n\le Cr^2+q,
\]
其中 \(q(1+T)^2\) 小。对 (31) 减去背景和 \(\epsilon V\)。由于
\(\partial_z V=0,\ \mathscr D V=0\)，(32) 及对称分部给
\[
 \frac{d}{d\tau}\|\mathcal V\|_n
 \le C(r^{1/2}+q l^2)\|\mathcal V\|_n
                   +C\big(r^{1/2}q l^2+q^2 l^2\big).              \tag{39}
\]
具体地，作用在背景导数的主部差是 \(\delta\beta,\delta(\Omega E)\)，其乘数由 (34) 控到 \(n+1\) 阶。低阶系数差是 \(\mathcal L(\delta F,\delta J)\)。作用在 \(V\) 的余项有 \(\Omega E,\beta,F,J\) 这些因子。对至 \(n\) 次空间导数，主部交换子用
\(\|[\partial^\alpha,b]\partial U\|_2\le C\|b\|_n\|U\|_n\)
（常系数部分先剥除），\(\mathscr D\) 与全部微分交换。故无独立于 \(r,q\) 的正增长常数。积分 (39) 的总非齐次项至多
\(C(\rho_*^{1/2}q+q^2(1+T)^3)\)。

其余式可按顺序改进。用 \(f,j,e,b_1,h\) 分别记
\(\delta F,\delta J,\delta E,\delta\beta,\delta\lambda\)
的 \(H^n\) 范数。沿 \(L,N\) 的输运都先归一化时间系数。由 (29)(30)，吸收 \(r+q l^2\) 乘 \(f\) 的项后有
\[
 \begin{split}
 f'+\tfrac12 f&\le C p+C r q l^2,\\
 j'&\le C p+C(r+q)f+C r^2 q+C(r^2+q)j,\\
 e'&\le C f+C(r^2+q)e,\\
 b_1'&\le C r\,[ f+ r(e+h)],\\
 h'&\le C j+C\rho_*^2 b_1+C(r^2+q)h .
 \end{split}                                                       \tag{40}
\]
第一式中 \(J F\) 的差用 \(J\delta F+\delta J F_{\rm b}\)，\(N\) 的差乘背景 \(O(r)\) 的角导数。第三、四式是沿 \(L\) 的方程，故不会由未衰减的角标架背景产生 \(\delta\beta\,\partial E_{\rm b}\)。最后一式的 \(\rho_*^2\) 项特意不假定 \(\lambda_{\rm b}\) 衰减。各式可在范数非零点或按右上导数理解。

先取 \(M\) 足够大超过这些线性估计中有限次代入的常数。再令 \(\rho_*\) 足够小使 \(\rho_*^{1/2} M L_*\) 与 \(\eta\) 相比任意小，最后令 \(p\) 足够小使 \(M^2 L_*^2 p(1+T)^3\) 与 \(\eta\) 相比任意小。(39) 先给严格改进，(40) 由第一式得 \(f\le C L_*p\)，继得 \(j,e\le C L_*p\, l\)。第四式即用原 \(q l^2\) 控 \(e+h\) 也给 \(b_1\le C L_*p\)，第五式给 \(h\le C L_*p\, l^2\)。选取 \(C_0,C_1\) 时使用放大后的常数。由连续法得 (38)。

说明这里的存在推论。初始局部真空发展中用光学函数、角标运输及角标架常微分即可得到 (27)–(31)。反过来，把 (29)–(31) 连同上述 \(\lambda\) 方程按所列多项式视为独立的一阶系统，时间矩阵是恒等，空间主矩阵对称；\(\gamma\) 由 \(E\) 恢复。在缩盘域内以局部存在和有限传播拼接该系统的解，(38) 保证 \(E\) 可逆，\(r e^\lambda>0\)，对固定 \(p>0\) 各紧时间带的系数及有限阶范数有界。光滑高阶由线性高阶能量续上。这里也可从一开始在大环面截断延伸初值，每次只在确定有解的缩盘域内重取有界延伸。半径远离零保证重取的 \(H^n\) 界一致。该系统只用于延拓估计，无需另猜新的约束传播方程。在已有几何解的任意正层，新的真空局部 Cauchy 解加同样光学、角标及标架初值，再次满足同一一阶系统，靠唯一性继续吻合。若有第一有限阻断时刻，在其极限内盘由系统解读出的光滑 \(h_3,K_3\) 都满足约束及 (35)，因为每一个正层均成立。标准局部真空解及光学解在此层双侧给出吻合并越过。用稍内收缩盘及其有限覆盖，或每步从有余量的正层出发，避开侧边。所有过去因果曲线留于较早各层的缩盘之内，故按 Cauchy 唯一性该部分属于实数据的整体发展。这一论证中不需控制 \(p\downarrow0\) 时的未缩放逆度量。

### 5.5　同一有限试验

在 \(\tau=0\) 固定一个内初相紧盒。以下 \(m\) 改指 \(dz\) 方向余切量，\(\xi\) 为 \(dx\) 方向余切量，因为 \(z=\kappa\theta\)，只是 §4 圆量的固定倍数。取 \(|m|\ge m_0>0\)。实际单位类时测地线用 \(\tau\) 参数的 Hamiltonian 为
\[
      H=\sqrt{(m-\beta\cdot\xi)^2+
                \Omega^2(1+\gamma^{-1}[\xi,\xi])}+\beta\cdot\xi .
                                                                    \tag{41}
\]
因为空间 shift 是 \(-\beta\)，而对偶轴向单位场是 \((\partial_z-\beta)/\Omega\)。微分各槽取范数，由 (34)(38) 得
\[
 \begin{split}
 |\xi'|+|m'|&\le C(r+L_*p\,l^2)(1+|\xi|+|m|),\\
 |m'|&\le C L_*p\,l^2(1+|\xi|+|m|).
 \end{split}
\]
第二行只需背景与 \(z\) 无关。故至 \(T\) 动量一致有界且 \(|m|\ge m_0/2\)。位置由上述角速度界留在内盘。在 \(T-2\le\tau\le T\) 中
\[
 \Omega\asymp \rho_* p^4,\quad
 \mathfrak e=-g(\dot c,e_0)\asymp |m|/\Omega,\quad
 ds/d\tau=\Omega/\mathfrak e\asymp\Omega^2,\quad
                    \dot c/\mathfrak e=e_0+\operatorname{sgn}(m)e_3+O(\Omega)
                                                                    \tag{42}
\]
按单位标架分量，\(\dot c\) 用固有时 \(s\) 微分。这里 \(\beta=O(r^2+L_*p)\) 虽不必为 \(O(\Omega)\)，但 \(\beta\cdot\xi=o(|m|)\)。

在同一带，(34)(38)(31) 给
\[
 |\Omega^2\mathrm{Rm}-\epsilon\,\mathcal R[V]|\le C\eta p+o(p),
 \qquad
                 |\Omega^3\nabla\mathrm{Rm}|\le Cp               \tag{43}
\]
均在单位标架上，\(\mathcal R[V]\) 是电磁部 \(V\) 的真空曲率。导数估计用 (28) 的缩放联络有界和 \(D_0\mathcal U\) 的方程。对任一轴向光向量 \(k=e_0\pm e_3\)，矩阵 \(\mathcal R[V](k,i,k,j)\) 为 \(V\) 的横向电矩阵的两倍，处处有一致正下界。取 \(\eta\) 足够小，结合 (42) 立即知物理平行标架中的潮汐有
\[
             |\mathcal T|\ge c p/\Omega^4,\qquad
             |\nabla_{\dot c}\mathcal T|\le C p/\Omega^6 .         \tag{44}
\]
幂次来自任一静止空间单位向量 \(U\perp\dot c\) 的二向量 \(U\wedge\dot c\) 在切片标架的分量至多 \(C\mathfrak e\)，对横向两向还可取收敛到对应角标架的 \(U\)。对导数仅多出一个 \(\dot c\)。在中点选平行标架的一项或单位配对，再用导数界，得到长度 \(\ge c\Omega^2\) 的固有时子段上同号下界。原函数的该项作双点方差给
\[
             \int_I|\mathscr A|^2\,ds
                 \ge c(p/\Omega^4)^2(\Omega^2)^3
                 \ge c' p^{-6}.
\]
这就证明 H61，包括 (37) 的直接初始判据。在初始 \(X\) 的强有限阶邻域中作同样开球，只需用 H57 和 H59 的紧夹层有限时间连续依赖。因背景和中心族在夹层上光滑有界，用高一阶参考界的波能量差估计可取同一 Lipschitz 常数，故固定个数的初片紧区高阶半范数上的球半径也有 \(c p\)。这给出贯穿原拓扑的一个非零开锥。结论只断言每个指定深度的见证，没有由一个开锥内的**不同**数据拼成单个无限序列。

**尺度附注。** 以 \(T=A\log(1/p)+2\)，任意预先固定 \(A>2\)，证明相同，试验下界改为 \(c p^{2-2A}\)。甚至可取 \(T=c_0 p^{-1/3}\)（常数可依赖 \(\rho_*,\eta\)），因为 (39) 只要求 \(M^2L_*^2 p(1+T)^3\) 小。这些附注不涉及跨过第一非线性时间以后的解。

## 6　有界缩放标架上的弱管自动刚性

(30)–(32) 还有一个反方向的应用。若弱延拓本身给出 R1-H H5 的周期双零管，可把 R2-H 中一部分界面正则假设改为内部的低阶、小常数条件。以下不用 R1 或 R2 的弱迹、面积和参照解定理。所有引用的几何假设在下面重新写出。

**定理 H62。** 在周期双零管
\[
  g=2a_0\,dV(dR+\kappa R\,dV)+\gamma(dx-b\,dV)^2 ,
                   \qquad \kappa>0,\quad R>0,\quad V\bmod P        \tag{45}
\]
内光滑真空。假设到 \(R=0\) 系数连续，\(a_0|_{R=0}=1,\ b|_{R=0}=0,\ \gamma|_{R=0}>0\)，并仅要求 \(\partial_R a_0,\partial_R\gamma\) 局部平方可积（体积 \(dR\,dV\,dx\)）。令
\[
      v=\kappa V,\quad u=-\log(R/R_*)-v,\quad
      \tau=(u+v)/2,\quad z=(u-v)/2,\quad
      \Omega^2=2R a_0/\kappa,\quad
      \beta=b/\kappa,\quad \lambda=\tfrac12\log a_0 .             \tag{46}
\]
于是恰是 (27)，\(L=-R\partial_R,\ N=L+\partial_v+\beta\)，其中 \(\partial_v\) 在后一等式固定 \(R,x\)。在一个内角盘，假设有 (28) 的光滑周期角标架，使
\[
      \limsup_{\tau\to\infty}\ 
        \sup_{z,x}\big(|F|+|J|+|\mathcal U|\big)<\delta_0          \tag{47}
\]
对足够小的常数 \(\delta_0>0\) 成立。则在稍小内角盘、充分晚的整圈中
\[
                              \partial_V g=0 .                    \tag{48}
\]
不要求界面度量光滑，不要求 \(\beta/R\) 的分布迹，不要求光学展开率的无权上界，亦不要求任何正切高阶范数先验增长界。条件 (47) 涉及零阶归一化曲率和联络，仍比原延拓条件强得多，标架也有选择。由 [R3-H](R3-H.md) 的全发展无局部 Killing 场结论，满足其初值与拓扑假设的剩余集上排除此类出口。

### 6.1　无角导数假设的高阶慢增长

证明的关键是在 \(e_i\) 的角方向作**未缩放**的微分。记
\[
     Y=(F,J,\mathcal U),\qquad Z=(e_1,e_2,D_3).
\]
对任意预定整数 \(m\ge3\) 及 \(\nu>0\)，若在足够晚一带 \(|Y|\le\delta\)，\(\delta\) 足够小依赖 \(m,\nu\)，则对每个严格内盘
\[
       \sum_{j\le m}\|Z^jY\|_{L^2}
                   +\|Z E\|_{L^{2m}}\le C e^{\nu\tau}.             \tag{49}
\]
\(Z^j\) 表示对分量作任意次序的 \(j\) 个标量导数，积分在单层全圈，测度用 \(d\mu=\sqrt{\det\gamma}\,dx\,dz\)。常数可依赖起层及盘。由连续性 \(E,E^{-1},\Omega e^\tau\) 一致有界，且后者有一致正下界（换起层的常因子无关）。(29) 由 \(\beta\to0\) 沿 \(L\) 从末端倒积分，给 \(|\beta|\le C e^{-\tau}\)。

逐项解释估计。对 \(D_0,D_3,L,N\)，以 \(d\tau\,d\mu\) 作时空散度，或对无时间分量者用 \(d\mu\)，依次为
\[
 \operatorname{tr}(\chi+\underline\chi),\
 \operatorname{tr}(\chi-\underline\chi),\
 \operatorname{tr}\chi,\ \operatorname{tr}\underline\chi .
\]
\(\Omega e_i\) 的散度是 \(F\) 的线性组合。对 (30)–(31) 中任何主微分 \(P=L,N,D_0,D_3,\Omega e_i\)，
\[
            [Z,P]=\sum b_{ZP}^j Z_j,\qquad
 b_{ZP}^j= O(Y)+\Omega O(Y).                                      \tag{50}
\]
这里 \(O(Y)\) 是常系数线性式。由 (28) 有
\([L,e_i]=-\chi_{ij}e_j,\ [N,e_i]=(w_{ij}-\underline\chi_{ij})e_j\)，
\([L,N]=\tfrac12\Omega(\Omega C_i-\Omega\underline C_i)e_i\)，
\([\Omega e_i,e_j]\) 由 \(\Omega\Gamma,\Omega(C+\underline C)\) 表示。另有 \(D_3\Omega=\Omega(A-B)/2,\ e_i\Omega=\Omega(C_i+\underline C_i)/2\)。所以 \(m\) 阶交换误差和非线性项只是 \(\Omega\) 的有界幂乘至少两个 \(Z^{j}Y\) 的积，各 \(j\) 之和至多 \(m\)。此处若换成坐标角导数，会额外遇到 \(\partial_x\beta,\partial_x E\) 等尚未得到的量。

为处理乘积，需注意 \(e_i\) 的**未缩放**散度未必有界。取光滑 \(0\le\varphi\le1\) 支于稍大角盘，等于一于目标内盘上，向未来其支集以速度 \(C e^{-\tau}\) 内收。取起层够晚，内收总量可任意小。令 \(\partial_\tau\varphi+C e^{-\tau}|d_x\varphi|\le0\)，使对称主能量中权的微分项可舍去。所有 \(|Z\varphi|\) 有界。记
\[
   A_j=\|\varphi^j Z^jY\|_{2m/j},\quad
   A_0=\|Y\|_\infty,\qquad B_0=1+\|\varphi ZE\|_{2m}.
\]
\(\|\varphi\operatorname{div}_\mu Z\|_{2m}\le C B_0\)，因为 \(D_3\) 的散度已知，角散度按 \(\gamma^{-1}=E^\top E\) 直接微分。对 \(1\le j<m\)，在 \(\int\varphi^{2m}|Z^j Y|^{2m/j}\) 取一个首微分作分部，Hölder 给
\[
          A_j^2\le C A_{j-1} A_{j+1}+C B_0 A_{j-1} A_j.
\]
分部微分落到权上只消耗 \(|Z\varphi|\)，落到散度项时使用上述 \(L^{2m}\) 界。各次序同时求和，故无需互换两个未缩放的 \(Z\)。令 \(T_0=B_0+(A_m/\delta)^{1/m}\)，则
\[
                         A_j\le C_m\delta T_0^j .                 \tag{51}
\]
例如除以 \(\delta T_0^j\) 后首末两项至多一，中间项以上述递推和屏障 \(D^{j(2m-j)}\) 比较，取 \(D\) 足够大即得。于是全部 \(m\) 阶非线性误差乘 \(\varphi^m\) 的 \(L^2\) 界为
\(C_m(\delta A_m+\delta^2 B_0^m)\)。少于 \(m\) 个导数时用 \(T_0\ge1\) 和有界体积。

以 \(\mathcal E\) 表示 \(A_m\) 的对称能量范数，其中 \(F,J\) 各块的范数乘固定小系数 \(\vartheta\)，\(\mathcal U\) 不乘。由 (30) 唯一无小系数的三角项是 \(\mathcal U\) 驱动 \(F,J\)，(32) 排除曲率自增长。故
\[
 \mathcal E'\le C\vartheta\mathcal E+
                      C_{m,\vartheta}\delta(\mathcal E+B_0^m).
\]
另一方面由 (29)(50)，\(L(Z E)\) 只有 \(O(Y) Z E,\ O(ZY) E\) 两类项（含有界 \(\Omega\) 因子）。沿 \(L\) 以同一收缩权估计，得
\[
        B_0'\le C\delta B_0+C A_1,\qquad
  (B_0^m)'\le C_{m,\vartheta}\delta^{1-1/m}(\mathcal E+B_0^m)
\]
用 (51) 及 Young 不等式。先选小 \(\vartheta\) 再选小 \(\delta\)，两式相加即得 (49)。固定有限阶内，所需常数只涉及那些阶、盘、周期、连续极限度量的一致等价界和起层的平滑范数。由起层初值影响的仅是最后的前因子。为免收缩权梯度在很小盘时影响 \(\delta\) 的选取，此处只说对固定内盘的存在性。换成更晚起层仍可在同一盘上用同样的 \(\delta\)。

在再小内盘上 \(|\partial_{x,z} f|\le C |Z f|\)，故两次普通一阶 Sobolev 嵌入给
\[
         \|Z^jY\|_\infty\le C e^{\nu\tau}\qquad(j\le m-2).
                                                                    \tag{52}
\]
第一次从 \(Z^jY,Z^{j+1}Y,Z^{j+2}Y\) 得 \(Z^jY,Z^{j+1}Y\) 的 \(L^6\)，第二次得 \(Z^jY\) 的上界，不微分 \(Z\) 的系数。(30)(31)(50) 亦给 \(D_0 Z^jY\) 对 \(j\le m-3\) 的慢增长，上界可写 \(C_m e^{C_m\nu\tau}\)。取 \(\nu\) 小可使增长率任意小。

### 6.2　从径向弱量到指数小量

先只用 \(m=8\)，\(\nu\) 固定充分小，故对 (47) 只需一个固定正阈值。用 \(L^2_\tau\) 暂记 \([\tau,\tau+1]\) 全圈内角盘的时空 \(L^2\)；需要时在较大角盘和前后各多一单位时间作截断。由 (45) 的径向平方积分，
\[
     \|(\chi,A,\lambda)\|_{L^2_\tau}\le C e^{-\tau}.               \tag{53}
\]
前两项用 \(L=-R\partial_R,\ dR=-2R\,d\tau\)，第三项用 \(\lambda(0,V,x)=0\) 和一维 Cauchy–Schwarz。下文每次内缩角盘均可取任意小的固定留白。

写 \(\theta=\operatorname{tr}\chi,\ y=\operatorname{tr}\underline\chi\)。因真空、\(B=N\log a_0\)，
\[
             N(y/a_0)=-y/a_0-|\underline\chi|^2/a_0 .
\]
\(N\) 的角速度可积，其反向线从晚层回到固定较晚层始终留在稍大盘。因此 \(y^+\le C e^{-2\tau}\)。再把 \(\operatorname{div}_\mu D_3=\theta-y\) 与固定角截断配对，\(D_3\) 落到截断时只给 \(\beta=O(e^{-\tau})\)。由 (53) 得 \(\|y\|_{L^1_\tau}\le C e^{-\tau}\)。以非负时空截断配对 \(Ny=(B-1)y-|\underline\chi|^2\)，分部用 \(\operatorname{div}N=y\)，于是
\[
          \|\underline\chi\|_{L^2_\tau}\le C e^{-\tau/2}.
\]
又 \(A-B=2D_3\lambda\)，一次分部及 (49)(53) 给
\(\|B\|_{L^2_\tau}\le C e^{-(1-\nu)\tau/2}\)。

为简写，按相对轴向的零指标把 \(\mathcal U\) 代数分为 \(\mathcal U_{\pm2},\mathcal U_{\pm1},\mathcal U_0\)。分别用
\[
 \begin{array}{c}
   \mathcal R(L,i,L,j),\quad\mathcal R(N,i,N,j),\\
   \Omega a^{-1}\mathcal R(L,N,L,i),\quad
                \Omega a^{-1}\mathcal R(N,L,N,i),\\
    a^{-1}\mathcal R(L,N,L,N),\qquad \mathcal R(L,N,1,2)
 \end{array}
\]
作坐标。它们与电磁部缩放量之间是常系数可逆变换。把 (30) 的前两式各与 \(\mathcal U_{\pm2}\) 乘截断积分，\(L,N\) 分部后作用在曲率的导数由 (31)(49) 控制，故
\[
   \|\mathcal U_{\pm2}\|_{L^2_\tau}^2
      \le C e^{\nu\tau}\|(\chi,\underline\chi)\|_{L^2([\tau-1,\tau+2]\ \text{较大盘})}
      \le C e^{-(1/2-\nu)\tau}.                                   \tag{54}
\]
余分量用纯角约束。写 \(D\) 为角协变导数，\(\chi_\pm=\chi,\underline\chi,\ C_\pm=C,\underline C\)。由 (28)，
\[
 \begin{split}
   \mathcal R(i,j,L,k)
       &=D_i\chi_{jk}-D_j\chi_{ik}+C_j\chi_{ik}-C_i\chi_{jk},\\
  \mathcal R(i,j,k,l)
       &=\mathcal R^\gamma(i,j,k,l)+
        a^{-1}(\underline\chi_{jk}\chi_{il}+\chi_{jk}\underline\chi_{il}
                                               -(i\leftrightarrow j)),\\
  \mathcal R(i,j,L,N)&=-a(D_i C_j-D_j C_i)
                      -\chi_{jk}\underline\chi_{ik}
                      +\chi_{ik}\underline\chi_{jk}.
 \end{split}                                                       \tag{55}
\]
第一式也可互换 \(L,N\)。真空缩并遂给
\[
 \begin{split}
 |\mathcal U_{\pm1}|&\le C\big(\Omega|Z\chi_\pm|+|F||\chi_\pm|\big),\\
 |\mathcal U_0|&\le C\big(\Omega|ZF|+
       |F|(|\Omega\Gamma|+|\Omega C|+|\Omega\underline C|)
                                 +|\chi||\underline\chi|\big).
 \end{split}
\]
故 \(\mathcal U_{\pm1}\) 的 \(L^2_\tau\) 范数为 \(O(e^{-\tau/2})\)。把这项作为 (30) 中 \(\Omega C,\Omega\underline C\) 的源，沿 \(N,L\) 分别作平方能量。两者的单位 \(\tau\) 阻尼为 \(1\)，余系数及散度有 \(O(\delta)\) 上界，用 §6.1 收缩角截断后，得
\[
       \|(\Omega C,\Omega\underline C)\|_{L^2_\tau}\le C e^{-\tau/3}.
\]
例如先对加权单层 \(L^2\) 范数写 \(f'+\tfrac23 f\le C\|\mathcal U_{\pm1}\|_{2}\)，再按单位时段卷积。又 \(|\Gamma|\le C|ZE|\)，(49) 使 \(\Omega\Gamma\) 有同类界。故 \(\mathcal U_0\) 也有指数衰减。汇集为
\[
        \|Y^\circ\|_{L^2_\tau}\le C e^{-\tau/5},\qquad
             Y^\circ=(F,A,B,\mathcal U).                          \tag{56}
\]
只有角标架转速 \(w\) 尚未包含。

### 6.3　消去转角，再逐阶提升

这里明确处理小常数依赖阶数的问题。(49)(52)(56) 先给 \(Y^\circ, ZY^\circ\) 的一致指数衰减，指数可小于 \(1/5\)。例如在单位时空带上把 \(\|ZY^\circ\|_2^2\) 作一次首微分分部，使用 \(\|\operatorname{div}Z\|_{2m}\le C e^{\nu\tau}\) 与 (52)，给 \(C e^{-(1/5-2\nu)\tau}\) 界。两场的普通一阶导数由 (52) 及其后的 \(D_0\) 界控制，故用四维小球上的 \(L^2\) 与 Lipschitz 插值即得。只需取固定 \(\nu\) 充分小。已用的小量阈值固定为 (47) 的 \(\delta_0\)。

沿 \(L\) 用 \(v=\tau-z\) 及角标 \(x\) 固定。(29) 和 \(L\lambda=A/2\) 给 \(E,\lambda,\beta\) 连同 \(z,x\) 一阶导数指数收敛到 \(E_\infty(v,x),0,0\)。这里微分 \(L E\) 后未知一阶导数只乘指数衰减的 \(\chi\)，而 \(\partial_{z,x}\chi\) 已由 \(Z\chi\) 控制。又
\[
 [N,e_i]=(w_{ij}-\underline\chi_{ij})e_j,\qquad N=L-D_3
\]
给 \(w\) 一致指数趋近 \((\partial_v E_\infty)E_\infty^{-1}\)。这矩阵反对称，故 \(E_\infty^\top E_\infty\) 不依赖 \(v\)。在固定较小盘，以任意精度在 \(C^1\) 中用光滑周期旋转逼近 \(E_\infty(0,x)E_\infty(v,x)^{-1}\)。可先对矩阵作光滑逼近再取正交极分解。用该光滑旋转换 \(E\)，因它沿 \(L\) 恒定，依然满足 (28)；\(\Omega\Gamma\) 的额外项指数衰减，新的 \(w\) 在足够晚的带上可任意小。其余 \(Y^\circ\) 的大小不变或仍衰减。

于是对每个预定 \(m,\nu\) 均可换标架使用 (49)，不必让原 \(\delta_0\) 同时适合无穷多阶。对新标架 (56) 仍成立。对每个固定 \(j\) 重复上段分部与小球插值，取 \(m\ge j+4\) 和足够小的 \(\nu\)，得
\[
       \sup |Z^jY^\circ|\le C_j e^{-c_j\tau},\qquad c_j>0 .        \tag{57}
\]
具体递推用 \(\|Z^jY^\circ\|_2^2\le C e^{2\nu\tau}\|Z^{j-1}Y^\circ\|_2\)（略扩大盘），有限次后仍有固定指数，再取对应的 \(\nu\)。\(D_0 Z^jY^\circ\) 由 (50) 及演化方程有同样的慢增长上界。各阶可在同一固定内盘成立，因为有限次内缩总量可预定。

恢复普通 \(\partial_{z,x}^j\) 时，\(Z^j\) 展开后的低阶项只涉及 \(E,\beta\) 至 \(j-1\) 阶。故由 (29) 逐阶归纳，所有 \(\partial_{z,x}^j(E,\lambda,\beta)\) 均沿 \(L\) 一致指数收敛到相应的极限导数，所有 \(\partial_{z,x}^jY^\circ\) 均一致指数衰减。换回初标架时角旋转光滑且与 \(\tau\) 的依赖只通过 \(v\)，不影响这些结论。故最初的 \(E_\infty\) 在内盘为光滑函数。现在可用精确旋转 \(E_\infty(0,x)E_\infty(v,x)^{-1}\) 使末标架不依赖 \(v\)，从上式的 \(w\) 公式见 \(w\) 也在所有正切阶指数衰减。后文均在此标架。

(57) 还可用同一个 \(c>0\) 控制任一指定阶，只让 \(C_j\) 依赖于阶数。理由是零阶已有固定衰减率，各阶正切导数现已确定一致有界。在普通 \((z,x)\) 上按零阶与 \(2j\) 阶插值即可。对 \(E-E_\infty,\lambda,\beta\) 同理。以下记 \(O_\parallel(e^{-c\tau})\) 为这种全部正切导数界，适当缩小 \(c\) 仍取 \(0<c<1\)。

### 6.4　无限阶相位平坦与精确 Killing

把 (30) 的 \(L\underline C\) 式用 (55) 改写，未缩放曲率项 \(a^{-1}\mathcal R(L,N,L,i)\) 为 \(D\chi,C\chi\) 的线性组合。又 \(C+\underline C=2e_i\lambda\)，\(\Gamma\) 在正切各阶有界。于是沿 \(L\) 这是一条系数和自由项均为 \(O_\parallel(e^{-c\tau})\) 的线性常微分，得 \(\underline C\) 收敛至光滑极限，误差同阶，\(C\) 同理。互换两族，(30) 给 \(N C=O_\parallel(e^{-c\tau})\)，而 \(L C=O_\parallel(e^{-c\tau})\) 由 \(\lambda,\underline C\) 给出，故 \(D_3 C\to0\)。由 \(\beta\to0\) 知两极限均不依赖相位。

考虑两组变量
\[
      M=(E,\lambda,\beta,\underline C),\qquad
      S=(\chi,\underline\chi,A,B,w).
\]
角联络 \(\Gamma\)、\(C\) 用 \(M\) 及一阶角导数表示。由前文
\[
     M=M_\infty(x)+O_\parallel(e^{-c\tau}),\qquad
                              S=O_\parallel(e^{-c\tau}).
\]
交叉方向的 Ricci 等式为
\[
 \begin{split}
 L\underline\chi_{ij}&=\mathcal R(L,i,N,j)
                 +a(D_i C_j+C_i C_j)-\chi_{ik}\underline\chi_{kj},\\
 N\chi_{ij}-w_{ik}\chi_{kj}-w_{jk}\chi_{ik}
       &=\mathcal R(N,i,L,j)+a(D_i\underline C_j+\underline C_i\underline C_j)
                                       -\underline\chi_{ik}\chi_{kj}.
 \end{split}                                                       \tag{58}
\]
例如第一式将 \(\nabla_L\nabla_iN-\nabla_i(aC_k e_k)-\nabla_{[L,e_i]}N\) 投到角面，再用 \(e_i\log a=C_i+\underline C_i\) 即得。两式中的混合曲率由真空代数式只依赖于 \(a\mathcal R(1,2,1,2),\mathcal R(L,N,1,2)\)。具体说对称部由角 Ricci 缩并给出，是角标架单位矩阵的倍数；反对称部由第一 Bianchi 给出。结合 (55) 即知 (58) 和 (30) 中 \(N A,L B,L w\) 右端都是
\[
                        e^{-2\tau}\mathfrak F(M,\partial_x M,\partial_x^2 M)
                                    +\mathfrak B(S,S),            \tag{59}
\]
其中 \(\mathfrak F\) 光滑，\(\mathfrak B\) 为常系数双线性式。\(L M\) 的右端则为 \(S,\partial_x S\) 的线性组合，系数为 \(M,\partial_x M\) 的光滑函数，另加 \(e^{-2\tau}\mathfrak F_1(M,\partial_x M)\)。这是 (29)、\(L\lambda=A/2\) 和刚才的 \(L\underline C\) 式。

设 \(\partial_z(M,S)=O_\parallel(e^{-q\tau})\)，由 \(q=c\) 开始。对 (59) 微分 \(\partial_z\)，每一项均有 \(O_\parallel(e^{-(q+c)\tau})\)，\(N\) 的交换项 \(\partial_z\beta\cdot\partial_x S\) 也一样。沿各自 \(N,L\) 从无穷远反积分得
\(\partial_z S=O_\parallel(e^{-(q+c)\tau})\)。这里 \(N\) 流的各阶正切导数在消去 \(v\) 平移后有界，因为 \(\beta=O_\parallel(e^{-c\tau})\)。为避免反复内缩，可在从晚层开始、向未来以 \(C e^{-c\tau}\) **扩张**的内盘上反积分，扩张量可取在留白内。继而微分 \(L M\) 并反积分，得 \(\partial_z M=O_\parallel(e^{-(q+c)\tau})\)。归纳得任意 \(q\)。由 (55) 以及 (30) 的两条剪切式知 \(\partial_z\mathcal U\) 也同样。其中 \(L\chi=N\chi+D_3\chi,\ N\underline\chi=L\underline\chi-D_3\underline\chi\) 用 (58) 代入，故不需另假设时间导数的衰减率。

最后微分 (29)–(31) 及 \(\lambda\) 方程。对
\(\partial_z(E,\lambda,\beta,Y)\)
得到齐次对称双曲线性系统，系数、所需一阶正切导数均有界。反向 \(L^2\) 增长至多 \(e^{C(\tau_2-\tau_1)}\)，角壁仍用上述扩张盘，取扩大速度盖过主特征。令 \(\tau_2\to\infty\) 并用任意 \(q\) 的衰减，迫使该向量场恒零于晚内盘。由 (46) 的 \(\partial_z=-\kappa^{-1}\partial_V\) 即得 (48)，证毕。

**两个便于使用的变体。** 上述证明一旦有 (49)，在利用弱条件时实际上只用到 (53)，因此可用 (53) 本身以任意给定正指数替换径向平方积分，缩小相应初始阈值即可。若进一步已知任意有限正切阶仅有次指数增长，则可跳过 §6.1 的小常数机制，但仍须保证用在 §6.2 的系数和角速度控制。下节研究减弱 (47) 的可能性。

## 7　消去联络的三个规范小量及角联络

本节改进 H62。难点是只要原角标架沿 \(L\) 平移，其沿 \(N\) 转角速度 \(w\) 就不自由。若把 \(|w|\) 当作一般正增长系数，上节的慢增长证明不能运行。另有 \(A,B\) 对应零法向标架的伸缩，连续的 \(a_0\) 本身并不控制它们。下面对角指标直接用角投影协变微分，对法向作一个有界区间的积分变换。

**定理 H63。** H62 的 (47) 可换为完全不依赖角标架的条件
\[
       \limsup_{\tau\to\infty}\sup_{z,x}
       \big(|\chi|+|\underline\chi|+
           \Omega|C|+\Omega|\underline C|+|\mathcal U|\big)
                              <\delta_1                          \tag{60}
\]
其中 \(\delta_1>0\) 充分小。无需 \(A,B,w,\Omega\Gamma\) 任何先验界。仍取 (45)(46) 的连续和两项径向假设。

### 7.1　角联络与未缩放的角曲率误差

用 \(\mathcal D_X\) 表示将 \(\nabla_X\) 投到二维角丛的度量联络。对带角指标张量的各角指标均如此微分，对法向轴的标记视作标量标记。记
\[
    r=\rho_*e^{-\tau},\quad \Omega=r e^\lambda,\qquad
    \mathsf Z=(D,\mathcal D_3),\quad D=\mathcal D_{\rm ang},\
          \mathcal D_3=\mathcal D_{D_3}.
\]
从 (60) 有 \(\beta=O(r)\)，如 §6.1。下文 \(\mathsf Z\) 的多重导数保留每个新产生的角指标，在移动角标架下用几何范数。于是所有首微分的分部只涉及角共变散度及 \(D_3\) 的已知散度，无需 \(\Gamma\) 项。

先列交换子。对任意角张量 \(\Psi\)，
\[
 \begin{split}
 [\mathcal D_L,D_i]\Psi&=-\chi_{ij}D_j\Psi+
                           \mathcal K(L,i)\cdot\Psi,\\
 [\mathcal D_N,D_i]\Psi&=-\underline\chi_{ij}D_j\Psi+
                           \mathcal K(N,i)\cdot\Psi,\\
 [\mathcal D_L,\mathcal D_N]\Psi&=a(C-\underline C)^i D_i\Psi+
                              \mathcal K(L,N)\cdot\Psi .
 \end{split}                                                      \tag{61}
\]
\(\mathcal K\) 是角丛曲率，按各指标作用，第一、二式左边第一项微分时连新指标一起微分。由 (55) 与 (28)
\[
 \mathcal K(L,i)_{jk}=D_j\chi_{ik}-D_k\chi_{ij},
 \quad
 \mathcal K(N,i)_{jk}=D_j\underline\chi_{ik}-D_k\underline\chi_{ij}.
\]
例如 \(L\Gamma_{ijk}+\chi_{ip}\Gamma_{pjk}\) 在 (30) 用 (55) 后两个 \(C\chi\) 项正好消去。另
\(\mathcal K(L,N)_{ij}=\mathcal R(L,N,i,j)-a(\underline C_i C_j-C_i\underline C_j)\)，由 (30) 的 \(w\) 式减去 \([L,N]\) 联络。这样没有 \(w\) 的零阶项，亦无 \(\Omega^{-1}\mathcal U_{\pm1}\) 的奇异系数。Bianchi 系统 (31) 用 \(\mathcal D_0,\mathcal D_3,\Omega D\) 后，右端 \(\mathcal L\) 不再有 \(w,\Omega\Gamma\) 项；这些正是作用于角指标的左端联络。

还有 \([D_i,\Omega D_j]\) 的未缩放角曲率项。为此设
\[
                              Q=r K_\gamma .
\]
这与 §3 的二次微分无关。只需估计 \(Q\) 至 \(m-1\) 阶。度量变化 \(L\gamma=2\chi\) 的二维标量曲率变分给
\[
       L Q=(-\tfrac12-\operatorname{tr}\chi)Q+
               \operatorname{div}_\gamma
                  \{r(\operatorname{div}_\gamma\chi
                                      -D\operatorname{tr}\chi)\}.   \tag{62}
\]
括号内由 (55) 的 Codazzi 及真空代数式是 \((r/\Omega)\mathcal U_{+1}\) 的常系数线性式与 \(rC\cdot\chi\) 项之和。故 (62) 只用一阶其他变量。\(Q\) 首层有限，不需要它预先有界。这样 \(\Omega K_\gamma=e^\lambda Q\) 在每个交换子中乘比总阶低至少一阶的张量，恰与 (62) 匹配。

### 7.2　法向伸缩的积分消去

在单位法向平面 \(e_0,e_3\) 上，伸缩联络写成使 \(\nabla_X e_0\) 沿 \(e_3\) 分量等于 \(\omega(X)\) 的一形式。由 (28)
\[
     \omega(L)=-1/2+L\lambda,\qquad
     \omega(N)= 1/2-N\lambda,\qquad
     \omega(e_i)=(C_i-\underline C_i)/2.                          \tag{63}
\]
设 \(P_{-s}\) 为沿 \(L\) 退 \(s\) 的点，\(0\le s\le1\)，
\[
 \Lambda_s(P)=\lambda(P_{-s}),\qquad
 \sigma=\lambda-2\int_0^1\Lambda_s\,ds,\qquad
                      X=\lambda+\sigma .
\]
作用于单位法向标架作快度 \(-\sigma\) 的 Lorentz 变换，即
\(\tilde e_0+\tilde e_3=e^{-\sigma}(e_0+e_3),\
  \tilde e_0-\tilde e_3=e^\sigma(e_0-e_3)\)。
这是近恒等的，因为 \(\lambda\to0\) 一致。新联络为 \(\omega-d\sigma\)。以下几个量恰好封闭：
\[
           P_s=r D\Lambda_s,\qquad H_s=N\Lambda_s-N\lambda .
\]
这里下标 \(s\) 指积分参数，\(P_s\) 表角一形式，与上文表示点的 \(P_{-s}\) 用法由正负区别。直接微分得
\[
 \begin{split}
 (\partial_s+L)\Lambda_s&=0,\qquad \Lambda_0=\lambda,\\
 (\partial_s+\mathcal D_L)P_s&=-\tfrac12 P_s-\chi P_s,\qquad
                       P_0=\tfrac r2(C+\underline C),\\
 (\partial_s+L)H_s&=\frac{a}{r}(C-\underline C)\cdot P_s
                                            -\tfrac12 L B,\qquad H_0=0,\\
          L\lambda-L\sigma&=2(\lambda-\Lambda_1),\\
          N X&=-2\int_0^1 H_s\,ds,\qquad
                 r D\sigma=P_0-2\int_0^1 P_s\,ds .                \tag{64}
 \end{split}
\]
第三式用 \([L,N]=a(C-\underline C)\) 的角分量，\(L B\) 由 (30) 是 \(\mathcal U_0\) 和 \(rC,r\underline C\) 的二次项乘有界函数之和。故在任意晚带 \(|\Lambda_s|+|P_s|+|H_s|+|X|\le C\delta\)（\(\delta\) 表 (60) 的上界，另取起层使 \(|\lambda|\le\delta\)）。由 (63)(64)，新伸缩联络减去基准 \((-1/2,1/2,0)\) 后，分别沿 \(L,N,r e_i\) 的值是这些小量的光滑函数。

用 \(\widetilde{\mathcal U}=r^2(\tilde E_{\rm Weyl},\tilde H_{\rm Weyl})\) 表新法向标架中的电磁部，缩放刻意取 \(r^2\)。写
\[
 T_0=\Omega\tilde e_0=e^{-\sigma} L+e^\sigma N,\qquad
 T_3=\Omega\tilde e_3=e^{-\sigma} L-e^\sigma N .
\]
则 Bianchi 系统为
\[
 \mathcal D_{T_0}\widetilde{\mathcal U}=
    \mathscr C_3\mathcal D_{T_3}\widetilde{\mathcal U}
        +\mathscr C_i\Omega D_i\widetilde{\mathcal U}
        -\mathscr D\widetilde{\mathcal U}
        +O(\mathfrak Y)\widetilde{\mathcal U}.                   \tag{65}
\]
这里及以下取
\[
 \begin{split}
 \mathfrak Y=&(\widetilde{\mathcal U},\
          e^{-2\lambda}\chi,e^{-2\lambda}\underline\chi,\
          r C,r\underline C,\ r A,r B,\ X,\lambda,\
          \Lambda_s,P_s,H_s\ (0\le s\le1)).
 \end{split}
\]
\(O(\mathfrak Y)\) 指这些变量和有界 \(s\) 积分的光滑函数，消失于零，允许有界因子 \(r\)。验证 (65) 可直接使用 §5.2 的散度计算：新标架在伸缩方向的联络已由 (63)(64) 给出，所有法向与角向混合的单位联络乘 \(\Omega\) 是 \(\chi_\pm,\Omega C_\pm\) 的线性组合乘 \(e^{\pm\sigma}\) 的幂，不含 \(d\sigma\)。角向旋转全归入 \(\mathcal D\)；\(T_0\log r=-\cosh\sigma,\ T_3\log r=\sinh\sigma\)。在 \(\mathfrak Y=0\) 的基准项仍是 (32)。注意若在 (65) 中直接对 \(e^{\pm\sigma}\) 作高阶微分，可能使时间导数的高阶乘积失去控制。下段采用不同的求导次序。

其余未知量中，\(e^{-2\lambda}\chi_\pm\) 沿 \(L,N\) 的阻尼为一，\(r C,r\underline C,r A,r B\) 沿各自 \(N,L,N,L\) 的阻尼均为 \(1/2\)。按 (30) 去掉角联络项后，右端是 \(\widetilde{\mathcal U}\) 的常系数线性组合（允许因子 \(r\)）加 \(O(\mathfrak Y^2)\)。因 \(N A,L B\) 有界，且角速度可积，晚内盘上 \(A,B=O(1+\tau)\)。故 \(r A,r B\) 已是小量。它们只用在 \(\mathcal D_3\Omega=\tfrac12 e^\lambda(rA-rB)\) 的交换系数，绝不以 \(A,B\) 未缩放形式估计高阶交换误差。

### 7.3　先用 Bianchi 约束微分，再恢复对称形式

这里有两个容易混淆的地方。若将 (65) 除以时间矩阵后直接微分，出现 \(\mathsf Z\sigma\,\mathcal D_3\widetilde{\mathcal U}\)，其中 \(\mathsf Z\sigma\) 并无小量。若仅在 (65) 上作标准能量而不另乘权，时间矩阵的导数也可能过大。以下分别处理。

记 \(V=\widetilde{\mathcal U},\ C_*=\mathscr C_3,\ c=\cosh\sigma,\ s_0=\sinh\sigma\)，
\[
      S_*=c I+s_0 C_*,\qquad B_*=s_0 I+c C_* .
\]
则 (65) 左端时间、轴向主部为 \(S_*\mathcal D_0-B_*\mathcal D_3\)。令 \(\Pi\) 为抽取每个电磁矩阵的 \(3j\) 槽 \(j=1,2,3\) 的线性映射。\(C_*\) 在 \(\ker\Pi\) 上平方为恒等：轴向旋度在横向无迹块上就是二维直角旋转，电磁耦合两次的负号抵消。\(C_*\) 对称并保持 \(\ker\Pi\)，\(S_*\) 一致可逆。

在同一标架中，Bianchi 的两个散度约束给
\[
      \Pi(-s_0\mathcal D_0+c\mathcal D_3)V
           =\Omega\mathcal A_i D_i V+\mathcal B(\mathfrak Y)V .
\]
确实取 \(\tilde\nabla^\mu R_{\mu 0 0 j}=0\) 及其对偶（标号在新标架），时间导数的曲率槽恒零，三个剩余导数恰为电磁部的空间散度。联络与缩放项同 (65) 的核对；\(\mathcal B(0)\) 不必为零。用 (65) 消去 \(\mathcal D_0\)，因 \(cI-s_0 S_*^{-1}B_*=S_*^{-1}\)，在 \((\ker\Pi)^\perp\) 上得到
\[
      \Pi\mathcal D_3 V
          =\Omega\mathcal G_i(\sigma)D_i V+\mathcal B_1(\mathfrak Y)V.
\]
再用 \(S_*^{-1}B_*-C_*=s_0 S_*^{-1}(I-C_*^2)\)，右端只需刚才的轴向导数槽。故得到适于微分的配对
\[
 \begin{split}
   (\mathcal D_0-C_*\mathcal D_3)V
       &=\Omega\mathcal G'_i(\sigma)D_i V
                          -\mathscr D V+O(\mathfrak Y)V,\\
   \Pi\mathcal D_3 V
       &=\Omega\mathcal G_i(\sigma)D_i V+\mathcal B_1(\mathfrak Y)V.
 \end{split}                                                       \tag{66}
\]
所有矩阵是角正交变换等变的光滑代数算子。两行相对 (65) 和约束的变换可逆。

现在 \(\mathsf Z\) 作用于主系数时，\(\mathsf Z(\Omega\mathcal G)\)、\(\mathsf Z(\Omega\mathcal G')\) 都是 \(O(\mathfrak Y)\)，其中并无 \(r^{-1}\)。对角向用 (64) 的 \(r D\sigma\)，对轴向用
\[
     rD_3\sigma
       =r(A+B)/2-2r(\lambda-\Lambda_1)-r N X .
\]
所以对 (66) 作 \(\mathsf Z^m\) 后，主部与 (66) 一样，所有交换误差均可按下段估计。然后在**已经微分**的两行上作同一代数逆变换，恢复对称主部 (65)；误差只乘一致有界矩阵，绝不再微分系数。即使第二行有不小的常系数零阶项，复原后 (65) 的零阶仍为 \(-\mathscr D+O(\mathfrak Y)\)。

能量以 \(e^\lambda S_*\) 为正时间矩阵。分部后系数导数
\[
  D_0(e^\lambda S_*)-D_3(e^\lambda B_*)
   =(I-C_*) L(e^{\lambda-\sigma})+(I+C_*)N(e^{\lambda+\sigma})
                         =O(\mathfrak Y)
\]
由 (64)。角向只微分 \(e^\lambda\Omega\)，也有 \(O(\mathfrak Y)\) 界。体积散度仍同 §6.1。于是 (32) 的非正增长在任意固定阶可用，完全不要求 \(A,B,w\) 小。

### 7.4　闭合带一个单位记忆的慢增长估计

记 \(m\ge 8\) 固定，仍用 §6.1 的收缩权 \(\varphi\)。各张量用 \(\mathsf Z\) 导数和角范数。设
\[
 \begin{split}
   a_m(H)&=\|\varphi^m\mathsf Z^m H\|_2,\quad
   a_m=\sup_{H\in\mathfrak Y}a_m(H),\\
   q_j&=\|\varphi^{j+1}\mathsf Z^j Q\|_{2m/(j+1)},\quad
   b_0=q_0^m/\delta^{m-1},\\
   \mathcal M&=\delta+a_m+q_{m-1}+b_0,\qquad
                      T=(\mathcal M/\delta)^{1/m}.
 \end{split}
\]
此处 \(q_0,b_0\) 是临时范数。分部时角联络度量相容，\(D\) 的分部不产生未缩放角联络，\(\mathcal D_3\) 只有已知散度。与 (51) 同样的递推得
\[
  \|\varphi^j\mathsf Z^j H\|_{2m/j}\le C\delta T^j,\quad
                   q_j\le C\delta T^{j+1}.                       \tag{67}
\]
第二式首末两项由定义，中间用 \(q_j^2\le C q_{j-1}(q_{j+1}+q_j)\)。都可在各 \(s\) 一致使用。

以每个 \(\mathsf Z\) 算一阶，每个 \(Q\) 本身再算一阶。按 (61)，对 (65) 经 (66) 的两行、各输运方程及 (62) 微分时，所有交换误差是总阶至多 \(m\) 的至少两个场的乘积，或它们乘有界的光滑函数。这里 (62) 只作 \(m-1\) 次微分。具体地，\([\mathcal D_L,D]\) 的曲率项含 \(D\chi\) 一阶，乘低一阶张量，\([D,\Omega D]\) 的曲率项含 \(e^\lambda Q\) 一阶，同样乘低一阶张量；\([\mathcal D_3,\Omega D]\) 还有上一段已经处理的 \(\mathcal D_3\Omega\)。\(\mathsf Z r=0\)。因 (67)，乘 \(\varphi^m\) 的误差 \(L^2\) 范数均至多 \(C\delta\mathcal M\)。在 (62) 的首层 \(q_0\) 估计中，非线性积用 \(\varphi\) 及 \(L^{2m}\)，至多 \(C\delta^2 T\)。

写 \(U_m=a_m(\widetilde{\mathcal U})\)，对 (65) 改用等价的 \(e^\lambda S_*\) 能量范数。于是各能量估计依次为：

* \(U_m'\le C\delta\mathcal M\)。
* 压缩的两剪切、两 \(r C_\pm\) 和 \(r A,r B\) 各自的 \(a_m\) 导数至多 \(C U_m+C\delta\mathcal M\)。
* \(q_{m-1}'+c q_{m-1}\le C U_m+C\delta\mathcal M\)。而
\[
        q_0'+c q_0
            \le C\delta^{1-1/m}(U_m+\delta)^{1/m}+C\delta^2 T .
\]
后一式对 (62) 的线性源只将 (67) 用于 \(\widetilde{\mathcal U}\) 本身，故右端第一项只需 \(U_m+\delta\)。乘 \(m q_0^{m-1}/\delta^{m-1}\) 并用 Young，得
\(b_0'+c' b_0\le C(U_m+\delta)+C\delta\mathcal M\)。
* 对 \(\Lambda_s,P_s,H_s\) 的 \(a_m\) 沿 \(\partial_s+\tfrac12\partial_\tau\) 积分，交换误差如上。\(P_s\) 的起值由 \(r C_\pm\) 给出，\(H_s\) 的线性源只来自 \(U_m\)。特别
\[
 \begin{split}
 a_m(\Lambda_s)(\tau)&\le a_m(\lambda)(\tau-s/2)+
           C\delta\sup_{[\tau-1/2,\tau]}\mathcal M,\\
 a_m(P_s)(\tau)&\le C\sup_{[\tau-1/2,\tau]}(a_m(rC)+a_m(r\underline C))
                + C\delta\sup_{[\tau-1/2,\tau]}\mathcal M,\\
 a_m(H_s)(\tau)&\le C\sup_{[\tau-1/2,\tau]}(U_m+\delta\mathcal M).
 \end{split}                                                       \tag{68}
\]
第一行起值项的系数特意写成一，散度小量直接计入右边最后项。权沿 \(L\) 不增加。
* \(a_m(X)'\le C\sup_s a_m(H_s)+C\delta\mathcal M\)。最后
\[
              a_m(\lambda)\le a_m(X)/2+\int_0^1a_m(\Lambda_s)\,ds .
\]
这是从定义得到的精确关系，避免对 \(A,B\) 本身的未缩放高阶估计作预设。

在任意固定有限时段从晚起层 \(\tau_0\) 到 \(\tau_1\)，用
\([f]=\sup_{\tau_0\le\tau\le\tau_1}e^{-\nu(\tau-\tau_0)} f(\tau)\)。
起层前一单位内的有限光滑范数计入 \(C_{\rm in}\)。先由以上前四项控制除 \(\lambda,\Lambda_s,X\) 以外所有方括号，至多为 \(C_{\nu,m}(C_{\rm in}+\delta[\mathcal M])\)。再估 \(X\)。对 \(\lambda\) 的最后关系代入 (68)，方括号右端仅多
\[
                        [a_m(\lambda)]\int_0^1 e^{-\nu s/2}\,ds.
\]
因系数严格小于一而可吸收。故同界对全部量成立，选 \(\delta\) 足够小，得 \([\mathcal M]\le C'_{\nu,m} C_{\rm in}\)，不依赖终层。取任意大的有限终层，即得这些变量的 (49) 型估计。这里 \(s\) 的积分始终只在已知的过去一段，不需未来高阶数据。

### 7.5　回到 H62 的入口

只须用固定 \(m\) 和充分小的 \(\nu\) 一次。取 \(m=10\)。以角协变微分作两次一阶 Sobolev，可对所有张量用度量连接的 Kato 不等式，得 \(\mathsf Z^j\mathfrak Y\) 至 \(m-2\) 阶的上界 \(C e^{\nu\tau}\)。从 \((\lambda,\sigma)\) 的界及代数恢复，特别得到
\(\chi,\underline\chi,r C,r\underline C,\mathcal U\)
及其协变正切导数至六阶的任意慢增长。这里“任意慢”指预定增长率后再选一次 (60) 的阈值，并非对一个固定阈值已知任意速率。

取任意光滑晚初层的周期角标架，沿 \(L\) 平移。未缩放 \(\Gamma\) 在该标架中满足
\[
             L\Gamma_{ijk}=D_j\chi_{ik}-D_k\chi_{ij}
                                           -\chi_{ip}\Gamma_{pjk}.
\]
故由 Gronwall 得 \(\Gamma\) 慢增长。\(w\) 由 (30) 得同界，因为 \(\Omega C_\pm\) 有界且 \(r\Gamma\) 指数小。\(A,B=O(1+\tau)\) 已说明。再用 \(Z=(e_i,D_3)\) 作普通标架导数至四阶，可归纳得到 \(Z^j(\Gamma,w,A,B)\) 及 \(Z^jY\) 的慢增长。具体归纳次序是，\(Z^j\) 作用于已控角张量的分量，仅需 \(j\) 阶协变正切导数和至 \(j-1\) 阶的 \(\Gamma,w\)。故先得 \(Z^j(D\chi,\chi,\underline\chi,r C,r\underline C,\mathcal U,\lambda)\)。再微分 \(\Gamma\) 方程，\([L,e_i]=-\chi_{ij}e_j,\ [L,D_3]=-a(C-\underline C)^i e_i\) 的顶阶系数小； \(Z^j\Gamma\) 只乘小量。接着沿 \(L,N\) 处理 \(Z^j w,Z^j B,Z^j A\)：\(w,B\) 的方程沿 \(L\)，微分右端时用已经得到的 \(Z^j\Gamma\)；\(A\) 沿 \(N\)，\([N,e_i]\) 中无导数的 \(w\) 旋转每一个顶阶角槽，合计关于所有导数次序的平方和为零。其余交换中 \(w\) 最多用 \(j-1\) 阶。顶阶向量沿线的增长系数至多 \(C_j\delta\)，有限次乘积和积分只把预选的 \(\nu+\delta\) 乘固定常数。故这些有限次估计可使增长率任意小。时间导数 \(D_0 ZY\) 同理由 (29)–(31) 恢复。

这样可以直接重复 §6.2 和 §6.3 的第一次衰减推导，无需假定 \(A,B,w\) 小。具体变化是后两项伸缩速度在 (54) 中至多增加任意慢增长的因子。\(y^+\) 仍用真空方程 \(N(y/a_0)=-y/a_0-|\underline\chi|^2/a_0\)，对 \(Ny\) 的截断配对中 \(B=O(1+\tau)\) 至多给多项式因子。对 \(B\) 的 \(L^2\) 小量仍由 \(D_3^2\lambda\) 和 (53) 给出。两挠率方程此时用 \(r C,r\underline C\) 而非 \(\Omega C,\Omega\underline C\)，阻尼恒在，\(w\) 是反对称。故 (56) 至少以指数 \(1/6\) 成立。普通首微分的插值与 (29) 再给 \(Y^\circ,ZY^\circ\) 衰减，\(E_\infty\) 有 \(C^1\) 极限。§6.3 的一次光滑近似旋转把 \(w\) 压到 H62 的阈值，其他场已衰减。至此满足 (47)，由 H62 得 (48)。证明完毕。

## 8　只余一个可能的聚焦支

**定理 H64。** 在 (45)(46) 的 H62 假设中，另取 \(\partial_R b\in L^2\)。给定任意固定 \(0<\alpha<1\)。若在一整圈内带
\[
 \limsup_{\tau\to\infty}\sup_{z,x}|\mathcal U|\le\delta_2,\qquad
  \lambda_{\min}(\underline\chi)\ge -1+\alpha
                            \quad\text{在所有充分晚的层}           \tag{69}
\]
其中 \(\delta_2>0\) 充分小可依赖 \(\alpha\)，则仍有 (48)。尤其若 \(\sup|\mathcal U|\to0\)，无局部 Killing 的弱周期管在每个内角盘必有深端 \(\underline\chi\) 最小特征值趋于 \(-1\) 的序列。第二个假设可换成足够晚层上每条 \(N\) 线的角流 Jacobian 在任意固定长段上不塌缩到相应指数率，详见下文。这里的 \(-1\) 是 (46) 的归一化，未缩放的物理膨胀率不作此解释。

### 8.1　两剪切的 Riccati 区间

沿各自 \(L,N\) 取平移的角标架，对 \(H=\chi/a_0,\underline\chi/a_0\) 有
\[
          \frac{dH}{ds}=-H-a_0 H^2+G,\qquad |G|\le C\delta_2.      \tag{70}
\]
\(s\) 是 \(L\) 或 \(N\) 的参数，\(d\tau/ds=1/2\)。任一有序特征值的绝对连续代表在几乎处处满足相应标量方程，误差上界相同，重根处用限制到重根空间的最小最大特征值即可。给定小 \(\varepsilon>0\)，先取 \(\delta_2\) 和 \(|a_0-1|\) 相比 \(\varepsilon\) 足够小。则在稍晚内盘，两矩阵的特征值均满足
\[
                        -1-\varepsilon\le h\le \varepsilon .
\]
上端越界向过去必在一个固定长度内爆大，下端越界向未来必在固定长度内爆大。每个所需的固定长度只与 \(\varepsilon\) 有关，因 \(\beta\to0\) 而角线段留在管内。相同论证中上端可另取比 \(\varepsilon\) 小任意固定倍。

对 \(L\) 支，若 \(h\le-\varepsilon\) 在任一晚点成立，则在该点以前的一个一致短段内 \(h\le-\varepsilon/2\)，因为 (70) 给统一导数界。另一特征值上界取 \(\varepsilon/8\)。这与
\(L\log\sqrt{\det\gamma}=\operatorname{tr}\chi\)
及 \(\gamma\) 至端的连续性矛盾，因 \(L\) 固定 \((v,x)\)。故 \(|\chi|\le C\varepsilon\)。对 \(N\) 支，由 (69) 得 \(h\ge-1+\alpha/2\)。若 \(h\le-\varepsilon\)，沿过去方向 \(h\) 以固定负速率下降至违反此界，因 (70) 在 \([-1+\alpha/2,-\varepsilon]\) 的正向右端有固定正下界。故也有 \(|\underline\chi|\le C\varepsilon\)。没有第二假设时，这一论证只能说若 \(h\le-\varepsilon\)，则其过去在固定时间后必靠近 \(-1\) 并可维持任意预定长的过去段，只要 \(\delta_2\) 取得相应地小。其间另一特征值至多 \(\varepsilon\)，角面积 Jacobian 的正向衰减至少为 \(e^{-(1-C\varepsilon)s}\)。

### 8.2　任意交替路径的角漂移

为由两剪切小量推出挠率小量，不能先假定 \(\beta=O(e^{-\tau})\)，这是待证推论。以下位移估计也适用于两剪切仅有常数上界的情形。取任意分段交替的 \(L,N\) 路径，参数 \(s\) 如 (70)；在单位 \(s\) 区间上 \(v\) 不减，\(dv/ds\) 是零或一，\(R(s)=R(0)e^{-s}\)。对固定交替时刻、固定初相 \(v\)，让初角 \(x\) 变动。路径的角流在每单位段上一致局部双 Lipschitz，常数与交替次数无关。确实在 \(L\) 段上角长度的变化由 \(\chi\) 控制，在 \(N\) 段上由 \(\underline\chi\) 控制，连续正定给与欧氏角长度的一致等价。开始先取较大留白，\(\beta=o(1)\) 足以处理单位段。

在起始深度 \(\rho=R(0)\) 的一个单位段上，角位移的 \(L^2\) 平方至多为
\[
 C\int_{\{s:\,N\ {\rm 段}\}}\int_x
         |\beta(R(s),v(s),x)|^2\,dx\,ds
 \le C\rho\int_{0<R<\rho}\int_{v,x}|\partial_R\beta|^2\,dx\,dv\,dR
 \le C\rho .
\]
第一步是各中间时刻的角流换元，第二步用 \(\beta(0)=0\) 的径向 Cauchy–Schwarz，且 \(N\) 段在 \(v\) 中只覆盖至多一个单位长度，重数按周期有界。二维角位移有统一 Lipschitz 界，所以一致上界为 \(C\rho^{1/4}\)，单位段累加仍不超过 \(C'\rho^{1/4}\)。对从晚点倒退至一个固定晚层的路径一样，取该固定晚层的深度作右端。每个单位段先用 \(o(1)\) 取得局部估计，再用累加界保证能在留白内重复，故没有循环使用域包含。界对所有分段选择成立，有限次交替即足下步。

### 8.3　挠率阻尼

\(r\underline C,r C\) 沿 \(L,N\) 以角投影平移标架读取 (30)，有
\[
    \frac{d}{ds}|r C_\pm|\le-\tfrac12 |r C_\pm|
                  +C\varepsilon(|r C|+|r\underline C|)+C\delta_2 .
\]
这里 \(r\) 同 §7，\(\chi,\underline\chi\) 已由 §8.1 压小，角转速无贡献。由 §8.2，从晚内点倒到固定晚层的全部交替路径均在已知的较大内盘内。沿特征积分取所有可达点的上确界，或逐次代入两个标量不等式，得到
\[
         |r C|+|r\underline C|\le
                 C_{\rm in}\exp[-(1-4C\varepsilon)(\tau-\tau_{\rm in})]
                                     +C'\delta_2 .
\]
逐次代入的余项在每个有限时段由光滑有界和迭代单形体积的阶乘趋零。先选 \(\varepsilon\) 适合 H63 的阈值，再选 \(\delta_2\) 适合 \(\varepsilon,\alpha\)，即得 (60)，证毕。

**仍未排除的聚焦。** 若 \(\mathcal U\to0\) 一致，但没有 (69) 的下界，(70) 允许最小特征值在 \(-1\) 附近维持长时段；这会把角标签面积压小。§8.2 表明相应的 \(N\) 线总角位移趋零，同时并不推出相邻标签的雅可比下界。此处不能把弱延拓中的 \(W^{1,2}\) 直接当成逐线导数的界。§8 的一个后续问题是，这种快速压缩的标签能否在所有初相 \(v\) 合在一起时覆盖一个完整角盘。只排除固定单相上正测度的末像并不足以选出所需的整圈内盘。

## 9　非对称一阶方向的散射检验

回到 H61 的光滑背景，去掉 (37) 中指定主导方向的要求。以下结论用正层 \(\tau=0\) 的初值读取，参数族只须在这个固定层可微，导数的范数按足够高的有限阶取。不能把这里的方向泛型直接改写为原题的数据泛型。

**命题 H65。** 对任意经过 H61 背景的可微非对称约束数据路径，其正层切向量 \(\dot d\) 决定两个线性、连续的横向无迹轮廓
\[
                    W_\pm[\dot d](x,\varphi),\qquad
                  \varphi\bmod\ \text{圆周长}.
\]
若二者对几乎每个内角点 \(x\) 都不恒为零（允许在相位中取零），则对 H60 所取初相盒及任意预定的小体积损失，所有充分小的非零参数上，余下部分都有 (19) 的有限见证。只要求路径在固定正层是 \(C^{n+4}\) 意义可微，\(n\ge7\)。若 \(\dot d_0\) 是 H59 的族的切向量，对每个 \(\dot d\)，直线
\(\dot d+a\dot d_0,\ a\in\mathbb R\)
中至多可数个 \(a\) 不满足上面的轮廓条件。这里只对能实现这些切向量的实际路径作结论。

**证明。** 用 (35) 从 \(\dot d\) 读出规范初差，线性化 (29)–(31)，在固定内盘求解。若 \(U\) 表 \(\dot{\mathcal U}\)，其他以点表示，则
\[
 \begin{array}{c}
 \|U\|_{n+1}+\|\dot F\|_{n+1}+\|\dot\beta\|_{n+1}\le C,\qquad
 \|(\dot J,\dot E)\|_{n+1}\le C(1+\tau),\qquad
 \|\dot\lambda\|_{n+1}\le C(1+\tau)^2,\\[2mm]
   (\partial_\tau-\mathscr C_3\partial_z+\mathscr D)U=G,\qquad
                   \|G\|_n\le C r^{1/2}(1+\tau)^2 .             \tag{71}
 \end{array}
\]
第一行由 (39)(40) 的线性版本，去掉 (39) 的 \(q^2\) 项，常数随固定正层的初差线性。取 \(C_1=0\) 的缩盘，线性化主部正是背景。对 \(\rho_*\) 取小，带 \(r^{1/2}\) 的多项式积分任意小，故闭合与 \(T\) 无关。第二行把背景 \(r E,\beta\) 主部留在 \(G\) 中，故多用一阶。

\(\mathscr C_3,\mathscr D\) 交换。具体按横向无迹、混合 \(3i\)、轴对称无迹三块分解，\(\mathscr C_3\) 各自保持，\(\mathscr D\) 分别为 \(0,3/2,2\)。在第一块上 \(\mathscr C_3^2=I\)。故在每个再小固定盘
\[
         U(\tau,x,z)=W_+(x,z+\tau)+W_-(x,z-\tau)
                                      +O_{H^n}(e^{-\tau/3}),       \tag{72}
\]
其中 \(W_\pm\) 属于第一块内的 \(\mathscr C_3=\pm1\) 空间。式 (72) 由对每个常矩阵谱投影沿相应的恒速圆平移积分，轮廓就是初值投影加 \(G\) 投影的相反平移积分。余两块有正阻尼。两个轮廓对正层切向量线性连续。

说明在 \(T=4\log(1/p)+C_0\) 的联合极限中为何仍可用这个线性式。对一般的可微路径同样有 (38) 后三项及 \(\|\delta\mathcal U\|_{n+1}\le C p\)，把 (39) 中的 \(V\) 取零并将右侧初值改为 \(C_{\rm in}p\) 即可。对实际差减去参数乘线性解，主部仍取实际主部。余差初值 \(o(p)\)，右端除原线性型的误差外，新增项在 \(H^n\) 中有 \(C p^2(1+\tau)^k\) 界，某固定 \(k\) 足够。原因是主系数差乘已知的一阶线性解导数，以及光滑低阶系数的二阶差，(71) 多备的一阶正好够用。取
\(p'=\|\text{初始余差}\|_n+p^2(1+T)^{k+4}=o(p)\)，
以 \(p'\) 替换右端振幅，在系数中仍用 \(C p(1+\tau)^2\)，同 (39)(40) 的积分给
\[
        \sup_{\tau\le T}
            \|\mathcal U-\mathcal U_{\rm b}-\epsilon U\|_n=o(p).
                                                                    \tag{73}
\]
所有固定内盘都先留出 \(O(pT)\) 额外侧壁余量。这里没有对参数路径假设二阶可微。

对于 \(k_\pm=e_0\pm e_3\)，在第一块上代入真空代数式，\(\mathcal R[U](k_+,i,k_+,j)\) 仅取 \(\mathscr C_3=+1\) 的分量且在该分量上为单射，\(k_-\) 同取负号。也可从平直主部的 Bianchi 直接核对符号：\(z+\tau\) 的横向波的协方向为 \(d\tau+dz\)，其同向平方在 \(k_+\) 上非零而在 \(k_-\) 上为零。具体将纯横向无迹对称 \(S\) 与 \(q=d\tau\pm dz\) 组成曲率 \(\sum S_{ij}(q\wedge dx^i)\otimes(q\wedge dx^j)\)，它满足真空代数式、沿 \(q\) 的主符号散度零，也满足主符号微分 Bianchi。电部为 \(S\)，故恰张成对应的二维实谱空间，缩并 \(k_\pm\) 正好得 \(4S\)。

背景测地线以初相编号，由 (41) 的 \(z\) 不变性 \(m\) 恒定。在 \(|m|\ge m_0\) 的盒内，背景 Hamiltonian 是 \(|m|+O(r^2)\)，含任意固定阶的相变量导数（动量沿线有界）。故沿线
\[
   (x,z-\operatorname{sgn}(m)\tau,\xi,m)
       \longrightarrow (x_\infty,\varphi_\infty,\xi_\infty,m)
\]
在初相上光滑，极限微分可逆。确实减平移后是导数可积的光滑常微分，微分和逆微分同受 Gronwall 控制。故 \(x_\infty\) 是下沉，角零测集的初相原像为零测。对实际扰动，(38)(41) 给同一移相后的向量场和背景之差 \(O(p(1+\tau)^2)\) 于较晚层，\(|m|\ge m_0/2\) 有余量；较早固定段用通常连续依赖。故到 \(T\) 的后部任一固定长度带，实际角标与 \(x_\infty\) 一致相差 \(o(1)\)，
\(z'=\operatorname{sgn}(m)+o(1)\)。

去掉预定小份额后可取常数 \(c>0\)，使两轮廓在 \(x_\infty\) 的全周期最大值都超过 \(2c\)。在长过一个周期的固定末带内，相应的 \(z\pm\tau\) 以绝对速度 \(2+o(1)\) 扫过全圈，故每条被保留的线都遇到正确轮廓的下界 \(c\)。取 \(C_0\) 足够大给两侧留白，由 (72)(73) 与 (42)–(44) 得 (19)。若原盒允许 \(m=0\)，先按 §4 去掉小薄片。

最后，(36)(71) 给 \(W_\pm[\dot d_0]\) 与 \(V\) 的横向两投影之差在 \(C^0\) 为 \(O(\rho_*^{1/2} L_*)\)，两者在内角盘都一致不消失，因 \(\rho_*\) 可先取小。对每个 \(x\) 和每个符号，至多一个实数 \(a\) 可使 \(W_\pm[\dot d]+aW_\pm[\dot d_0]\) 在该 \(x\) 的整圈恒零。各 \(a\) 的例外角集因此两两不交，对每个符号至多可数个有正测度。证毕。

### 9.1　正层 AF 切空间上的实现

**推论 H66。** 在 H59 的原 AF 晚 Cauchy 面上，取所有光滑且满足原小 \(o\) 权的线性化约束解，赋原权的全阶拓扑。H65 的轮廓条件在此线性空间中含稠密 \(G_\delta\)，而且每一个切向量均由真实约束数据路径实现。这里的拓扑是**固定晚片、固定背景的切空间**。把这些路径带回原片由 H59 的紧变形方法给真实数据路径；这并不把切空间范畴结论推成 \(X\) 中的稠密 \(G_\delta\)。

证明如下。H57 对 H59 的精确正层族作全局光滑修正，切向量即给 H65 所需 \(\dot d_0\) 在该线性空间中的实现。反之，对任意该空间的 \(Y\) 先取 \(d+sY\)。约束的残差是一阶消去后的二阶量，在端上逐阶为
\(O(s^2 r_{\rm AF}^{-2-2\sigma-j})\)
（这里 \(r_{\rm AF}\) 是端坐标半径，\(\sigma\) 为题设权）。因 \(2\sigma>1>\beta\)，这在 §2.1 的快权源空间中为 \(O(s^2)\)。用同一增广全局隐函数逆修正，修正量在快权中为 \(O(s^2)\)。逐阶缩放内估计同 (14)，给出光滑、在需要的任意有限阶可微的真空路径，切向量正好为 \(Y\)。若只给 \(Y\) 而无事先 AF 可微路径亦可如此做。

对固定内闭盘，用连续映射 \(Y\mapsto f_\pm(Y,x)=\max_\varphi |W_\pm[Y](x,\varphi)|\)。集合
\[
 \bigcap_{k\ge1}\ \bigcup_{j\ge1}
    \left\{Y:\ \int \max(1-j f_\pm(Y,x),0)\,dx<1/k\right\}
\]
恰为零集测度为零的条件，是 \(G_\delta\)。由 H65 的直线结论，两符号的交在每个切向量的每个邻域内都有点。固定一个严格内盘即可，对可数穷竭同样可用直线的可数例外集之并。证毕。

## 10　交接和止点

按 05:49:10 UTC 起的自然时间记录，06:48:28 UTC 已写完 H56–H66，末段复核及收卷计入本轮，读数间隔全计，无另加补时。建议续接如下。

1. 若要从圆管做真实有限扰动，先看 H57 的 (11)–(14)。它只用全局约束逆和紧带投影逆，允许外端变化，独立于圆管。H56–H59 给任意光滑非退化驻定圆管的精确扰动中心，晚片嵌入仍是条件。H60 是不依赖双零长时系统的备份。H61、H65 只用正层的可微读数与有限深度的观察，分别给固定比例的非对称开锥及几乎每个一阶方向的轮廓试验，H66 的范畴结论只在固定切空间中。
2. 若要从弱延拓排除出口，优先看 H64 (69)。证明依次用 H63、H62，两者不依赖 H56–H61 的扰动结论，仅共用 (27)–(32) 的标架计算。新用的核心等式是 (61)–(66)：角投影消去转速，内禀角曲率只计低一阶，法向伸缩用一个单位的过去积分消去，先用 Bianchi 散度约束去掉变系数的轴向微分，交换后再恢复对称能量。若要在非回归端尝试此法，需另处理轴向侧壁的长时通量，现稿始终使用整圈。
3. 最具体的下一缺口是 (69) 第二项。在 \(\sup|\mathcal U|\to0\) 时，若无 Killing，必须能找到长期持续最小特征值接近 \(-1\) 的初相。由 §8.2，从固定晚层出发的 \(N\) 角流有一致连续的末映射。对固定初相，持续这种收缩的标签的末像可用 Jacobian 控制，但让初相跑遍整圈会多出一个维度。可考虑联合 \(N A\) 的负 \(a|C|^2\) 项、\(L\underline C\) 的小剪切系数与径向 \(W^{1,2}\)，控制末映射对相位的混合二维面积。现有估计还不足以从这类混合面积直接推出三维标签临界像为零测，需要另一个结构论证。更一般地，(45) 的整圈坐标及 (69) 第一项都未从原题推出。
4. 本稿未建成开放的稳定弱延拓反例，也没有把光滑圆管中的特定坏出口等同于禁止所有其他出口。正反两面均未完成原题。若对 H63 复核，尤其注意 (66) 的先后次序与 (68) 第一行的系数一；仅对未经处理的双曲方程作统一 Gronwall 不足以给 (56)。
