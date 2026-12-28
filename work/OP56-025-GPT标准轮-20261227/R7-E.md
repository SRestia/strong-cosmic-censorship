# R7 E　首点的曲率能量能否在弱极限中闭合

UTC 08:06:47 收题，08:09:11 转本轮主攻，预计 09:09:11 交接，按自然经过。沿用席位说明和 R1 的一般 AF 及双向原题。R6-E 在每一首点得到曲率的临界或微超临界集中候选。本轮考虑其余量是否能从时间演化而非单片导数给出。

## 1　问题的能量形式

用 \(\eta\) 表平直度量，\(W\) 为真空 Weyl 曲率的自对偶表示，\(Q\) 为 Bel–Robinson 张量。T 极大叶未来单位法向，k 为第二基本形式。R6-E 用过 [KRS §11.2](https://arxiv.org/pdf/1204.1767#page=77) 的绝对值三线性。现在面对的是另一项：在低阶量趋零但高频曲率能量仅有界时，
\[
           \int k^{ij} Q_{ijTT}\,dV_g\stackrel{?}{\longrightarrow}0 .
                                                              \tag{1}
\]
R1-E E4 的证明候选有不少变标架、奇异投影与多尺度账本。即使 (1) 成立也不直接排除非零的自由曲率输运。关键是能否把局部能量级的改善连到紧过去内的时间步进。先尝试把角向分离与相量同题处理，再检验低阶小性和跨尺度的量词。



### 1.1　替代变角宽正规形的想法

KRS 对 \(kQ\) 的估计先将 k 作波参数表示，改写为沿光学叶的 \(L^2\) 相位振幅乘 \(R\cdot L\) 乘另一份 R。靠近共振方向时，把**只一份** R 按空间角帽投影，另一份保留真实的 \(R\cdot L\)。在角度积分里第一份的平方平均将给正的小幂。远离共振方向时，把该份 R 的投影用作带通 Bianchi 场。它在给定光学叶上不缺失最坏的曲率分量，因为投影本身与叶方向分离。于是可以只在波相位的导数上冻结系数，另用一份投影的远角流量付误差。高光学频率的分部只用固定张角，低光学频率则先减去时空光滑平均以利用原 k 的小性。以下检验这一方案，特别是振幅归一化、相位的时间端和交换子。

### 1.2　记号及所需输入

在固定时空盒内用标架 \(e_0=T,\ e_i=E_i^a\partial_a\)，\(e_0=n^{-1}(\partial_t+V^a\partial_a)\)。光滑序列低端趋于平直，标架趋于常标架。\(W_{ij}\) 为复对称无迹矩阵，以第一指标记 Bianchi 传播，
\[
         e_0 W=i\operatorname{curl}W+G,\qquad
                        e_i W_{ia}=D_a .                        \tag{2}
\]
反符号只需交换共轭。本文以 \(\|G,D\|_{L^2_{t,x}}\lesssim1\) 作输入。对空间标架频率 \(p=E(x,t)\xi\)，写 \(P_m=\operatorname{Op}(m(p))\) 为左量子化，低频必要时截去。假设
\[
 \|W\|_{L^\infty_tL^2_x}\lesssim1,\qquad
 \|\Delta_\mu W\|_{L^4_{t,x}}\lesssim \mu^{1/2},\qquad
              \|[e_\alpha,P_m]W\|_2\lesssim \|m\|_{S^0_K},        \tag{3}
\]
其中 \(S^0_K\) 取固定有限阶的零次经典乘子半范数，包含任意统一平滑的径向截断。\(\Delta_\mu\) 为坐标 Littlewood–Paley 分解。标架系数空间导数在 \(L^\infty_tL^6_x\)，散度在 \(L^2_tL^\infty_x\)。在应用处还用到 (3) 第二项的二进平方和，即右侧可乘一列有界于 \(\ell^2\) 的系数。所需输入与 R1-E §§3、4.5 有重合，后面单独检验。局部测试在内域作，可按 R1-E 的内外截断处理，或先取全空间。以下的符号允许再乘固定光滑时空函数；对有外参数的余项只要半范数一致。

将 [KRS §11.2](https://arxiv.org/pdf/1204.1767#page=78) 中 k 的主部写成带有下列因子的积分（有限张量指标及实部省略）：
\[
             \int_{\mathbb S^2} f_\omega(u_\omega)\,
                         e_a u_\omega\,d\omega,\qquad
          e_\alpha u_\omega=b_\omega^{-1}(-1,N_\omega).
                                                               \tag{4}
\]
这里 \(a=1,2,3\)，\(N_\omega\)为空间单位向量。\(b,b^{-1}\) 一致有界。每个表达式允许对 Duhamel 起始时刻或参数标签作外积分，\(\|f_\omega\|_{L^2_{u,\omega}}\lesssim1\) 按外积分求和。光学波 λ 频带的空间时间导数表达式 (4) 应有 \(L^4\lesssim\lambda^{-1/2}\|f_\lambda\|_2\)。光学真空面有 \(R\cdot L\) 的曲率流量界，\(L=e_0+N^ie_i\)，而 \(\omega\mapsto N_\omega\) 分布密度有统一上界。时间函数的符号选定在 (4)。若 KRS 所用正负相位之一以相反的时间定向归一，可用 \(-u,-f(-\cdot)\) 转为 (4)。

不假设 b 的导数一致有界。主要依赖于 \(N_\omega\) 在时间窗内部按时空一致等度连续，这可由光学零超曲面几何得到。若度量有一致 \(C^\alpha\) 模，过点的零线能向两侧各走固定坐标时长，在尺度 l 上初斜率与弦斜率相差 \(O(l^{\alpha/2})\)，按 R6-E §4 的双侧弦估计。用两侧端点作该零面的上、下支撑，得该面在切平面半径 r 处高度误差 \(O(r^{1+\beta})\) 某 \(\beta>0\)。例如取支撑段长 \(r^{1-\alpha/4}\)，锥振幅误差 \(O(l^{1+\alpha})\)，线段偏角 \(O(l^{\alpha/2})\) 乘 r，加上欧氏圆锥弯曲误差 \(O(r^2/l)\)。于是截面斜率一致 Hölder。相邻光学面由 \(|du|\lesssim1\)、\(-u_t\ge c\) 在相邻点处图高差 \(O(r)\)，对已有斜率模作差商插值又得邻面间的一致 Hölder 模。因此固定去除上下时间边缘即可平滑 N 到任意给定精度。也可在全时长上仅对远离源时刻的小段用此论证，时间端误差按绝对通量控制。

## 2　投影到远角后，真实光学面的曲率迹没有缺分量

### 2.1　纵向余项

空间频率 \(\mu\) 上的 \(\Pi_0(p)=p\otimes p/|p|^2\) 投影（第一指标）满足
\[
        \|P_{\Pi_0 m_\mu}W\|_{L^2_{t,x}}\lesssim\mu^{-2/3},
\qquad \|\partial_xP_{\Pi_0 m_\mu}W\|_{L^2_{t,x}}\lesssim\mu^{1/3},
                                                               \tag{5}
\]
对固定阶半范数界的带通乘子成立。第一式用
\(P_{p_i m_\mu/|p|^2} e_j W_{ja}\)
和 (3) 交换，余下 e 导左符号系数至多付
\(C\mu^{-1}\|\partial E\|_{L^\infty L^6}\|\Delta_{\sim\mu}W\|_{L^2L^3}\)，
后一 W 范数由 \(L^\infty L^2,L^4\) 插值为 \(O(\mu^{1/3})\)。第二式用相同推导多乘一个 \(\xi\)，和一次左符号的显式空间导。变标架单块乘子 \(L^p\) 界可对固定坐标频带光滑展开。故对所有 \(1/2<s<2/3\)，纵向部分在 \(L^2_tH^s_x\) 一致有界，且高频尾部一致小。因而在每 t 的任意统一 Lipschitz 二维图上取迹，再对 t 积分，仍有界。空间低频 \(\lesssim1\) 的部分直接用 Bernstein。这里 (3) 的交换子是在 \(\mu\) 上一致的零阶估计，不必在角宽趋零时保持这个常数。

### 2.2　远角估计

固定一个角距 d 和固定小空间角帽，帽中方向 p 与 \(\pm N_\omega\) 相距 \(\ge d\) 的地方称远区，允许略缩。设 \(m(p)\) 支在此帽。结论为
\[
       \sup_{\omega,u}\|\mathbf1_{\rm 远区}P_m W\|_{L^2(H_u^\omega)}
                             \le C_{m,d} .                    \tag{6}
\]
在这里只要求预先固定的角宽。用 (2)、(3) 对各 \(U=P_mW\) 作复 Maxwell 能量恒等式，右侧由 L² 源项、标架散度及 \(L^\infty L^2\) 界控制。常数依赖有限阶符号范数。故在光学叶可控 Maxwell 正通量，即
\(\|\mathcal L_N U\|_{L^2(H_u)}\le C_m\)，其中 \(\mathcal L_N\) 是第一指标上的代数映射，核是沿 N 传播的复横向圆偏振线。可直接把能量二次型写为 \(I\pm J(N)\)，\(J(v)=iv\times\)。其核在 \(N^\perp_{\mathbb C}\) 上且为复直线，正平方根或矩阵本身皆可用。

在远区冻结 N 为 \(N_*\)，对任意实单位 p 与 \(\pm N_*\) 分离，线性测试
\[
                   Z\mapsto (\mathcal L_{N_*}Z,\ p\cdot Z)
\]
单射，因为实 p 不与该复圆偏振线正交。可取系数光滑的左逆。把该逆乘进 m 后得到 \(P_mW\) 由有限个
\(\mathcal L_{N_*}P_{m'}W\) 及纵向项组成，后者用 (5)。要在实际叶上允许 N 变化，可取算子值符号的有限阶 \(S^0_K\) 单位球，在 \(|N-N_*|\le\zeta\) 上以
\[
         S=\sup_{\|m\|_{S^0_K}\le1}
                  \|\mathbf1_{|N-N_*|\le\zeta}P_m W\|_{L^2(H_u)}
\]
表示，支集限于原固定帽。每个固定光滑解上截去高频后 S 有限；上述运算不扩大径向、角向支集，故也可只在有限频率做。左逆给 \(S\le C_d+C_d\zeta S\)。选 \(\zeta\) 足够小，有限个 \(N_*\) 覆盖并放开高频即证 (6)。这个论证没有对光学叶的斜率求导。



## 3　主改进。以约束补足一阶正规形，免去光学频率分解

本节推导后发现 §2.2 的远角迹甚至**不必使用**。诀窍是把第二份 W 连同它的散度方程一起对偶。余下的误差仍消去光学方向上的坏分量，故只需原始 KRS 曲率流量。§2.2 保留作另一项结论。

### 3.1　代数

用 \(J(p)=ip\times\)，Hermitian，\(\Pi_\pm(p)\) 为其 \(\pm|p|\) 特征线投影。普通复矩阵转置记为 t，双线性配对不加共轭。每个第二指标单独视为 Maxwell 的列，约定 (2) 的符号。在 \(e_\alpha u=b^{-1}(-1,N)\) 上，W 的坏列为 \(J(N)w=-w\)，\(\bar W\) 则为 \(J(N)\bar w=+\bar w\)。写
\[
           \mathscr L_N w=(I-\Pi_-(N))w .
\]
则在光学面有统一的 \(\|\mathscr L_N W\|_{L^2(H_u)}\) 界，因正 Maxwell 能量流为
\(|W|^2+W^*J(N)W\) 按列求和，两个二次型等价。可用 (2) 直接得此界，不需二阶曲率导数。也可就 (11.11) 使用 Bel–Robinson 流量。

在 (4) 里含
\(\epsilon_{i\ell m}N_\ell Q_{ijTT}\)。以实波或取实部，按列 \(w=W_{\cdot a}\) 表成有限个
\[
                    (A(N)w)^t\bar w,\qquad
            \Pi_-(N) A(N)=0                                  \tag{7}
\]
的实部，矩阵 A 光滑。确实 \(Q_{ijTT}\) 的空间部分为
\(\sum_a(\delta_{ij}|w|^2-w_i\bar w_j-w_j\bar w_i)\)（容许共同常数）。两列因子同时在坏部分时只剩 \(N_iN_j\) 乘标量，故被 \(\epsilon N\) 消去。其余项在需要时取共轭交换，使第二因子为好部分。由于 \((I-\Pi_+(N))^t=I-\Pi_-(N)\)，得 (7)。特别任何满足 (7) 的误差 D 也有
\[
               |(Dw)^t\bar w|\le |Dw|\,|\mathscr L_N w| .
\]
也允许第一因子是另一个投影列。

取固定远角 \(|\widehat p\pm N|\ge d\)，输入螺旋度 \(s=\pm1\) 的线。求零阶符号 m、l（分别列、标量，关于输入线性）满足
\[
 \begin{split}
         (s|p|I-J(p))m+p\,l&=0,\\
           -(I+J(N))m+N\,l&=A(N)w_s .                           \tag{8}
 \end{split}
\]
首式通解 \(m=\xi v_s(p)+\beta\widehat p,\ l=-s\beta\)，其中 \(v_s(p)\) 为该特征线的单位基。次式左侧自动在 \(\Pi_+(N)\oplus\Pi_0(N)\)，与右侧匹配。其系数矩阵可取 \(p/|p|=(0,0,1),\,N=(\sin\theta,0,\cos\theta)\)，
\(v_s(p)=(1,is,0)/\sqrt2,\ v_+(N)=(\cos\theta,i,-\sin\theta)/\sqrt2\)。投到 \(v_+(N),N\) 得
\[
    \begin{pmatrix}
       -(\cos\theta+s)&\sqrt2\sin\theta\\
       -\sin\theta/\sqrt2&-(\cos\theta+s)
    \end{pmatrix}.
\]
行列式 \(2(1+s\cos\theta)\)，远区有统一下界。故 (8) 的解在远区是平滑、齐次零阶的矩阵和行向量。基的选择不影响解。

**两点。** 第一，不用在符号中出现任何光学频率 λ、比率 \(\lambda/|p|\) 或未知光学 lapse b。第二，次式左边对任意 m,l 和任意单位 N 都在所需子空间。故即使 m,l 以平滑近似 \(N_*\) 冻结，次式残差在真实 N 下仍杀掉全部坏列。这比单纯估计符号大小重要。

### 3.2　光学波的时空平滑差

暂在全空间固定有界时段作估计，或内盒紧支光滑测试。假设标架和系数随序列一致趋于常系数，\(\|W\|_{L^\infty L^2}\) 有界。记 \(H_u^h\) 为 \(u(x+h)=u\) 的叶，x 此处为四维变量，h 在半径 \(\delta\) 球内。用紧支非负光滑平均核 \(\rho_\delta(h)\)。则对固定 \(\delta>0\)，
\[
    \int \rho_\delta(h)\int_{H_v^h}
      |\mathscr L_{N(x+h)} W(x)|^2\,d\sigma_h\,dh\le C+o_{j,\delta}(1)
                                                              \tag{9}
\]
一致于 v 和角度。\(d\sigma_h\) 取任一与坐标图面积一致等价的密度。j 先趋无穷，C 不依赖 \(\delta\)。证明用 (2) 的 Maxwell 正能量在 \(u(x+h)\) 的一侧作散度。真通量的协向量取 \(e_\alpha(x)u(x+h)\)，与 \(b(x+h)^{-1}(-1,N(x+h))\) 相差 \(o_j(1)\) 一致，因各系数趋常。故误差至多
\(o_j(1)\int_{H_v^h}|W|^2d\sigma_h\)。对 h 平均后这一积分至多 \(C_\delta\|W\|_2^2\)，由图的统一 Lipschitz 性及 Fubini。散度源的上界只需 \(\|G\|_2,\|W\|_2,\|\operatorname{div} e_\alpha\|_{L^1_tL^\infty_x},\|W\|_{L^\infty L^2}\)。因此 (9) 成立。对 h=0 有普通版本，此时无误差。若波由某时刻 a 开始，可令 \(|h|\le\delta\) 并截在 \(t>a+\delta\)；距 a 的窄条另处理。

对 \(F_\omega'=f_\omega\in L^2(\mathbb R)\)，
\[
  \Psi_{\omega,h}(x)=F_\omega(u_\omega(x))-F_\omega(u_\omega(x+h)),
   \qquad
      \|\Psi_{\omega,h}\|_\infty\le C\sqrt\delta\|f_\omega\|_2 . \tag{10}
\]
按 (9) 及余面积，在 \(x,\omega,h\) 上
\[
 \int\rho_\delta(h)\,\left|
       f_\omega(u_\omega(x+h))
              \mathscr L_{N_\omega(x+h)}W(x)\right|^2dV\,d\omega\,dh
                       \lesssim (1+o_{j,\delta}(1))\|f\|_2^2.    \tag{11}
\]
当 \(h=0\) 同样成立。与任意 \(L^2_{x,\omega,h}\) 因子配对即可。在仅有 \(o_j(1)\) 的系数误差时，甚至可丢掉投影保留整个 W，只要 h 的平均在内；此时常数 \(C_\delta\) 容许发散。时间窄条代价 \(O(\sqrt{\text{条宽}})\)，因再配的 W 在 \(L^\infty_tL^2_x\)。所有估计对每个 Duhamel 项在其有效时段分别作。

### 3.3　近角

固定小 d。先用时空光滑平滑把 N 近似到 \(d/100\)，记 \(N_0(x,\omega)\)，对时空的一切固定阶导数有共同界，容许依赖 d、距上下时间边缘及源时刻的固定距离。对 \(\delta\) 足够小，近角截断可同时覆盖 \(N(x)\) 和 \(N(x+h)\) 的 d 近域。选固定球面帽 \(m_\ell(p)\) 光滑分割，直径 \(d/10\)，重叠有常数界，低频另计。将第一份 W 分为
\[
            \sum_\ell c_\ell(N_0)P_{m_\ell}W,\qquad
            \sum_\ell(1-c_\ell(N_0))P_{m_\ell}W ,
\]
其中 \(c_\ell=1\) 在帽靠近 \(\pm N_0\) 两倍 d 时，四倍 d 外为零。第一份平方积分在 \((x,\omega)\) 上至多 \(C d^2\|W\|_2^2\)。事实上每个 x 处固定帽出现的角参数测度 \(\lesssim d^2\)，每个 \((x,\omega)\) 所用项数一致有界，而
\(\sum_\ell\|P_{m_\ell}W\|_2^2\lesssim\|W\|_2^2\)
由 R1-E (18) 的坐标帽展开。与 (11) 配对给近项 \(O(d)\)，仅在第一份 W 上投影。若使用有限径向截断，帽分割的常数不变。

### 3.4　远角分部

远角的第一份 W 只需考虑 \(\Pi_s(p)\) 在空间 \(|p|\gtrsim1\) 上的投影，其余的纵向部分由 (5) 可先去掉 \(\mu>M\) 的部分，误差 \(o_{M\to\infty}(1)\) 按 (11)；固定频率的低部最后单独处理。取 \(N_*\) 为比 \(N_0\) 更精细、误差 \(\eta'\ll d\) 的时空光滑近似，保持单位长度。将 (8) 的解算子乘
\((1-c_\ell)m_\ell\Pi_s\)，对输入 W 左量子化，写结果为列 U 与标量 v。则在 \(N_*\) 近似精度固定时，
\[
            e_0U-i\operatorname{curl}U+\nabla v
                          =O_{d,\eta'}(1)\quad\hbox{于 }L^2.    \tag{12}
\]
证明将 (2) 的演化代入 U，按 (3) 交换标架导数，主部
\(i(s|p|I-J(p))m+i p\,l\) 为零。组合中 \(P_m(eD)e_i\) 与左符号 \(ip_i m(eD)\) 的差要单独说明，见下一段。对 \(N_*\) 的导数只用固定上界。对于剩下的固定低频输入或纵向低块，不要求 (8) 首式，只按次式取任一平滑右逆；因输入频率有界，(12) 仍成立，常数依赖 M。

在主部换序时，只有 \(\Pi_s\) 定向的输入需处理。对实际输入 \(e_i W\) 的一阶系数不能仅由 \(\partial E\in L^6\) 直接换出。若按 (2)、(3) 后将全部一阶项都排成 \(P_{M_i}(eD)e_i W\)，其左符号和 \(\sum_i M_i(p)p_i=0\)。对 \(W=B_l e_l A+W_{\rm lo}\)，\(W_{\rm lo}\) 的导数在 \(L^2\)，或另证该组合误差有 \(L^2\) 界，即可继续。这里实际上可利用**反对称交换**。见 §4；若不处理该项，则 (12) 的形式符号本身还不足以完成证明。

设 (12) 已证。把它与第二列 \(\bar W\) 的共轭演化及散度配对，分别乘 \(\Psi\) 和 v、U 对应测试。时间边界、源、散度、测试导数和 (12) 的代价为 \(C_{d,\eta',M}\sqrt\delta\|f_\omega\|_2\)。分部后余项即
\[
    \int\left[(e_0\Psi)U-i\,\nabla\Psi\times U
                        +v\,\nabla\Psi\right]^t\bar W\,dV .     \tag{13}
\]
确因对偶分部用
\(0=\int(\Psi U)^t(e_0\bar W+i\operatorname{curl}\bar W)
       +\Psi v\operatorname{div}\bar W-\text{源对}\)，空间 curl 在平直密度下形式自伴，标架散度为零阶误差，整体乘 \(-1\) 即得。代入 (10)，在平移项先把 \(e(x)\) 对 \(u(x+h)\) 的导数换成 \(e(x+h)\)，由 (11) 后的说明代价 \(o_{j,\delta}(1)\)。对未平移与平移项，(13) 中的列分别变为
\[
       f_\omega(u)b^{-1}\left[-(I+J(N))U+v N\right]
\]
及相应平移（仅 \(f,u,b,N\) 平移）。次式 (8) 给所求的 A 乘第一份投影 W，余误差仍满足 (7)。对 \(\delta\) 足够小，误差符号的 p 有限阶半范数至多 \(C_d\eta'\)，**无须**其 x 导数小。按坐标频率展开，得 \(L^2\) 界 \(C_d\eta'\|W\|_2\)，再用 (11)，总误差 \(O_d(\eta')\)。

综上，先固定时间内余量及 d，然后固定 M 和 \(\eta'\)，再取 \(\delta\) 小，j 先趋无穷，可得
\[
      \lim_{\delta\downarrow0}\limsup_j
       \left|\int\chi \big(k_{\rm main}-
                     \rho_\delta*k_{\rm main}\big)^{ij}
                               Q_{ijTT}\,dV\right|=0 .          \tag{14}
\]
时间边缘按 §3.2 去掉。步骤中并未用到低光学频率特别正则，也未用 b 导数。若原 \(k\to0\) 于 \(L^2\)，且余项趋零于 \(L^1_tL^\infty_x\)，则 (14) 推 (1)。对全空间，固定 \(\delta\) 的卷积由 Young 及全空间低阶小性直接趋零，无需紧性补尾。


## 4　低阶校正去掉错误的主符号换序

(12) 有一个实质坑。左量子化下
\(\sum_{i=1}^3 M_i(p)p_i=0\)
并不直接给 \(\sum_i P_{M_i}e_i W=O_{L^2}(1)\)。乘子作用到系数的 Taylor 一次项形如
\((e_a E_i^b)\xi_b\partial_{p_a}M_i\)，含对称导数。这里给出一种显式次主项校正，使只剩标架对易的反对称部分。

### 4.1　使用的估计

沿用 R1-E §3 的空间 Coulomb 标架、局部坐标，设 \(A\) 为联络，C 为结构系数
\(C_{ai}^b=[e_a,e_i]^b,\ 1\le a,i\le3\)。
要求
\[
 \begin{gathered}
     \|\partial_{t,x} E,\partial_x V,\partial_x n,A\|_X+
                \|W\|_{X_-}\lesssim1,\qquad
     \|Z\|_X^2=\sum_\nu \nu\|\Delta_\nu Z\|_{L^4_{t,x}}^2,
     \quad \|Z\|_{X_-}^2=\sum_\nu \nu^{-1}\|\Delta_\nu Z\|_4^2,\\
     \|\partial_{t,x} E,\partial_x V,\partial_x n,A\|_{L^\infty L^6}
               \lesssim1,\qquad
     W=\sum_l B_l e_l A+W_{\rm lo},\quad
     \|W_{\rm lo}\|_{L^\infty L^3}\lesssim1,\quad
     \|C_{ai}^b\partial_b A\|_2\lesssim1 .                      \tag{15}
 \end{gathered}
\]
\(B_l\) 为常线性组合。式 (15) 与 R1-E E3 的输入大部相同。以下 \(O_2\) 指统一 \(L^2_{t,x}\) 界。所有符号只取固定角宽，高频固定比径向块在缩放后有充分多个一致导数。允许乘有界系数及其固定若干阶时空导数一致有界的外参函数。

先记录直接推论。若 \(P=P_m\) 为任一零阶乘子，则
\[
   \sum_{\lambda\gtrsim1} C_{ai}^b
        P_{\lambda\,\partial_{p_a}m_\lambda}
                            (\lambda^{-1}\partial_b W)=O_2 .    \tag{16}
\]
这里 \(m_\lambda\) 是按 \(|p|\sim\lambda\) 作的二进分割。等价地，把 \(\xi_b/|\xi|\) 从 W 上转给 A 的导数，使 b 的缩并落在 \(C_{ai}^b\partial_b A\) 上。具体而言，先对 \(W_{\rm lo}\) 用零阶 \(L^3\) 界与 \(C\in L^6\)。对其余项把 \(e_l^c\) 移出乘子，误差由 \([P,e_l^c]\partial_c A\) 的 \(L^3\) 界乘 C。前者由 Calderón 一次交换子估计用 \(\partial e_l,A\in L^6\)，也可逐核分解。交换 \(\xi_b,\xi_c\) 后，把 \(C_{ai}^b\) 移入乘子，误差
\([C_{ai}^b,P']\partial_b A=O_2\)。确实若 C 的频率为 \(\nu\ll\mu\)（A 频率 \(\mu\)），Taylor 差给
\(\mu^{-1}\|\partial C_\nu\|_4\|\partial A_\mu\|_4\)，按 X 范数损失 \((\nu/\mu)^{1/2}\)。若 \(\nu\gtrsim\mu\)，两项各用 \(L^4,L^4\) 乘积，付 \((\mu/\nu)^{1/2}\)。二进卷积可和。\(\|C\|_X\lesssim1\) 因 \(C=E\partial E-E\partial E\)，高 E 对低 \(\partial E\) 用 \(\|E_\nu\|_{L^\infty L^{12}}\lesssim \nu^{-3/4}\) 及 \(L^\infty L^6\)，高高同理。所有变标架零阶算子可在固定坐标球面及缩放后的径向变量上光滑展开成乘系数的固定乘子，径向系数有任意多个一致可用差分界，或仅在同一分割中逐块估核。这里主要符号对大频率为齐次零阶，另有统一径向截断，故多频合并处也可作定常乘子的展开。

### 4.2　校正

写 \(D_{ai}^b=e_a E_i^b\)，指标均为空间。用固定坐标低通 \(D_{ai,\lambda}^b=S_{<c\lambda}D_{ai}^b\)，c 为足够小的固定常数。对每个零阶 m 定义
\[
 P_m^\#=P_m+\frac1{2i}
       \sum_{\lambda,a,i,b}D_{ai,\lambda}^b\,
       \operatorname{Op}\!\left(
            (\partial_{p_a}\partial_{p_i} m_\lambda)(p)\xi_b
                            \right).                           \tag{17}
\]
低端只在 \(|p|\gtrsim M\) 作，所有子项采用同一径向分解，允许 m 吸收一个 \(\gtrsim M\) 的截断。校正作用于 W 的 \(L^2\) 范数为 \(O(M^{-2/3})\)，由 \(D_\lambda\in L^\infty L^6,\ \|\Delta_{\sim\lambda}W\|_{L^2L^3}\lesssim\lambda^{1/3}\)。另有
\[
       [e_\alpha,P_m^\#]W=O_2,\qquad
     \sum_i P_{M_i}^\# e_i W=O_2
                \quad\text{若 }\sum_i M_i(p)p_i=0.             \tag{18}
\]
只要求 m 及 M 的高频符号在归一化后有统一固定阶界；x 导数若来自外参平滑系数，则常数可依平滑精度。

**第一个交换。** 未校正部分为 (3)。记 (17) 单块算子为 \(D_\lambda P^{-1}_\lambda\)，省去常系数。其符号在该块上阶 \(-1\)。标架导数打在 \(D_\lambda\) 时，\(\partial_{t,x}D\) 可写成 \(\partial_x X_1+X_2\)，其中 \(X_1\in X,\ X_2\in L^\infty L^3\)。这是对 \(E\partial_x E\) 的乘法法则，时间导数亦先移出一个空间导数。于是前项用
\[
       \sum_{\nu\lesssim\lambda}
          \nu\|\Delta_\nu X_1\|_4\,
                      \lambda^{-1}\|\Delta_{\sim\lambda}W\|_4
\]
双和有限。后一项用
\(\|\Delta_{\sim\lambda} W\|_{L^2_tL^6_x}\lesssim\lambda^{3/4}\)
得每块 \(O_2(\lambda^{-1/4})\)。导数打在左符号显式 E 上有同一界，由两份一阶系数在 \(L^\infty L^6\) 得到。

剩余含 \([c_0,P^{-1}_\lambda]\partial_x W\) 的项，\(c_0\) 表示标架系数。输入 \(\mu\lesssim\lambda\) 时，核一阶差界给
\[
  \|[c_0,P^{-1}_\lambda]\partial_x W_\mu\|_{L^2_tL^3_x}
      \lesssim \lambda^{-2}\|\partial c_0\|_{L^\infty L^6}\,
                           \mu^{7/4},
\]
可先乘 \(D_\lambda\)，再按两频率求和。若 \(\mu\gg\lambda\)，只剩
\(P^{-1}_\lambda((c_0)_{\sim\mu}\partial W_\mu)\)；
其 \(L^2L^3\) 范数由固定块 Bernstein 及 (15) 至多
\(C\lambda^{-1/2}a_\mu b_\mu\)，两列 \(\ell^2\) 有界。涉及 \(e_0\) 时可先用 \(n e_0\)，对 n 的交换由 (2) 换 \(e_0 W\) 成空间导和 G。G 项两个乘积用 \(P^{-1}_\lambda:L^2\to L^3\) 的 \(O(\lambda^{-1/2})\) 界。遂得首式。

**第二个交换。** 未校正部分把 \(E_i^b\) 从 \(P_{M_i}\) 中取出，首项因符号为零消去。Taylor 一次项为
\[
         \sum_{\lambda,a,i,b} D_{ai,\lambda}^b
                      \operatorname{Op}(\partial_{p_a}M_{i,\lambda}
                                                            \xi_b)W .
\]
余项是 \(O_2\)，与 R1-E (13) 的核证明相同。为具体起见，当系数频率 \(\nu\ll\mu\)（W 频率 \(\mu\sim\lambda\)），付
\(\mu^{-2}\|\partial^2 E_\nu\|_4 \mu\|W_\mu\|_4\)，
得到 \((\nu/\mu)^{1/2}\) 乘两 \(\ell^2\) 列。反向 \(\nu\gtrsim\mu\) 用系数、导数 \(L^4,L^4\) 即得 \((\mu/\nu)^{3/2}\)，一次项本身也有 \((\mu/\nu)^{1/2}\)。将 \(E_a\partial E_i\) 换成整个低通 D 时，额外的 \(E_a\) 高频用前面的 \(L^{12}\) 界或低通交换子的 \(L^3\) 界配 W 的 \(L^2L^6\)；后者的低通交换子有 \(\lambda^{-1}\) 收益。

校正项中再把 \(E_i^b\) 移出 \(-1\) 阶算子，误差正由上一个交换所估。主项是
\[
     \tfrac12\sum_{\lambda,a,k,b,i}D_{ak,\lambda}^b
                 \operatorname{Op}((\partial_{p_a}\partial_{p_k}
                           M_{i,\lambda})\,p_i\,\xi_b)W .
\]
由 \(\sum_i M_{i,\lambda}p_i=0\) 求两次导数，此式消去前项里 D 的对称部分。剩下正是 \(\frac12 C_{ai,\lambda}^b\) 乘一阶符号导数及 \(\xi_b\)。放开 C 的低通误差用 \(X,X_-\) 及 \((\mu/\nu)^{1/2}\) 求和，余下用 (16)。这就证明 (18)。

**回到 §3。** 令 (8) 的 m、l 对任意输入先投 \(\Pi_s\) 后作用。在 (12) 中同时以 \(P^\#\) 取代 \(P\)。交换后恰是 (18) 第二式的情形，因 (8) 首式在所有输入上按全符号成立。光学次式只多 \(P^\#-P\) 的低阶误差，在真实 N 处仍在 \(\ker\Pi_-(N)\)，故以 \(M^{-2/3}\) 控制；固定低频本来就不必校正。这里先取 d 再取 M，再选精细角模 \(\eta'\)。校正的 \(L^2\) 小界只依赖 p 方向符号，不依赖 \(N_*\) 的 x 导数。至此在 (2)、(3)、(15) 及 §1.2 的波分解、余项条件下得到 (14)、(1)。


## 5　小曲率极大叶状盒上核对假设

本节使用 [KRS, The bounded \(L^2\) curvature conjecture](https://arxiv.org/pdf/1204.1767) 的全空间小数据情形。各式号按 arXiv v3。下文只用光滑 AF 发展，片拓扑为 \(\mathbb R^3\)，所有范数与小性都在**这一盒缩放后**度量上取。固定小曲率门槛。令
\[
            a=\sup_t(\|\partial h\|_2+\|k\|_2)
\]
在渐近归一化的空间调和坐标中测量。只对 a 足够小作定量改进。先处理存在全空间调和坐标、光滑 AF 外端可作分部的情形，坐标构造见 R1-E §§4.5、7.5。时间交接另述。

### 5.1　波表示和真正的椭圆余项

KRS (5.3)–(5.6)、(5.9)、(5.15)–(5.16) 均在 §5 后的自举中得证。特别 \(A\) 是空间 Coulomb 联络，\(B=(-\Delta)^{-1}\operatorname{curl}A\)，curl 用 \(e_i\) 逐分量求导，参见 [KRS §6.2，特别 (6.14)](https://arxiv.org/pdf/1204.1767#page=46)。在 B 上用 [KRS Thm 10.8 及 §11](https://arxiv.org/pdf/1204.1767#page=70)。其初始波、Duhamel 波各有正负两支，导数的振幅由 \(\lambda^3\widehat f(\lambda\omega)\) 对正半轴 λ 作一维反变换取得，\(L^2_{u,\omega}\) 范数为常数乘 \(\|\lambda^2\widehat f\|_{L^2(\mathbb R^3)}\)。源项波在下限时刻位移为零，故对 B 作一次时间导数也无额外项。KRS Cor. 10.6、(10.7)、(10.11) 给上述范数对标签和起始时刻的绝对可和性；仅此处弱阶还用 \(\|\lambda\widehat f\|_2\) 的相同估计。各波的光学几何用 [Szeftel §§2.3–2.4](https://arxiv.org/pdf/1301.0112#page=6)，包括 (2.15)、(2.17)，以及空间上 \((u,\partial_\omega u)\) 的一致双 Lipschitz 标号。故 (4) 适用于 \(\partial B\)，而 k 的主部正是其中空间 curl 的 boost 分量（符号随 k 约定）。KRS (5.4) 直接给 \(\|\mathscr L_N W\|_{L^2(H)}\lesssim1\)，也可在下文 (2) 得证后重取此界。

由 R1-E §7.2，\(\|A\|_{L^\infty L^2}\lesssim a\)。空间能量估计
\(\|\partial_x B\|_2\lesssim\|A\|_2\) 只需在 \(\int B\operatorname{curl} A\) 分部时吸收 \(\|A\|_3\|B\|_6\) 型项。因此 \({\cal E}=A-\operatorname{curl}B\) 在 \(L^\infty L^2\) 为 \(O(a)\)。KRS Lemma 6.5 给 \(\partial_x{\cal E}\in L^\infty L^3\)。另由 (6.14)，
\[
   \Delta{\cal E}
   =O\big((R+\partial A+A^2)\partial B
                   +A\partial_x^2B+A\partial A+A^3\big)
       \in L^2_t L^{14/9}_x.
\]
这里用的是空间导及 KRS (5.15)–(5.16)、Prop. 6.4。小的空间调和度量偏差下可用全空间常系数 \(W^{2,14/9}\) 估计吸收二阶扰动。也可只用统一局部估计加 \({\cal E}\in L^\infty L^2\)。因 \(2-3/(14/9)=1/14>0\)，由局部 Hölder 与 \(L^2\) 插值，
\[
                \|{\cal E}\|_{L^1_tL^\infty_x}\lesssim a^\gamma
                                \quad(\gamma>0).                \tag{19}
\]
例如对每时刻取半径 r 空间平均，再估 \(r^{-3/2}a+r^{1/14}\|\mathcal E\|_{C^{1/14}}\)，最后积分。此处局部椭圆界的右侧可取全局空间源和 \(L^2\) 范数，故球心上确界不引入覆盖损失。

### 5.2　不用对 \({\cal E}\) 作时间求导的 Bianchi 源项

与 R1-E §3.3 同样令
\(A_i{}^a{}_j=\epsilon_{ajb} S_{ib},\, k_{ia}=A_i{}^a{}_0,\ q=S+ik\)。
以此复对偶取曲率 \({\cal F}\)，\(W_j=\epsilon_{jmn}{\cal F}_{mn}/2\) 对称无迹，\( {\cal F}_{0j}=iW_j\)。本段 B 也取 q 的对应复分量。真空与曲率公式给
\[
    W=\operatorname{curl}q+O(A^2),\qquad
    e_0 q=iW+\partial q_0+O(A^2+A_0A).
\]
椭圆计算给
\[
              e_0 B-i q=O_{L^2_tL^\infty_x}(1).               \tag{20}
\]
为免混淆，KRS Lemma 6.5 对 \({\cal E}\) 的导数界在此只按**空间**导数使用。证明 (20) 是把 \(-\Delta\) 作用于 \(e_0B\)，主项依次为 \(\operatorname{curl}(e_0q)\)、\(i\operatorname{curl}\operatorname{curl}q\)、\(-i\Delta q\)。空间对易、\(\operatorname{div}q=O(A^2)\)、坐标与标架导数之差皆添 \(A\partial A+A^3\) 型项。对 \([\Delta,e_0]B\) 用
\([e_i,e_0]=O(A+A_0)e_j+O(d\log n)e_0\)
展开，只有空间导打在这些系数上。于是余项除 §5.1 的类型外还包括
\[
 (A+A_0)\partial_x e_0B,\quad
 A_0(\partial A+\partial_x^2 B),\quad
 (\partial_x A_0)(A+\partial B),\quad
 (A+A_0)^2(A+\partial B)
\]
型（可含一阶 \(e_0B\) 代 \(\partial B\)）。其中系数 \(A\) 乘 \(\partial_x e_0B\) 用 (5.15)，若 \(\partial A\) 乘 \(e_0B\) 则须辨其出处。事实上时间分量的结构系数仅是 \(d\log n\)，其空间导在 \(L^\infty L^3\)，乘 \(e_0B\in L^\infty L^6\) 即够。即使把标量 \(\Delta\) 写成 \(e_i e_i+O(A)e_j\)，多出 \(e_0A\) 乘的是空间 \(\partial_x B\)，由曲率公式及 (5.6) 有 \(e_0 A\in L^\infty L^2\)。\(\operatorname{curl}\partial q_0\) 也是一阶对易项。故源在 \(L^2_t(L^{14/9}_x+L^2_x)\)，又 \(e_0 B\) 有 KRS Prop. 6.4 的空间能量界，局部椭圆估计给 (20)。

令 \(\equiv\) 表示相差一致有界的 \(L^2_{t,x}\) 函数。现在可直接得
\[
                         q^t W\equiv0.                         \tag{21}
\]
事实上 \(q=\frac12(\operatorname{curl}B-i e_0 B)+O_{L^2L^\infty}(1)\)。在 (4) 的单个光学方向中，前者第一指标上的列形如
\[
            (N\times+iI)f=i(I-J(N))f
\]
再乘 \(b^{-1}/2\)。与 W 的列作普通复双线性缩并时，转置把 \(I-J(N)\) 变成 \(I+J(N)\)，它消去 W 的坏列。故由 (11) 的 h=0 版本及球面 Cauchy 直接得 (21)。这里的零面流量可先用 KRS (5.4)，独立于待证的 (2)。这也避开 R1-E (15) 对时间导的可能误用。

由 R1-E §3.1 的空间 Jacobi、Coulomb 与标量曲率，
\(\operatorname{tr}S,\, S-S^t\in L^2_t L^\infty_x\)。
具体为 \(\Delta\operatorname{tr}S,\Delta(\epsilon_{jab}S_{ab})=O(A\partial A+A^3)\)，用与 (19) 相同的椭圆估计即可，二者的 \(L^1_tL^\infty_x\) 范数也为 \(O(a^\gamma)\)。真空外 Bianchi 取复对偶后，空间散度源的内部括号为 \(\sum_i[q_i,W_i]\)，由 (21) 受控，标架项为 \(S_{ak}\epsilon_{akb}W_b\) 型。演化源中标架项按 R1-E §3.3 等于
\((k_{bi}-iS_{bi})W_b\equiv0\)，含时间联络的项用 (5.6)。内部括号源为 \(\epsilon_{ijk}\epsilon_{abc}q_{jb}W_{kc}\) 的常数倍，用双 epsilon 缩并展开即为
\[
 \delta_{ia}(\operatorname{tr}q\operatorname{tr}W-\operatorname{tr}(qW))
   -(q_{ai}\operatorname{tr}W+W_{ai}\operatorname{tr}q)
                  +(qW+Wq)_{ai}.
\]
由 (21)、q 的反对称部和迹的界、W 的对称无迹性得 \(O_2\)。这就给 (2)，无需额外假设。体积散度项 \( \operatorname{div}_g e_0=0\)，\(\operatorname{div}_g e_i\) 只含 S 的反对称部与 \(d\log n\)，均在 \(L^2_tL^\infty_x\)。


### 5.3　调和坐标和 X 界

R1-E §§4.5、7.2、7.5 以调和函数的标架分量 \(E_i^a=e_i y^a\) 作 div–curl。结论为
\[
    \|\partial_x E\|_{L^\infty L^2}\lesssim a,\quad
    \|\partial_x E\|_{L^\infty L^6}
          +\|\partial_x^2 E\|_{L^\infty L^2}\lesssim1 .
\]
在零 shift 标号中求时间导，取 \(V^a=n T y^a\) 为有限能量、\(L^6\) 归一化解，满足
\[
   \Delta_h n=n|k|^2,\qquad
   \Delta_h V^a=O(nk\nabla^2 y^a+k\,dn\,dy^a).
\]
空间调和标号取 \(n-1,V\) 在无穷远趋零。由源在 \(L^{6/5}\cap L^3\)，有 \(d(n,V)\in L^\infty_t(L^2\cap L^6)\)，\(d^2(n,V)\in L^\infty_t(L^2\cap L^3)\)（坐标导数），且利用 k 的低阶小性，源在 \(L^{6/5}\cap L^2\) 为 \(O(a^\gamma)\)，故 \(n-1,V\) 一致为 \(O(a^\gamma)\)。同样 (5.15) 插值得 \(d n=O(a^\gamma)\) 于 \(L^1 L^\infty\)，见 R1-E §7.2。再由
\[
  (\partial_t+V^b\partial_b)E_i^a
       =e_i V^a+n (A_0{}^j{}_i-k_{ij}) E_j^a
\]
得到 \(\partial_t E\in L^\infty L^6\)。因此 E 无穷远的常正交矩阵与时间无关（差在 \(L^6\)），一次常旋转后
\(\|E-I\|_\infty\lesssim a^{1/2}\)。

补充时间正则性。调和坐标中 \(\partial_t h\) 在 \(L^\infty(L^2\cap L^6)\)，空间一阶导在 \(L^\infty L^2\)，由 \(\partial_t h=2nk-\mathcal L_Vh\)；\(\partial_t k\in L^\infty L^2\) 由演化方程，用到 \({\rm Ric}(h),\nabla^2 n\) 的 \(L^2\) 界。对两椭圆方程按次序求 t 导数，把左侧系数导写入散度源，有
\[
    \partial_t(n,V)\in L^\infty L^6,\qquad
        d\partial_t(n,V)\in L^\infty L^2.
\]
具体而言 \(h_t\,d(n,V)\in L^2\)；右侧各二次项导数由
\(k_t,\partial_x h_t,d n_t\in L^2\) 乘 \(k,dh,dn\in L^3\) 控在 \(L^{6/5}\)，余下系数导用 \(L^6\) 乘两 \(L^3\)。所以 \(E,n,V\) 的局部时空 \(W^{1,6}\) 范数有一致上界，给 §1.2 所需的 \(C^\alpha\) 模（\(\alpha=1/3\) 即可）。

**波导数的 X 界，含极低光学频率。** [KRS Prop. 12.1](https://arxiv.org/pdf/1204.1767#page=79) 给光学二进频率 \(\lambda\ge1\) 上 \(\partial B_\lambda\) 的 \(L^4\) 界 \(\lesssim\lambda^{-1/2}a_\lambda\)，再一阶为 \(\lesssim\lambda^{1/2}a_\lambda\)，其中 \(a_\lambda=\|\lambda^2\widehat f_\lambda\|_2\) 取二进 \(\ell^2\)，并按 §5.1 对外参积分。投到空间频率 \(\mu\) 后付 \(\min(\mu/\lambda,\lambda/\mu)^{1/2}\)，故在 X。这里空间二阶若按几何 Hessian 解释，可把转标架时多出的 \(A\,\partial B_{\mathrm{hi}}\) 当作一个整体处理。更明确的处理是
\[
 \partial_x(\partial B_{\rm hi})
      =E^{-1}\nabla^2 B_{\rm hi}+O(A\,\partial B_{\rm hi}),
\]
分 \(\lambda>\mu\) 只用一阶，\(\lambda\le\mu\) 用上述二阶，后一项的部分和用 \(L^\infty L^6\times L^4_{t,x}\) 及单块 \(L^{12/5}_x\to L^4_x\) 的 \(\mu^{1/2}\) 代价会恰达端点。可改以 KRS (5.15) 的 \(L^2 L^7\) 辅助，或直接如下逐块分解，不必在端点求和。用
\[
    \|\partial B_\lambda\|_{L^\infty L^6}\lesssim a_\lambda
\]
时需对各波单列的二阶能量界。也可以完全省去该逐波界。将 \(A\,\partial B_{\rm hi}\) 中的 \(\partial B_{\rm hi}\) 写成整个 \(\partial B\) 减低光学项。整体 \(\partial B\in L^\infty L^6\)，低光学项在 \(L^\infty\)，故乘积在
\(L^\infty L^3+L^4_{t,x}\)，其中 \(A\) 自身在 \(L^4\)。减去的 \(\lambda>\mu\) 尾部用上面 \(L^{12/5}\) 估计再付 \(\mu^{-1/2}\) 的一阶波尾部 \(L^4\) 收益。这样改换 Hessian 也足够。

极低项 \(Y=\partial B_{\rm low}\) 是 (4) 取光学 \(|\lambda|\lesssim1\)。其 L∞ 一致有界。用 [Szeftel (2.22)](https://arxiv.org/pdf/1301.0112#page=8) 的 \(\nabla^2 u\) 零面 \(L^4\) 界与余面积，乘任一低通 \(f_\omega^{(j)}(u)\) 后在时空 \(L^4\) 的范数按 \(\omega\) 积分有界，固定 \(j=0,1\) 即够。标架导换坐标的项只添 \(A,\partial E\) 乘有界因子，亦在 \(L^4\)。故 \(\partial_x Y=Z_1+Z_2\)，其中 \(Z_1\in L^4\)，\(Z_2\in L^\infty\) 仅含 \(f'_\omega\) 乘光学一阶导和标架系数，且 \(\partial_x Z_2\in L^4+L^\infty\)。于是
\[
    \Delta_\mu Y=O_{L^4}(\mu^{-1})+O_{L^\infty}(\mu^{-2}),\quad\mu>1.
\]
对每块总量 \(U=\Delta_\mu\partial B\) 写 \(U=G+F\) 分别收集 \(L^4,L^\infty\) 部分。用
\(\|U\|_4^4\lesssim\|G\|_4^4+\|F\|_\infty^2\|U\|_2^2\)
即可求和，因总量的 \(L^\infty L^2\) 已有界。低块 \(\mu\lesssim1\) 直接用 Bernstein。由 \(\partial_x{\cal E}\in L^\infty L^3\) 及 (19) 前的弱界得到 \(A\in X\)。

现在用 R1-E §4.5 的全空间 div–curl。常系数下 \(\partial_x E\) 是 \(A E\) 与 \((E-I)\partial E\) 的零阶乘子和。对有界 Z、\(\partial_x Z\in L^\infty(L^2\cap L^6)\)，\(U\in X\cap L^\infty L^6\) 用
\[
 \|ZU\|_X\lesssim\|Z\|_\infty\|U\|_X+
     \|\partial_x Z\|_{L^\infty(L^2\cap L^6)}
                      \|U\|_{L^\infty L^6},
\]
高 Z 用 \(L^{12}\) 的 \(\nu^{-3/4}\) 界，低 Z 用 \(L^\infty\)，可比频率落入低块的部分取几何和。这给 \(\partial_x E\in X\)，因 \(\|E-I\|_\infty\) 可吸收。\(d(n,V)\) 及 \(A_0\) 的 X 界由空间一阶 \(L^3\) 导数和 \(L^4\) 低块给出，\(\partial_t E\) 据其方程同得。由 \(W=B_l e_l A+O(A^2)\) 写成空间散度减 \(O((\partial E)A)\)，用 \(EA\in X\) 及剩余 \(L^\infty L^3\) 界，得 \(W\in X_-\)。

最后 R1-E (10)、KRS (5.9) 给 \(C_{ai}^b\partial_b A=O_2\)；\([ne_0,e_i]\) 在坐标中的纯空间分量为 \(n(A_0{}^j{}_i-k_{ij})E_j\)，有相同缩并界。故 (15) 及 R1-E §3.2 的交换子输入均满足，得 (3)。§4.2 中 \([n,P_\lambda^{-1}] e_0 W\) 换成含 \(e_iW\) 时可用
\([n,P]E_i^b\partial_b W=[nE_i^b,P]\partial_b W-n[E_i^b,P]\partial_b W\)
（P 为任一标量分量），前述 \(X\) 界仍适用。至此 (2)–(4)、(15)、(19) 全部在该小数据盒的 KRS 输入下成立。


## 6　量化后可增长的步数

**命题 E7（小曲率盒的能量改进）。** 在 §5 的盒上，存在绝对 \(\theta>0\)，对任意子时段 I 有
\[
 \left|\int_{I\times\mathbb R^3}\chi\, k^{ij} Q_{ijTT}\,dV_g\right|
        \lesssim a^\theta\|\chi\|_{W^{1,\infty}},
 \qquad
   \sup_{0\le t\le1}|\mathfrak B(t)-\mathfrak B(0)|\lesssim a^\theta ,
                                                               \tag{22}
\]
其中 \(\mathfrak B(t)=\int Q(T,T,T,T)d\mu_h\)。测试在调和标号中取，也可为常数。固定一次 KRS 小门槛后，常数与更高阶数据及 AF 尾界无关。

**证明。** 上面只用有限次符号导数、固定时空模和固定幂 Sobolev 插值，具体可按如下选择。令 \(0<\tau\ll1\)。
* 去除光学时间窗两端与 Duhamel 起点宽 \(\tau^2\) 的窄条，\(d=\tau\) 作角分离。平移卷积时在整盒外作零延拓，Duhamel 启动前也作零延拓。遇到窄条，只须在 (9) 取平移后波有定义的时间区间与原区间的交，其端片仍有同一 \(L^2\) 界。未平移、平移两者按 (11) 各付 \(O(\tau)\)，连平移后从零变非零的窄条也计入。对 h 平均的误差用图测度上界 \(\sigma(H_v\cap B_\delta)\le C\delta^3\)，故至多 \(Ca^\gamma\delta^{-1}\) 乘总能量。
* 帽个数 \(O(d^{-2})\)，p 方向固定阶导数的代价为 \(O(d^{-C})\)，(8) 的逆同样。用 \(M=\tau^{-C_1}\) 使 (5)、(17) 的高频余项和小于 \(C\tau\)，再用 \(\eta'=\tau^{C_2}\) 使 (13) 的角向误差满足同一界。每个 C 的选取只依赖前面的参数指数。
* §1.2 中的 N 模可取 \(C\tau^{-C}|x-y|^\beta\) 某绝对 \(\beta>0\)。平滑尺度取 \(\tau^{C_3}\) 即可得到 \(N_0,N_*\)，其有限阶时空导数有固定幂代价。因此在 (12)–(13) 中可取 \(\delta=\tau^{C_4}\) 达到 \(C\tau\) 的分部误差，同时保证 N 平移误差不超过 \(\eta'\)。
* 在所有 \(h\ne0\) 的误差中所丢弃的未经投影 W 只付 \(\delta^{-1/2}\) 量级的整体流量（对 h 平均）；标架平移误差 \(O(a^\gamma)\)。对 \(\rho_\delta*k\) 用时空 \(L^2\to L^\infty\) 的 \(C\delta^{-2}\) 界。对 \(\rho_\delta*{\cal E}\) 用 \(L^1L^\infty\to L^1L^\infty\)。余项 (19) 和 \(dn\) 项已得 \(O(a^\gamma)\)。

所以全部误差为 \(O(\tau+a^{\gamma'}\tau^{-C'})\)，适当减小 \(\gamma'>0\) 后有效，且可同时使 (9) 右侧一致有界。取 \(\tau=a^\theta\)，\(\theta>0\) 足够小。子区间的切断直接在能量端片和分部端片处理，所用范数一致。先对紧支测试，再取空间截断趋于 1，导数界不随截断半径增长。真空 Bel–Robinson 散度恒等式即给第二式。证毕。

**命题 E8（定量单片延续）。** 设在 \(\mathbb R^3\) 上有光滑 AF 极大真空数据，给定全空间坐标，记
\[
   A_*=\|\partial h\|_2+\|k\|_2,\qquad
   L_*=\|\partial^2h\|_2+\|\partial k\|_2 .
\]
以渐近 \(h\to\delta\) 归一化，要求常规光滑 AF 及高阶有限性以适用 [KRS §5.1 的经典局部存在和 §5.4 的延续](https://arxiv.org/pdf/1204.1767#page=35)。若 \(0<A_* L_*\le c_0\) 充足小，极大切片解双向至少存在到
\[
                 |t|\le c_1\,L_*^{-2}(A_*L_*)^{-\theta} .       \tag{23}
\]
在此段有渐近归一化、随时间连续的空间调和坐标使
\[
 \|g-\eta\|_\infty+\|D y|_{\Sigma_0}-I\|_\infty
                               \lesssim (A_*L_*)^{\gamma_0},
 \quad
 \sup_t \mathfrak B(t)\lesssim L_*^2,\quad
 \sup_t (\|\partial h(t)\|_2+\|k(t)\|_2)\lesssim A_*,
                                                               \tag{24}
\]
这里第二项 \(D y|_{\Sigma_0}\) 指空间微分，末式在调和坐标中取。零情形直接平直。

**证明。** 设 \(\alpha=(\epsilon_*/L_*)^2\)，\(\epsilon_*>0\) 充分小固定量。把 \(h(x),k(x)\) 换成 \(h(\alpha x),\alpha k(\alpha x)\)，则 \(L_*'=\epsilon_*, A_*'=A_*L_*/\epsilon_*\)。由齐次 Sobolev，
\(\|h-\delta\|_\infty+\|\partial h,k\|_3\lesssim\sqrt{A_*L_*}\)，故 Gauss–Codazzi 给初片 \(\sqrt{\mathfrak B(0)}\lesssim\epsilon_*\)，体积半径合格，初始调和坐标的 \(A_*'\) 仍同阶（R1-E §7.5 的全空间小扰动方程）。KRS Thm 2.10 给第一单位盒上 §5 的上界。由 R1-E (25) 的平滑截断 ADM 极限，
\[
       \mathfrak m\asymp \|\partial h(t)\|_2^2+\|k(t)\|_2^2
                      \lesssim (A_*')^2
\]
在此盒保持。这里 (25) 只需调和坐标中的 \(h-\delta\) 小，初步小性独立于 \(\mathfrak m\)，来自 KRS 小联络、调和 div–curl 和 Sobolev。可见低阶界在所有重启盒用的是**同一**常数。调和标号按同一 AF 端归一化，两次构造仅差平移，平移由有限能量 shift 归一化及前段末片确定。极大 lapse 用无穷远值 1 归一化。无需在相邻盒沿用同一 Coulomb 标架。

现对 \(N\le c(A_*')^{-\theta}\) 作整数归纳。若此前 \(\mathfrak B\le C_0\epsilon_*^2\)，则由 R1-E §7.6 的 Codazzi 估计
\[
       \|\nabla k\|_2^2\lesssim \mathfrak B+
                     \|{\rm Ric}(h)\|_2\|k\|_4^2
                  \lesssim C_0\epsilon_*^2+O((A_*')^\gamma).
\]
末项只用前盒 KRS 的统一初等上界及质量小性。因而 \(\epsilon_*\) 取小、再限 \(A_* L_*\) 小，重启满足 KRS 阈值。由 (22) 每单位步增量至多 \(C(A_*')^\theta\)。先取 \(C_0\) 大于初片常数两倍，再取 c 使 \(Cc\le C_0\epsilon_*^2/2\)，则全过程 \(\mathfrak B\le C_0\epsilon_*^2\)。盒内高阶光滑性只需有限，不需对 N 一致；体积半径由 §5.3 的度量小性保持。反向同证，回缩给 (23)、(24)。证毕。

**适用范围。** 这是对光滑 AF 极大解的定量论证，不对任意 \(C^0\cap W^{1,2}\) 度量作分部。KRS 中椭圆、双线性和参数表示的诸输入用的是其证明内的联合控制，不能只引 Thm 2.10 陈述里的 \(L^\infty_tL^2\) 数值就移到任意盒。没有把原问题的全部初值预设为极大。


## 7　含大高阶量的保内支集约束外延

设固定三维盘 D 在两个定半径球之间，且对固定内球星形，径向 Lipschitz 常数统一。设 \(p=h-\delta,k\) 在 D 光滑，满足极大真空约束，且
\[
        \|p\|_{H^1(D)}+\|k\|_{L^2(D)}\le a_0,\qquad
        \|p\|_{H^2(D)}+\|k\|_{H^1(D)}\le L_0
\]
允许 \(L_0\to\infty\)，只需 \(a_0 L_0\ll1,\ a_0\le L_0\)。任给较小的光滑星形内盘 B，闭包在 D 中，径向上下界及 Lipschitz 常数同类，可外延成 E8 中的数据，使 \(A_*\lesssim a_0,\ L_*\lesssim L_0\)，且在 B 原封不动。常数与 B 到外边界的距离无关。

先取同时有界于所列各阶的 Lipschitz 域延拓，乘固定截断，在 B 的一个开领内保留原值，外部光滑化的额外误差可任意小（固定每个 j 先做；与 R6-E §10.2 同）。如 R1-E §7.3 用未知量 \(p,K\)，将 K 以 h 投成无迹后计算两约束，令 D₀ 表欧氏线性化。全空间范数取
\[
  \|u\|_{\mathcal X}=
      a_0^{-1}\|(\partial p,K)\|_2+
                      L_0^{-1}\|(\partial^2p,\partial K)\|_2,
 \quad
  \|f\|_{\mathcal Y}=a_0^{-1}\|f\|_{\dot H^{-1}}+
                      L_0^{-1}\|f\|_2 .
\]
度量偏差在 \(L^6\) 取齐次归一化。R1-E §7.4 的外向锥支集右逆 \(\mathcal R\) 由 Fourier 齐次次数 \(-2,-1\) 给 \(\mathcal Y\to\mathcal X\) 一致有界。输入角分割在 \(\dot H^{-1}\) 有界，用对偶及 \(\|v/r\|_2\lesssim\|\nabla v\|_2\) 即可。离原点的外域可先用一固定径向截断。锥取足够窄，沿径向附近斜率使向外距离严格增加，故支集保持，见 R6-E §6.1。

在固定大 \(\mathcal X\) 球内，
\[
        \|p\|_\infty+\|(\partial p,K)\|_3\lesssim\sqrt{a_0 L_0}.
\]
非线性项 \(N=\mathcal C-D_0\) 是
\(O(p)\partial(\partial p,K)+O((\partial p,K)^2)\)。
在 \(L^2\) 用 \(L^\infty L^2\) 或 \(L^3L^6\) 的空间乘积，在 \(\dot H^{-1}\) 把一阶导外移，剩下的二次项以 \(L^3L^2\subset L^{6/5}\) 估计。于是
\[
    \|N(u)-N(v)\|_{\mathcal Y}
        \lesssim \sqrt{a_0L_0}\,\|u-v\|_{\mathcal X}
\]
常数仅依固定球半径和外域参数。令 b 为截后背景，\(\|b\|_{\mathcal X}\lesssim1\)。解 \(v=-\mathcal R(\mathcal C(b+v)-D_0 v)\) 为固定球压缩，不要求存在高阶能量小的外环。最终对 K 的无迹化保持界。

按 R1-E §7.4 末段用伸缩和旋转 Z 的全部有限字交换，\(\mathcal R\) 及所有交换子在本对范数仍有界，因为只求导核的角函数、输入分割及乘固定次数。最高级未知只乘 \(DN\) 的同一压缩常数，故所有 \(Z^I v\) 在 \(\mathcal X\) 有界，允许常数依 I 及该解。这给光滑性和常规 AF。具体在外域由 Hardy 和角径向场跨满，可得
\(r^{-1}p,\partial p,K,r\partial^2p,r\partial K\in L^2\)，对所有 Z 字同样。故 \(N\) 及其所有 Z 字在外侧还属于 \(L^1\)，二次项直接估，含 \(p\,\partial^2p,p\,\partial K\) 者分别插入 \(r^{-1}\) 和 r。环带 Sobolev 又给它们 \(O(r^{-3})\)。在右逆卷积的远部用 \(L^1\)，可比环带用 \(O(r^{-3})\) 和核局部可积性，即得 \(p=O(r^{-1}),K=O(r^{-2})\)，所有 Z 字同阶，故通常坐标导数逐阶改善。此为辅助盘的外延，与原题 X 拓扑不混用。

**直接后果。** 任一缩到单位的首点过去锥板上，若一张光滑极大盘截断通向顶点的全部过去，且轨迹与初影满足 R6-E §6.2（只需固有长有共同上界及闭初影在 B 内），则在 \(a_0 L_0\) 小时必须
\[
                    L_0^2 (a_0 L_0)^\theta\gtrsim1.             \tag{25}
\]
反之，上述外延与 E8 使极大时间盒足够长，lapse 接近 1，沿顶端竖线反拉即矛盾。此处没有把辅助盒外的解延拓为给定弱度量。


## 8　用粗坐标中的时距把物理盒作定量平直化

以下为本轮真正把 (23) 用到无预设规弱出口的步骤。取 R6-E §§2、7.2 的单位好图，原坐标 X 的度量误差为
\(\|g_X-\eta\|_\infty\le e\to0\)，物理图 Y 的位置误差不超过很小的固定 d，度量 \(W^{1,6}\) 误差不超过很小的固定 \(\kappa\)，曲率在 Y 中有统一 \(L^2\) 界。取向按未来统一。只在剪球固定内区工作，包含真上边界。选 d、\(\kappa\) 足够小，使 R6-E (4) 的 q 足够大。

**局部结论。** 存在固定 \(\beta>0\)，以及内区光滑坐标 Z，满足
\[
    \sup|Z-X|\lesssim e^\beta,\qquad
    \|g_Z-\eta\|_{W^{1,q_1}}\lesssim e^\beta,\qquad
    \|g_Z-\eta\|_{W^{2,2}}\lesssim1                            \tag{26}
\]
某 \(4<q_1<6\)，且 Z 与 Y 转移的微分及逆一致有界。不要求 X 联络有界。

**第一步。** 先以 R6-E §8 (23) 作局部替换，使 \(g_Y\) 还有统一 \(W^{2,2}\) 界。这里 \(F\) 只需 \(L^2\) 有界，故 (23) 后 \(U\) 的 \(W^{1,2}\) 仅有界；压缩本身仍给 \(Dz-I=O_{W^{1,6}}(\kappa)\)，\(U=O_{L^6}(\kappa)\)，不依赖二阶界大小。新坐标与 Y 双 Lipschitz，仍有 R6-E §2 的双向 \(W^{1,q}\) 上界，仍记 Y。取统一局部小柱和固定余量。图下域均为统一 Lipschitz，必要时缩中心内柱。由 Morrey，X、Y 双向 \(C^{1-\delta}\) 一致，\(\delta=4/q\) 可取任意预定小数。

**第二步。** 证明 X 相对 Y 在不小于 \(\sqrt e\) 的尺度有一致的双向线性控制。固定 Y 中中心 y 和小尺度 \(\ell\ge\sqrt e\)。在 \(B_{C\ell}(y)\) 的图下部分，取五个共同严格早于全体待测点的锚点，彼此也严格类时且构成条件数有界的仿射单形，尺度 \(\ell\)。例如沿过去时间轴分开固定多倍 \(\ell\)，空间各作不超过 \(\ell\) 的错动，全部在固定放大的内柱。先仅以常线性映射 P 归一 \(g_Y(y)\)。锚点对和锚点至待测点的 Minkowski 平方时距，在 P 与 X 中之差至多
\[
           C \ell^2(\ell^{\alpha(1-\delta)^2}+e\ell^{-2\delta}),
                   \qquad \alpha=1/3.                         \tag{27}
\]
理由为 P 中的严格类时直弦在图下，从末点往过去首次退出即可。其长度与端点平直时距之差在平方上 \(O(\ell^{2+\alpha})\)，映入 X 的整段可用放宽 e 的平直锥比较，X 端点距至多 \(C\ell^{1-\delta}\)。这先给 X 中平方时距下界 \(c\ell^2\)。因 \(e\ell^{-2\delta}\ll1\)，X 的直弦严格类时，亦在域内，反拉 Y 离 y 不超过 \(C\ell^{(1-\delta)^2}\)（双向 Morrey；不可能先出有余量的人工侧边）。以该大球中的平直放宽锥比较，P 中端点距仍只 \(O(\ell)\)，得反向界。如末点在上图可先以内点逼近。这里及下文比较平方时距只需用 \(\eta\pm C\varepsilon\,I\) 夹住振幅误差 \(\varepsilon\) 的度量；无需对近零段的长度取相对误差。

记括号为 \(\Delta\)。在 P 中参照单形映到 X 五点的唯一仿射映射的线性部为 A，则
\[
   |A^t\eta A-\eta|\lesssim\Delta,\quad
       |A|+|A^{-1}|\lesssim\ell^{-\delta},\quad
  \sup_{B_\ell(y)} |X-(A P+c)|\lesssim\ell^{1-\delta}\Delta .    \tag{28}
\]
首式由锚点 Gram，逆矩阵估计由 \(A^t\eta A\) 的有界逆。最后将待测点到五点的平方差作差，解四个线性方程，付单形逆 \(O(\ell^{-1-\delta})\)。比较同心的 \(\ell,2\ell\) 拟合，交叠内含固定比例小球，P 相同，故两 A 之差至多 \(C\ell^{-\delta}\Delta\)。取 \(\delta\ll\alpha\)，因 \(e\le\ell^2\) 这些差可二进求和，最大固定尺度的 A 有界，遂得 \(|A|+|A^{-1}|\lesssim1\)。特别该尺度 X 振幅 \(O(\ell)\)，并在 Y 中距 y 为 \(\ell\) 的点上 X 与 \(X(y)\) 的距离至少 \(c\ell\)（尺度上限取小）。故锚点比较的 X 直弦反拉全程在 \(B_{C'\ell}(y)\)：若更早出球，首次出球处的 X 位移下界超过该弦全长。这个改善免除下步的尺度幂损失。

**第三步。** 作二阶拟合。取 \(\ell=\sqrt e\)，将 \(g_Y\) 作统一 Lipschitz 域 \(W^{2,2}\cap W^{1,6}\) 延拓。令
\[
 \begin{split}
   B_y &=\ell^2\left(\fint_{B_{C'\ell}(y)}|D^2g_Y|^2\right)^{1/2}
            +\ell^2\fint_{B_{C'\ell}(y)} |Dg_Y|^2,\\
   C_y &=\ell\left(\fint_{B_{C'\ell}(y)}|Dg_Y|^6\right)^{1/6}.
 \end{split}
\]
有 \(\|B_y\|_2\lesssim\ell^2,\ \|C_y\|_6\lesssim\ell,\ \|C_y\|_\infty\lesssim\ell^{1/3}\)。在大球取度量的平均仿射 Taylor 多项式 \(g_0+L(z-y)\)，其中 \(g_0,L\) 为度量及其导数均值。余项的归一 \(L^2\) 至多 \(CB_y\)，归一 \(C^\alpha\) 范数至多 \(CC_y\)，由 Poincaré、Morrey。取 \(P_y\) 为二次多项式，其一次部 S 满足 \(S^t\eta S=g_0\)，二次导数为 \(S\Gamma(g_0,L)\)。这里 \(\Gamma(g_0,L)\) 是由度量值和一阶导代入 Christoffel 公式。则 \(P_y^*\eta\) 与该仿射多项式只差 \(O(\ell^2 |L|^2)\)。由 \(L^2,C^\alpha\) 插值，上确界残差有界
\[
         \Delta_y\lesssim C_y^{1-\sigma} B_y^\sigma,\qquad
                  \Delta_y\lesssim C_y                       \tag{29}
\]
可选任意小的固定 \(\sigma>0,\ \sigma<\alpha/(2+\alpha)\)。因而
\(\|\Delta_y\|_{q_1}\lesssim\ell^{1+\sigma}\)，
\(1/q_1=(1-\sigma)/6+\sigma/2,\ q_1>4\)。

对 P 换成 \(P_y\) 重做第二步的锚点比较。二次图变换在此大球内 C¹ 仅差小量于常可逆矩阵，故锚点余量、P 直弦反拉及单形条件保持。用已经改进的双向尺度控制，得
\[
   |A_y|+|A_y^{-1}|\lesssim1,\quad
   |A_y^t\eta A_y-\eta|\lesssim e+\Delta_y,\quad
   \sup_{B_\ell(y)}|X-(A_y P_y+c_y)|\lesssim\ell(e+\Delta_y).     \tag{30}
\]
取固定光滑核，支于单位球内过去严格类时方向，常数矩为 1，一、二阶矩为零（允许有符号，用测试函数对有限维多项式满秩即可）。把 X 作 Y 标号下该核的 \(\ell\) 尺度平均，记 \(\widetilde Z\)。上图边缘仍只取内侧。由于核保持二次多项式，在每个 y 由 (30) 有
\[
 |D^i(\widetilde Z-A_yP_y-c_y)(y)|
             \lesssim\ell^{1-i}(e+\Delta_y),\qquad i=0,1,2
\]
其中比较多项式对求导固定。微分、逆一致有界。由此
\[
 \|g_{\widetilde Z}-\eta\|_\infty\lesssim \ell^{1/3},
 \qquad
 \|D^2\widetilde Z-D\widetilde Z\,\Gamma_Y\|_{q_1}
                                     \lesssim\ell^{\sigma'}   \tag{31}
\]
某 \(\sigma'>0\)。第二式的主要误差为 \(\ell^{-1}(e+\Delta_y)\)。另外 \(Dg_Y(y)-L\) 在 \(L^2\) 为 \(O(\ell)\)，在 \(L^6\) 有界，故在 \(L^{q_1}\) 有小幂；\(g_Y(y)-g_0=O(\ell^{1/3})\) 乘 \(Dg_Y(y)\) 亦可。这给度量的一阶小幂界。

单射性可直接检验。若同像则 X 间距为 \(o(\ell)\)，由第二步的球面下界及固定尺度双向 Morrey 得 Y 间距 \(o(\ell)\)。在该尺度邻域内，同一 (30) 多项式为二者及一致短拟凸连线的 \(\widetilde Z\) 微分提供一致小误差逼近（初始拟合选固定稍大球）。故不可能同像。最后在 \(\widetilde Z\) 中再次用 R6-E (23)；压缩小量为 (31) 的一阶小幂界，F 仍在 \(L^2\) 一致有界，因此只损失一个小幂而获得 (26) 的二阶有界。可在更小内区作这一步；位置偏差由 \(|\widetilde Z-X|=o(\ell)\) 和最后校正的 C¹ 小量得到。所有坐标可取光滑，必要时作任意精度的光滑逼近同 R6-E §8。证毕。

**关键点。** 不要求 \(X\to Y\) 的真正微分一致有界。微分可能在小于 \(\sqrt e\) 的尺度激增。平均前比较的是时距，平均后比较的是 Levi-Civita 联络；只用粗坐标度量的振幅 e，未微分粗坐标的度量。


## 9　首点的幂次增益

**命题 E9（本轮首点候选）。** 原题任意弱出口，按 R6-E §1 取有紧过去板的首点 0，\(X\) 为任意该图坐标，先常线性归一 \(g_X(0)=\eta\)。设
\[
 e=e_r=\sup_{B_{10r}(0)}|g_X-\eta|,\qquad
 A_r=\overline P\cap\{r\le-X^0\le2r\},\quad
 F_r(M)=\exp\left(C\sum_{0\le n\le\lceil\log_2(2+M)\rceil}
                    \sqrt{\omega(Cr2^{-n})}\right)
\]
其中 \(\omega\) 为图度量的一致连续模量，P 同 R6-E。存在小的绝对指数 \(b_*>0\)，C 足够大时
\[
     \liminf_{r\downarrow0} e_r^{\,b_*}
          \int_{A_r} |R_X|^2 F_r(|R_X|^2)\,dV_g>0 .             \tag{32}
\]
这里 \(R_X\) 仍用原尺度。另一个只依赖连续性的版本，对任何 \(p_0>2\) 都有
\[
     \liminf_{r\downarrow0} e_r^{\,b(p_0)}
             r^{\,2-4/p_0}\|R_X\|_{L^{p_0}(A_r)}>0             \tag{33}
\]
某 \(b(p_0)>0\)。因此 R6-E 的临界调制量或任意固定超临界量不能仅保持有界。若 \(e_r=0\) 曾在小球成立，则该球中曲率为零，已由 R6-E (1) 排除；也可在以下论证对 e 加任意趋零正数。注意 (32) 未取消一般模量下的 F。

**第一步，取一条薄板。** 在 X 中缩到 \(r=1\)，保留 e、F 的原定义。用 \(h\) 表小宽度，暂可取任意 \(h\to0\)。假设在深度 \(s\in[1.3,1.7]\) 附近的
\[
            U_h=\overline P\cap\{|X^0+s|\le 4h\}
\]
上 (32) 所积的量为 \(o(1)\)。则在 \(|X^0+s|\le2h\) 的每一点有半径 \(c h\) 的 R6-E §7.2 好图，c 有共同正下界。事实上半径选择按 R6-E §§3.4、10.1–10.2，人工时端改为 \(-s\pm4h\)，到时端的距离截在 h。若最坏比值趋无穷，取失效半径后，任何固定窗口距人工时端任意远，真锥顶也任意远。原 X 度量仍趋平直。R6-E §11 的 (30) 至换图估计仅需所考小好图内的原尺度积分，故在失效窗口上一切固定小好图都有
\(\int_{\rm 内区}|R_Y|^2=o(1)\)。其中 \(D^2\) 项即使配完整 \(A_r\) 也趋零，由原图一阶能量的绝对连续性。此处使用的是 \(C^0\cap W^{1,2}\) 条件。接着 R6-E §§8–10.2 的失效球反证原样适用：极限锥有未来无限零段，仿射上图或两支撑情形可分别取有余量的底盘，物理盒重建后严格满足好图定义。失效窗口在空间方向虽不先有共同直径，其任意固定内窗都是图下过去集，真实空间侧边从不出现。这就给所述统一半径。

若改设在每个半径 \(\le h\) 的小球内，按该球尺度计 \(L^{p_0}\) 曲率为 \(o(1)\)，也有同一半径结论。在失效证明中用 R6-E (4) 及 \(1/p_0+4/q<1/2\) 直接得 \(\int |R_Y|^2=o(1)\)，不需 D 或 (32)。好图中的 q 可依 \(p_0\) 选；指数损失允许随之改变。

**第二步，跨全薄板的坐标。** 对每一好图用 (26)。取固定比例的 h 网和有限重叠内柱，在每个局部单位得到 \(Z_i\)，把平移和单位恢复到原归一板坐标。拼接按 R6-E §3.3，记录界如下。在任一相邻交叠内柱，以 h 为单位，\(T=Z_i\circ Z_j^{-1}\) 的微分在任意预定的高有限次幂受控，由 X 双向 (4) 和转移 Jacobian 的上下界。由
\[
         D^2T=DT\,\Gamma_j-(\Gamma_i\circ T)(DT,DT)
\]
得 \(D^2T=O_{L^{q'}}(e^\beta)\)，某 \(4<q'<q_1\)。位置相差 \(O(e^\beta)\)，故 \(DT-I=O(e^\beta)\) 一致；回代得 \(D^2T=O_{L^{q_1}}(e^\beta)\)，再求导得 \(D^3T=O_{L^2}(1)\)。内柱使用固定图下球或统一 Lipschitz 交叠窗口，预留固定倍的支持余量。按这些标号取单位分解加权平均，得到单射 Z，因同像点的 X 距离为 \(O(h e^\beta)\)，必同在某一内柱，而在该柱 Z 与对应 \(Z_i\) 的 C¹ 差小。转移保持上述 \(W^{2,q_1},W^{3,2}\) 界，因局部重叠数固定。因此在 \(|X^0+s|\le h\) 有
\[
 \sup|Z-X|\lesssim h e^\beta,\qquad
 \|g_Z-\eta\|_{W^{1,q_1}}\lesssim h^{-C_0}e^\beta,\qquad
 \|g_Z-\eta\|_{W^{2,2}}\lesssim h^{-C_0}.                      \tag{34}
\]
这里及后面 \(C_0\) 表某个固定有限指数，可反复增大，均不依 h。每次换单位仅乘固定幂，网点数至多 \(C h^{-4}\)。在 h 单位局部 \(g_Z\) 的 Hölder 模仍为 \(O(e^\beta)\)。

真上图在 Z 中于该薄板为
\(Z^0=f(y),\ y=Z'\)，并有
\[
      |f(y)+|y||\lesssim e+h e^\beta,\qquad
      \|Df+\widehat y\|_\infty=o(1)                           \tag{35}
\]
在活动区，假设 \(e/h\to0\)。第一式由 X 中过去锥和平直锥夹逼。第二式用 R6-E §4 的单侧弦估计：沿真锥每点的将来段先走 \(c h\)，用 h 单位的统一 Hölder 小模得初方向与弦相差 \(O(e^{\beta/2})\)（可再减小幂）。由第一式及锥界，这条弦的平均空间方向与向心单位向量距离为 \(O((h+e/h+e^\beta)^{1/2})\)，按半径差和速度平方展开即得。可微点的梯度与该方向相同至 \(o(1)\)；活动区一致即可。Z 像在薄板内仍是下图，按过去集与人工时间端的余量证明。

再有任一相对 Z 斜率不超过 \(1/10\) 的类空图 \(\mathcal S\)，在 \(|Z^0+s|\le h/2\) 满足
\[
           \|R_Z\|_{L^2(\mathcal S\cap\overline P)}
                                      \lesssim h^{-C_0}.       \tag{36}
\]
每个 h 单位好图有 R6-E (18) 的因果流及散度总量界。在小内柱以非负截断对图与真上界的下包络作 Stokes，未来通量受控；取近 Z 水平的图，因 Z 与 Y 的转移微分双向有界，它相对于 Y 仍一致严格类空。可局部以 Y 图积分，也可用流通量形式直接计算。局部取图时同一 Y 时间线与该图至多相交一次，因 Z 时间严格增且斜率小，在稍大内柱即有此性质。故每块按归一薄板付 \(C h^{-1}\) 的曲率平方，再乘网点数即足。这里不需要在不同 Y 之间拼接 Bel–Robinson 流。

**第三步，极大盘。** 以下用 R6-E §9，但高阶界容许 \(h^{-C_0}\)，低阶小性全部可写成
\[
                  \mathfrak a=h^{-C_0}e^{\beta_0},\qquad
              \mathfrak L=h^{-C_0},\qquad \beta_0>0 .           \tag{37}
\]
常数及幂先定，最后才选 h 为 e 的充分小次幂。

取 \(D=B_{s+h/8}(0)\) 及 \(|u+s|\le h/16\) 的小斜率试图。在 \(|Z^0+s|\le h/4\) 的柱先作不要求真空的光滑外延，保留真图内及任意窄外领的原度量。统一界为 (34) 右侧至多再乘 h 的固定负幂，因可在 h 尺度的 Lipschitz 柱用 R6-E §5.1 的平均 Taylor 外延，逐解外领任意窄，固定比例小柱覆盖后拼接；也可在界外把 \(g_Z-\eta\) 截为零。由 (35)，\(D_u=\{u<f+\delta_j\}\) 在 D 内对固定内球星形，径向变化率统一受控，\(\delta_j\ll h\) 可取任意小正数。取它使 (36) 在 \(D_u\) 仍成立，利用逐解紧邻域的曲率有界、径向横截带体积 \(O(\delta_j)\)。\(f\) 在活动区外可作截顶，截顶高度取在试图范围外侧。

对 \(3<b<1+q_1/2\)，沿各竖线对 \(|\Gamma|^b\) 使用一维基本定理，得
\[
 \sup_u\|\Gamma(u(y),y)\|_{L^b(D)}^b
 \lesssim h^{-1}\|\Gamma\|_{L^b}^b+
                    \|\Gamma\|_{L^{2b-2}}^{b-1}\|\partial_t\Gamma\|_2
 \lesssim h^{-C_0} e^{\beta_0}.                               \tag{38}
\]
由 (34) 及 \(q_1>4\) 得第二项（\(\partial_t\Gamma\) 含 \((\partial g)^2\)）。一切试图的低阶小量仍为 (37) 型。

为核对非线性中两种量级是否串错，重述定点的关键估计。用 R6-E §§9.1–9.4 的记号，试 \(u\) 在 \(W^{2,b}(D)\) 距 \(-s\) 小，半径可取小常数乘 h。三维同伦求 \(A=I+H(A\gamma)\)，\(\gamma=\iota^*\Gamma\)。由 (38) 有 \(A-I=O_{W^{1,b}}(\mathfrak a), B=dA-A\gamma=O_{L^b}(\mathfrak a)\)。由 (36) 及
\(B=-H(B\wedge\gamma+A\iota^*F)\)
得 \(B=O_{H^1(D_u)}(\mathfrak L)\)，吸收仅用 \(\gamma\) 的低阶小性。R6-E (27) 的修正迭代给
\[
 \|L\|_{W^{1,b}}+\|(v-u,x-y)\|_{W^{2,b}}\lesssim\mathfrak a,
 \qquad \|L\|_{H^2(D_u)}+\|G-\eta\|_{H^2(D_u)}
                                             \lesssim\mathfrak L .
\]
因 \(d(A\,d\iota)=B\wedge d\iota\)，其高阶界只乘 \(D^2u\) 的 \(L^b\) 常数；校正的高阶未知仅乘小的 \(D x-I\) 的 \(W^{1,b}\) 界。特别修正后的 \(\xi_c\) 在 x 标号中仍有 \(H^2\) 的高阶界。故 R6-E (26) 右侧在图的 \(x(D_u)\) 上 \(L^b\) 为 \(O(\mathfrak a)\)，\(H^1\) 为 \(O(\mathfrak L)\)。同节径向反射外延在这两个范数都一致有界，反射宽度可取固定小数，解方程的大球取 \(B_{2(s+h/8)}\)。主系数 \(h^{ac}-\delta^{ac}\) 在 \(W^{1,b}\) 小。于是线性解 w 同时满足
\[
        \|w+s\|_{W^{2,b}}\lesssim\mathfrak a,\qquad
        \|w+s\|_{H^3}\lesssim\mathfrak L .
\]
前者确保 \(u\mapsto w\circ x-(v-u)\) 回到试球，只需 \(\mathfrak a\ll h\)，无需从高阶界插值。紧性和连续性与 R6-E §9.4 相同，逐解只须常数有限。定点图为真空域上的极大图。用
\(A\,d\iota=d(w,x)+L\,dx\)（在 x 标号中）
和 \(A\nabla_a\partial_c\iota=\partial_a e_c-\mathcal B_a e_c\)，得
\[
      \|H-\delta\|_{H^1}+\|k\|_2\lesssim\mathfrak a,\qquad
      \|H-\delta\|_{H^2}+\|k\|_{H^1}\lesssim\mathfrak L
\]
在 \(x(D_u)\)；固定乘积只增加有限幂。坐标光滑逼近、保留整个真锥切面及窄领如 R6-E §§9.4、10.2。满足 §7 恒定星形参数。锥切面径向穿越由 (35) 得出，所有到原竖线的过去因果段在图内先遇切面，因图的高度在薄板中间，(34) 的位置误差 \(o(h)\)。切面无因果相关性及略扩张按 R6-E §6.1；若有 M 中退出原卡的竞争者，固定早深度紧性仍给矛盾，故小薄板宽度不影响这一环节。由 §7、(23) 和 R6-E §6.2 导出矛盾，只需
\(\mathfrak L^2(\mathfrak a\mathfrak L)^\theta=o(1)\)。

**选幂并收束。** 所有指数先于 h 选定。令 \(h=e^\lambda\)，\(\lambda>0\) 充分小，即令薄板宽度等于度量振幅的小正幂。于是上面每个要求的 \(h^{-C_0}e^{\beta_0}\) 都可趋零，包括最后的延续要求。若 (32) 失败，取 \(b_*=\lambda/2\)，在固定深度区间内分取 \(\gtrsim h^{-1}\) 个不交薄板，有一个板的原权积分为 \(o(h e^{-b_*})=o(1)\)，矛盾。若 (33) 失败，取 \(b(p_0)<\lambda(2-4/p_0)\)，则所有半径 \(\le h\) 小球的相应尺度 \(L^{p_0}\) 范数都趋零，亦矛盾。这里 e 是误差变量，幂如 \(e^{-b_*}\) 均为倒数幂。


## 10　再去掉 (32) 的一阶假设，改回归一量

还有一个简化。R6-E §11 的联络极大函数并非得到调制权所必需。对**仅连续**的出口，有
\[
 \liminf_{r\downarrow0} e_r^{\,b_*}
          \int_{A_r}|R_X|^2 F_r(r^4|R_X|^2)\,dV_g>0 .           \tag{39}
\]
此处 (32) 的 F 中常数可再增大。既适用于原题，又比 (32) 更接近尺度不变。只改 §9 第一步中局部好图的曲率换元，其余论证不动。

记该小图原半径 \(\rho\le r\)，以其为单位，E 表 R6-E §2 的 \(\partial_{X^0}Y^0\)。在每个固定竖段 I 的 k 级二进子段 J，R6-E §11 (30) 前的改进给
\[
 \left(\fint_J E\right)\left(\fint_J E^{-1}\right)
   \le 1+C\tau_k^2,\qquad
    \tau_k=\sqrt{\omega(Cr2^{-k})}+\sqrt\kappa\, 2^{-c k}
\]
某绝对 \(c>0\)。具体做法是每个 J 在 X 首点保持竖线方向线性归一，在 Y 首点保持时间协向量方向线性归一，两种变换均只把 E 乘常数。度量误差分别用 \(\omega(C\rho2^{-k})\)、\(C\kappa (2^{-k}\bar E_J)^\alpha\)，由先行的 \(\bar E_J\le C2^{\epsilon k}\) 吸收后者再乘的 \(\bar E_J^2\)。竖段初均值一致有界。故
\[
   \fint_J |E/\bar E_J-1|\le C\tau_k,\qquad
   \bar E_J\le C\exp\left(C\sum_{n<k}\sqrt{\omega(Cr2^{-n})}\right).
\]

在 J 内重新停时。凡均值首次超过 \((1+A\tau_k)\bar E_J\) 的二进子段取其最大者。其总长至多 \(C|J|/A\)，可使不超过一半；其均值不超过 \((1+A\tau_k)(1+C\tau_k)\bar E_J\)，因直接父子间均值比至多 \(1+C\tau_k\)。在各停段内仍以同一 \(\tau_k\) 重复，因它随级数非增。于是
\[
       |\{E>\bar E_J\exp(C_A m\tau_k)\}\cap J|
                                      \le 2^{-m}|J| .
\]
若 \(\tau_k=0\)，E 在 J 上恒定，结论同样有效。取 \(m=10(k+1)\)，利用
\(k\tau_k\le\sum_{n<k}\sqrt{\omega(Cr2^{-n})}+C\)，对 k 级全体 J、各竖线积分，并用 R6-E (4) 取 \(q\ge16\)，得
\[
            \int_{\{E^8>C_1 F_r(2^k)\}} E^8
                                      \lesssim 2^{-5k}.        \tag{40}
\]
左边在单位小内柱取。常数 \(C_1\) 吸收首段均值及可和的第二项。

置 \(M=\rho^4|R_X|^2\)，仍以单位小图的体积计。若原薄板 (39) 的积分趋零，则 \(\int M F_r(M)=o(1)\)，因 \(\rho\le r\)。而
\[
               \int_{\rm 内柱}|R_Y|^2\lesssim\int M E^8 .
\]
在 \(M\le2^K\) 处先固定 K，以 \(\int M=o(1)\) 和 E 的高次幂界得趋零。在 \(2^k<M\le 2^{k+1},k\ge K\) 处，除 \(C_1 M F_r(M)\) 外至多付 \(O(2^{-4k})\) 的积分，由 (40)。先取上极限再令 K 趋无穷即得所需局部小性。全程未用 \(\Gamma_X\) 或其最大函数，仅用 X 的连续模量。这就证明 (39) 的改造。平方根 Dini 时 F 一致有界，故此时普通四维 \(L^2\) 曲率能量也必须按振幅倒数幂发散。


## 11　把平方根模量换成线性模量

(40) 中的 \(\sqrt\omega\) 来自竖线 Cauchy。这里给一个进一步改进的候选，改用四维立方体上的拟合和弱 \(L^1\) 估计。令
\[
           G_r(M)=\exp\left(C\sum_{0\le n\le
                    C\lceil\log_2(2+M)\rceil}
                              \omega(Cr2^{-n})\right).
\]
则 (39) 中 \(F_r\) 可换成 \(G_r\)。因 \(\omega\) 非减，求和上端的常数亦可吸收到指数前的常数。特别 Dini 模即够取消权，而无须平方根 Dini。证明只用 §10 中同样的双向好图。下面恢复到好图单位，\(\rho\le r\)。以下 \(\nu=2^{-k}\) 表 X 中的尺度，\(\delta_0=4/q\) 预取极小。

### 11.1　X 立方体中的一致相对拟合

对每个与内区相交的 X 二进立方体 Q，边长 \(\nu\) 足够小，可在固定倍扩大立方体的图下部分找到仿射 Y 标号
\(\widehat Y=A_Q^{-1}(Y-c_Q)\)，使
\[
  \sup|\widehat Y-X|\le C\nu \varepsilon_k,\qquad
  \|A_Q\|+\|A_Q^{-1}\|\lesssim\nu^{-\delta_0},\qquad
  \varepsilon_k=\omega(Cr2^{-k})+\kappa\,2^{-\zeta k},          \tag{41}
\]
其中 \(\zeta>0\) 固定，且
\(\|g_{\widehat Y}-\eta\|_\infty\lesssim\varepsilon_k\)
**在局部归一后**成立。具体地，(41) 中 X 指以该立方体一个图下中心处 \(g_X\) 重新作常线性归一的变量，固定小变换及其逆有界；下一段比较相邻立方体时会返回原 X 变量。各个固定倍数按需要先选，再统一缩小上限尺度。

证明与 §8 第二步相反，锚点选在 X 内。X 立方体和所需的过去锚点在 Y 中的坐标差至多 \(C\nu^{1-\delta_0}\)，用初步双向 Hölder。冻结 Y 中心的度量，对锚点对及锚点至待测点，X 直弦像先给 Y 中平方时距下界，再用 Y 直弦的反拉给上界。Y 直弦反拉不会离开 X 中 \(C\nu\) 的邻域，因为 X 中因果速度有界，端点时间差为 \(O(\nu)\)。Y 直弦本身留在 Y 图内，由向过去首次退出，人工边界有固定余量。两边的平方误差合计至多
\(C\nu^2(\omega(Cr\nu)+\kappa\nu^{\alpha(1-\delta_0)-2\delta_0})\)。
取 \(\zeta=\alpha(1-\delta_0)-2\delta_0>0\)。以五个锚点作唯一的仿射拟合 \(A_Q X+c_Q\)。有
\(A_Q^tg_Y(y_*)A_Q=\eta+O(\varepsilon_k)\)
和 (41) 的矩阵界。对待测点求各平方距离的差，直接以 \(A_Q^{-1}(Y-c_Q)\) 为未知量，线性系统的矩阵为已归一的锚点差和上述有界可逆的 Gram 矩阵。故相对误差为 \(C\nu\varepsilon_k\)，**没有** \(\nu^{-\delta_0}\) 的额外损失。\(A_Q\) 两次乘 Y 度量振荡的代价也已计入 \(\zeta\)，得 (41)。

把各自 X 的常变换并入 \(A_Q\)，从而返回原 X 立方体。则
\[
 \left|A_Q^{-1} A_{Q'}-I\right|\lesssim\varepsilon_k
       \quad(Q'\text{ 是 }Q\text{ 的直接子立方体}).           \tag{42}
\]
只需 Q 和 \(Q'\) 均碰到真域。确实在 \(Q'\) 略扩大后的图下部分有一个半径 \(\gtrsim\nu\) 的球，父子拟合都有效。用 (41) 作用于该球的四个独立位移，得两归一差阵都为 \(I+O(\varepsilon_k)\)。于是
\[
           \|A_Q\|\lesssim
              \exp\left(C\sum_{n\le k}\omega(Cr2^{-n})\right). \tag{43}
\]
这里初始固定尺度的矩阵由双向 Hölder 有一致界。

### 11.2　弱一阶估计

只在固定倍扩大仍完全位于真域的 Q 上作停时。取其拟合变量并用冻结后的 X；在此段放大 Q 为单位，写 \(U=\widehat Y-X\)。则
\[
           \|U\|_\infty\lesssim\varepsilon_k,\qquad
 \|DU\|_{L^2(Q_{\rm int})}^2\lesssim \varepsilon_k,\qquad
       \|\operatorname{sym}(\eta DU)\|_{L^1(Q_{\rm int})}
                                     \lesssim\varepsilon_k,   \tag{44}
\]
其中 \(Q_{\rm int}\) 仍为 Q 的固定略大邻域。第二项是关键，不能从位置误差直接微分。

证明：在拟合归一后，两度量距 \(\eta\) 至多 \(C\varepsilon_k\)，\(\widehat Y\) 度量在单位尺度的 Hölder 模至多 \(C\kappa \nu^\zeta\)。确因两次乘 \(A_Q\)，自变量还有一次 \(\nu A_Q\)，故指数正是 \(\alpha(1-\delta_0)-2\delta_0\)。在略大内柱按 R6-E §2 重做竖线比较，得对 \(E'=\partial_{X^0}\widehat Y^0\) 及每一固定长竖段的所有二进子段 J，
\[
       \fint_J (E'/\bar E'_J-1)^2/(E'/\bar E'_J)
                    \lesssim\varepsilon_k.
\]
这里线段在冻结 X 变量中取；可用有限个内立方体覆盖。首段的 \(\bar E'=1+O(\varepsilon_k)\) 来自 (41)。二进条件保持的证明与 R6-E (5) 相同，因速度均值每次至多乘 \(1+C\sqrt{\varepsilon_k}\)，其平方损失由 \(\widehat Y\) Hölder 模的尺度幂下降吸收。首段还有
\(\fint (E'-1)^2\lesssim\varepsilon_k\)。
具体在首段均值比不超过 2 的点直接用上式；均值比首次超过 2 的最大二进段总长 \(O(\varepsilon_k)\)，对凸函数 \((v-1)^2/v\) 用 Jensen 即得。各停段的均值比至多 3，并且从这些段再开始有统一的二阶矩（R6-E (4) 之前的停时证明）。故高尾亦只付 \(O(\varepsilon_k)\)。

于是 \(\int ((E')^2-1)=O(\varepsilon_k)\) 在这些内柱成立，利用首段均值。由等距关系和欧氏矩阵范数
\[
   |D\widehat Y|^2=4(E')^2+O(\varepsilon_k |D\widehat Y|^2).
\]
这是先对时间列、再对时间行用 Lorentz 归一，最后对余列求和，平直时恰等于 \(4(E')^2\)。故 \(\int |D\widehat Y|^2=4\,{\rm Vol}+O(\varepsilon_k)\)。另由边界上的位置界，\(\int {\rm tr}\,D\widehat Y=4\,{\rm Vol}+O(\varepsilon_k)\)。相减给 (44) 第二项。第三项把
\((I+DU)^t\eta(I+DU)=\eta+O(\varepsilon_k|D\widehat Y|^2+\varepsilon_k)\)
展开即可。

取光滑紧支截断 \(\chi=1\) 在 Q 的略大邻域，令 \(u=\chi\eta U,\ E_{ij}^u=(\partial_i u_j+\partial_j u_i)/2\)。由 (44) 有 \(\|E^u\|_1\lesssim\varepsilon_k\)，通常欧氏恒等式
\(\Delta u_j=2\partial_i E^u_{ij}-\partial_j\operatorname{tr}E^u\)
表明 \(Du\) 为 \(E^u\) 的零阶 Riesz 组合。令 \(\phi\) 为固定非负单位质量光滑核，支在足够小的原点球。则
\[
 \left|\left\{\sup_{l>0}|\phi_l*Du|>a\right\}\right|
                                      \lesssim a^{-1}\varepsilon_k . \tag{45}
\]
确实在核距离 \(Cl\) 外和截断 Riesz 核相差 \(O(l |x|^{-5})\)，近处平滑核至多 \(Cl^{-4}\)。所以由经典最大截断奇异积分和 Hardy–Littlewood 极大函数的弱 (1,1) 即得。这里仅用弱估计，未用不成立的强 \(L^1\) Korn。

### 11.3　立方体停时及边缘层

在 Q 内对所有后代 \(Q'\) 检验
\(\|A_Q^{-1} A_{Q'}-I\|>A\varepsilon_k\)，取最大者停。矩阵在此用原 X 的统一变量。对每个停立方体中的任一点 z，取 l 为该子立方体的边长（在 Q 单位），按 (41) 在其固定倍内球将 \(D\widehat Y\) 的光滑平均与 \(A_Q^{-1}A_{Q'}\) 比较。误差至多
\(C\varepsilon_k\|A_Q^{-1}A_{Q'}\|\)，由对核分部和子立方体的位置误差；冻结 X 的常矩阵只带来一致共轭及有界形变的固定核。因 (42) 和首次停止，矩阵范数 \(\le1+C_A\varepsilon_k\)。故所有停立方体都在 (45) 取 \(a=c A\varepsilon_k\) 的集合内。先取 A 大，再取小性足够，停体积至多一半。若 \(\varepsilon_k=0\) 则拟合精确，无需停。向下重复仍用同一阈值，逐次矩阵范数增量因子至多 \(1+C_A\varepsilon_k\)。由微分极限或 (41) 的仿射逼近，
\[
        |\{z\in Q:\ |DY(z)|>C\|A_Q\|\exp(C_A m\varepsilon_k)\}|
                                           \le 2^{-m}|Q| .      \tag{46}
\]

最后在单位小内域取第 \(k=12(j+1)+k_0\) 级的网格，去掉略大后不在真域的立方体。去掉者的体积 \(O(2^{-k})\)，因真边缘为统一 Lipschitz 图；人工侧边先预留余量。其余按 (46) 取 \(m=k\)。由 (43) 和 \(k\varepsilon_k\lesssim1+\sum_{n\le k}\omega(Cr2^{-n})\)，得
\[
            \int_{\{E^8>C_1G_r(2^j)\}} E^8\lesssim 2^{-5j}.
\]
这里用 (4) 取 \(q\ge16\) 处理全部异常集。故 §10 最后一步原样给
\[
 \boxed{\displaystyle
      \liminf_{r\downarrow0} e_r^{\,b_*}
          \int_{A_r}|R_X|^2 G_r(r^4|R_X|^2)\,dV_g>0 .}          \tag{47}
\]
权中上端常数字段可由单调性吸收。无需假设本来的 X 具有任何 Dini 连续性。


### 09:01 交接前停点

截至 UTC 09:00:59，主攻约 51 分 48 秒（读数间隔按调度全计），无已知故障。最强候选为 (47)，各项的逻辑依赖为 §3–5 固定角正规形得到 §6 E7–E8，§7–9 从单片到薄板，§10–11 改进权。R6-E §§2、7–10 的因果、同伦和失效球步骤在此沿用。若发生上下文切换，下步核对 §11 相对拟合、时空与空间算子是否混用，寻找从 (47) 到实际初值的机制。主要断点仍是连续弱出口不直接给上述曲率正范数沿任一子列有上界。

## 12　核查、量词和仍未取得的桥

- (8) 的号数按 \(e_0W=i\operatorname{curl}W+G\) 检查，取复共轭的**第二列**与 (12) 以普通双线性配对。curl 的形式自伴性给 (13) 的负 i。若以 Hermitian 配对而不同时改变另一列，会得错误共振分母。(20)–(21) 的投影号也必须匹配；\(I-J(N)\) 乘第一份振幅，普通转置后才是 \(I+J(N)\) 消去第二份坏列。
- (17) 中 \(\xi_b\) 是坐标频率，\(p_i\) 是标架频率。乘子从头到尾只在三维空间作，除 (10) 的 h 平移平均本身及 (41)–(46) 的四维点集估计。在 (12) 交换完毕的和上，按 \(J_i=i(e_i^{\rm std}\times)\) 记常矩阵，其一阶系数正是 \(M_i=mJ_i-J_i m+e_i^{\rm std}l\)（m 已含输入投影），故 \(\sum M_i p_i=0\)。对这个和用 (18)，没有把任意单个 \(P_m e_i\) 当作其左主符号。
- (41) 中 X 立方体与 (30) 中 Y 球的角色不同。前者用于**估真换图的尾部**，先归一到可能高快度的局部标架，再用四维 Korn 的弱估计。后者用于**构造新坐标**，只用不小于 \(\sqrt e\) 的尺度，适合在该尺度用有符号核作位置平均。没有声称原 X 具有统一高阶或 Lipschitz 转移。§11.2 中四维矩阵恒等式的系数 4 使用三空间维；对精确 Lorentz 变换，时间行和时间列的空间部分模平方均为 \((E')^2-1\)，加另三列的 Minkowski 范数即为所列欧氏模平方。
- 如无额外模量，(47) 的 G 仍可无界。在同一首点的正测度集合上，按 R6-E §12 的 Fatou 论证还可转到并板的 \(r^{-3}\) 倍增长，振幅若按公共模量控制可在外面保留其倒数小幂。任意有限 \(p_0>2\) 的 (33) 也可直接由 (47) 和 \(G_r(M)\le C_\epsilon(1+M^\epsilon)\) 得到，例如 \(b(p_0)=b_*/p_0\)。这些是**必要**的高阶集中，不是已经证明一般初值在每个出口都违反该集中。
- 在原题中，弱出口的一阶能量可以在几乎每个图点的小球归一后趋零，但它只控 \(\int|\Gamma_X|^2\)；曲率还含一阶导数。由 (47) 可知选一条固定宽板，或尝试容许随振幅缩小的薄板时，需要控制曲率而非单纯联络。尤其不能把 (22) 直接全局加和：一个单位能量盒的估计依赖其自身尺度。若归一历时 1 的区域内实际曲率尺度为 \(\lambda\ll1\)，简单迭代就需 \(1/\lambda\) 步，单盒 \(O(a^\theta)\) 的误差没有自动可和性。一条可能改进是针对逐尺度曲率流的传输而非独立步进，证明在同一过去锥内的能量增长上界。尚未有这样的求和，也未得到把临界集中作为可破坏相量的真实初值扰动。
- 未独立重证 KRS/Szeftel 的上游结果，使用范围与 URL 见 §§5–6。新增核心为 (8) 的受约束符号、(17) 的校正、(23) 的定量步进、(26) 的粗时距拟合、(47) 的薄板和线性模量，均作为研究候选，不宣称已完成优先权核对或独立终审。原题的回返、全局拓扑及 Baire 部分未由本稿处理。


## 13　实际还有逐深度的小球集中

§9 第一步的紧性反证给一个强于 (47) 的局部说法，利于下一轮考虑时间传输。取该处同一个足够小的 \(\lambda>0\)，令 \(h=e_r^\lambda\)。则有
\[
 \liminf_{r\downarrow0}\;
    \inf_{1.3\le s\le1.7}\;
    \sup_{\substack{z\in\overline P\\|X^0(z)+rs|\le4rh}}
       \int_{\overline P\cap B_{rh}(z)}
                     |R_X|^2 G_r(r^4 |R_X|^2)\,dV_g>0 .         \tag{48}
\]
球按 X 取。若反设深度 \(s_j\) 处的上确界趋零，则在 §9 第一步如有失效尺度 \(\rho_j\)，必有 \(\rho_j/(r_jh_j)\to0\)。其中心正落在该上确界的取点范围内。任何固定倍的失效窗口最后都在同一个 \(r_j h_j\) 球中，故 (47) 推导中用的曲率换图小性完全成立。于是恢复整条薄板的统一好半径。注意薄板中任意好图上曲率的上界只依定义，§9 后三步都不用整板总积分小性，故仍矛盾。由此得 (48)。再挑相隔 \(12h\) 的 s，即有 \(\gtrsim h^{-1}\) 个两两不交、各自积分一致正下界的小球，特别 (47) 的 \(b_*\) 可取 \(\lambda\)。这些球的空间中心不保证可以排成一条因果曲线。

同样保留 R6-E §7.3 的局部极大类时观察者。令 \(\mathcal V(z,a)\) 为在图内到 z 极大化的单位终速集合，起点 o 满足 \(a\le z^0-o^0\le2a\)，\(|z'-o'|\le(z^0-o^0)/4\)。全在原紧板中作比较。对 (48) 每个球的积分，还可把其被积函数换成
\[
        \min_{V\in\mathcal V(w,a)} Q_w(V,V,V,V)
\]
并在该球积分**外**再取 \(\sup_{0<a<rh/10}\)。这是因为失效尺度归一后，每个固定好图内柱仅需一个与其尺度成固定小比例的 a，且对该内柱**全部**观察者都有统一快度界（R6-E §7.3）。所需原单位的 a 为 \(O(\rho_j)\ll r_j h_j\)。可用图形上稳定的闭集极小与外测度表述；对固定球及 a 有可测积分，故此上确界的逐球取值无须可测选取。相应取不交球并把 \(\sup_a\) 移入积分，得到观察者包络的整板 \(e_r^{-\lambda}\) 下界。未将整板的 \(\sup_a\) 一并移到积分外，因为不同薄板所取的 a 可能不同。


(48) 的权还可局部化到
\(G_{rh}((rh)^4|R_X|^2)\)，因为曲率换图发生在 \(O(\rho_j)\) 尺度，不超过 \(rh\)，§11 所有模量上界可统一用 \(rh\) 代 r。更一般地，把 h 换成满足 \(e_r^\lambda\le h\to0\) 的任意函数仍可用同一证明：§9 中所有含 \(h^{-C_0} e_r^{\beta_0}\) 的条件只变容易，且 \(e_r/h\to0\)。若图度量具有 \(\omega(l)\lesssim l^\alpha\) 的 Hölder 模，则普通曲率平方在半径 \(O(r^{1+\alpha\lambda})\) 的时间层中每一层均有至少一处正质量，整板下界为 \(c r^{-\alpha\lambda}\)。这里取 \(h=C r^{\alpha\lambda}\) 先满足上述不等式。

取 (48) 的局部化版本，因 \(G_{rh}(M)\) 在 \(0\le M\le1\) 一致有界，球体积至多 \(C(rh)^4\)，故另有点态后果
\[
   \inf_{1.3\le s\le1.7}\;\sup_{\substack{w\in\overline P\\
                  |X^0(w)+rs|\le5rh}}
                       (rh)^2|R_X(w)|\gtrsim1 .
\]
这里 (48) 球中的点距指定时间至多 \(5rh\)，不声称在严格相同的时刻即取到该下界。此式也适用于观测者版本在某个尺度上的最小读数（可把球内点态写为本质上确界）。它比仅由相空间某根线上存在高峰更强，但高峰持续的测度没有仅凭这个点态论证确定。

### 交接时建议的证伪优先项

若要用作全文引理，优先复核 (20) 的标架对易、(17) 的低通校正、KRS 证明内的全空间参数表示和薄板中的图定点。§11 可与较短的 §10 分开，若线性模量有缺口，(39) 仍独立；§2.2 的远角迹未参与主论证。若只需点态峰值或某 \(p_0>2\) 版本，不用 §§10–11，直接在失效窗口用 Hölder 换图。反之，若时空曲率归一能量仅在**所有**闭薄板上同时很大，(48) 本身并未导致矛盾，不能据此宣称一般初值无此行为。

下一步若走正面，真正需要的是在某个趋顶时间序列找到一条薄板，其全部 \(rh\) 球的可见曲率都小；一般 \(W^{1,2}\) 能量的绝对连续性只使 \(\int|\Gamma_X|^2\) 小，并不给出这条板。若走反面，须在光滑初值的真实开邻域同时产生 (48) 的逐深度集中和可延拓几何，单个精确高频背景也不够。

**R7 停点。** 自 UTC 08:09:11 主攻，2026-12-27 09:09:05 UTC 转最后交接，约 60 分钟。正常读数间隔和上下文续接全计，无已知实际阻塞。稿内最强候选 (48)，首个未闭合的原题缺口见末段。
