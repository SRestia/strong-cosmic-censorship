# 定理 A 核：独立对抗复核

对象：《稿_总纲.md》§1–§3 的定理 A。
时间（`date`）：开始 2026-12-27 04:31:55；写稿 2026-12-27 04:37:48；交稿时间见文末。
做法：先自己重推全链，再对照 D §5–§6、K §4、I2 §2、L §14 的论证，并抽查三篇公开文献的原文陈述。

## 1. 结论
**定理 A 成立，判“补后对”。没有找到反例，也没有找到改变结论的缺口。** 主链（§2.1–§2.8）每一环都重推通过。需要补的四处都是写法或小漏项，下面当场补上：
1. 引理 1.1 的“可数性由 Lindelöf”理由不足（定理 A 不用它）；
2. 引理 2.3 远处估计漏写方向单位分解与导数的交换项；
3. “弱延拓”的定义漏写两条必须保留的性质；
4. 引理 2.5 在 $V''$ 靠近图处的支集需要一句说明（D 稿有，总纲漏了）。

## 2. 逐环结果

### 2.1 首达前沿与 (2.1)(2.2)：对
- 符号重推：$k=n_\Sigma-e_\rho$，起点 $g(Z,k)=-\delta/|\nabla\rho|$，终点 $-\sigma\delta\omega$。所以 $[g(Z,k)]'\propto-\delta(\sigma\omega-1/|\nabla\rho|)$，在 $\delta(\sigma-\frac1{|\nabla\rho|\omega})>0$ 时变分类时。$\delta>0$ 给右上导数 $\le$，$\delta<0$ 给左下导数 $\ge$；$W_t(x)$ 对 $t$ 单调，a.e. 可微，故等号成立。
- 体积式：$k\perp$ Jacobi 场，$\mathrm{vol}(\partial_0,k,J_1,J_2)=\omega\mathcal A$，对。
- (2.2)：单调函数满足 $\int\partial_\tau W\le W_{t'}-W_t$，方向正确。$\Pi$ 的竖线截面为 $(-b,\min(f,b-|x|/2))$，是区间。
- 零测集：$\{(\theta,s_{cut}(\theta))\}$ 在 $S_t\times\mathbb R$ 中由 Fubini 为零测，$E$ 局部 Lipschitz，像为零测。只需 $s_{cut}$ 可测，不需要它 Lipschitz；稿中“二维图”应按此理解。
- 对 a.e. $(t,x)$ 成立，由每个 $t$ 的零测性加 Fubini 得到。$J^+(A_t)$ 闭，因为 $A_t$ 是 Cauchy 面的闭子集。

### 2.2 好半径与引理 2.2：对
- 开性只涉及紧环，$\mathscr D^\infty$ 满足且稠密，故 $\mathscr G_\infty$ 剩余。扩张误差 $\lesssim0.4/t<2/t$（计入 $\mathrm{tr}_SK$），符号为负。真空 Raychaudhuri 给 $\sqrt{\mathcal A}$ 凹且初始不增，$\mathcal A\le1$。
- 取生成元击中可见集之处中 $\mathcal A$ 接近上确界的一点，该点之前 $\mathcal A\ge\mathcal A^*$，且该段在 $\Pi$ 中（$V$ 为过去集）。$V\subset I^+(\Sigma)$，所以生成元必从高度 $-b$ 以下进入。
- 量纲：$\int\mathcal A^*d\theta\ge cm/b$，$\int\mathcal A^*\Delta s\,d\theta\le Cy/T$，得 $\Delta s\le Cby/(mT)$，对。

### 2.3 脉冲解：补后对
- *原文*（2308.13031 Lemma 2.5）：$S_c$、$T_c$ 的核支于凸锥，次数 $-1$、$-2$，对应 $\partial_i\partial_j$ 与 $\partial_i$，不需矩条件。它作用于迹反转变量，与 $h_2$ 逐点等价。
- *支集*：夹角 $<60^\circ$ 时 $|x|-|y|\ge\frac12|x-y|$，这同时给出“只用内侧的源”和“层内只用 $|x-y|\le2z$ 的源”。后者使 $-2$ 次核对平面源没有对数。
- *脉冲大小*：支集面积 $\le1$ 时 $\rho^{-1}\int_{B_\rho}|F|^2\le Ce_0\min(\rho,\rho^{-1})$，二进求和有限，$n_T\le Ce_0^{1/2}$，与 $s$ 无关。$s^{-3/2}$ 阶残差因 $P$ 对 $h$ 切向无迹而消去；$s^{-1/2}\Gamma_0$ 型残差因 $\int\Gamma_0=0$ 贡献 $O(s^{1/2})$。
- *近处*：重推了 $S(FG)$、$\partial S(FG)$、$S\partial(\tilde hF)$、$\partial S\partial(\tilde hF)$ 四类，$\ell^1$ 求和形式的 $n_R$ 都封闭。$n(Q)\le Cn(F)n(G)$ 对。
- **漏项（可补）.** I2 §2.2 说 $\partial(\tilde hF)$ 型在远处多一个因子 $R'/R$，所以更小。这漏了 $S_{c_j}(\chi_j\partial(\cdot))$ 的交换项 $S_{c_j}((\partial\chi_j)\tilde hF)$，$|\partial\chi_j|\lesssim|y|^{-1}$，它没有这个因子。
  *补*：其贡献为 $\frac{R'}R\sup_{R'}|\tilde h|\,n_{R'}(F)$，与 $FG$ 型同形。代入权：
  $\tilde h_D\times F_u$ 给 $\sum_{R'\ge t}R'^{-1}\lesssim t^{-1}$；$\tilde h_u\times F_D$ 给 $\sum R'^{-1/2}\lesssim t^{-1/2}$；$u\times u$ 给 $\sum t/R'\lesssim1$ 乘 $\|u\|_{Z_1}^2$；脉冲的 $\tilde h=O(s^{1/2})$。近处贡献同阶或更小。压缩与 (c) 不变。
- *(c)*：$R|h_2|\le Cte_0$，$R^{1/2}n_R\le R^{1/2}\frac tRCe_0\le Ct^{1/2}e_0$，脉冲自身 $Ct^{1/2}e_0^{1/2}$，对。
- *归属*：$D\in\mathscr D^\infty$ 时 $D_s\in\mathscr D^\infty$；一般 $D$ 用逼近列，压缩常数只依赖 $\|D\|_{\mathscr Y}$，故一致，$D_s\in\mathscr Y$。

### 2.4 薄层：对
- *原文*（1301.1072 Theorem 3）：一个方向长 $I$ 任意有限，$\epsilon=\epsilon(C,c,I)$；短方向剪切只要 $L^2$ 界（三阶角导数），$\beta$ 型分量 $L^2$（二阶）。脉冲满足：$\int_0^s|\underline{\hat\chi}|^2=O(1)$，$\beta\sim s^{-1/2}$ 的 $L^2_v$ 范数 $O(1)$，$\check\rho,\check\sigma,\eta$ 等积分后 $O(1)$。
- *闭截面延拓*：有一处疑点，截断剪切后是否会在 $s'\sim t/(1+\vartheta)$ 提前聚焦。不会：真实段已受 $\sqrt{\mathcal A}$ 凹性约束，段长小于无剪切的聚焦时间，截断只推迟聚焦。要让 $I$ 对整个 $S^2$ 有效，圆盘外的初始扩张取中心值（D 稿 P2(iii) 已写）。支集不在一个小圆盘中时，用有限覆盖与唯一性粘合。
- *极大性*：并集是整体双曲发展，边沿处角向位移 $\lesssim(sI)^{1/2}$，对。输运给 $\mathcal A^{-1/2}$，对。

### 2.5 能量下界：对（补一句）
- 重推：主项配对 $=\int s^{-1}\mathsf a_0^2\mathcal A^{-1}\omega''^2\Gamma_0'^2\,\mathcal A\,ds'd\theta dv=c\tilde{\mathcal E}$；$dv=-g(k,\cdot)$，故 $|\partial''v|\simeq\omega''$，$\|\partial''\Psi\|^2\le C\tilde{\mathcal E}$。两边是同一个积分，常数确实普适。其余项含 $C(\mathcal K,H_1)s^{1/2}$，先固定 $H_1$ 再令 $s\to0$。
- 截断坏集：$\int_0^s|\Gamma''|dv>\kappa$ 的底测度 $\le Cns/\kappa^2$，与“$O(s)$”一致。$\zeta$ 取为标架分量的函数，$\partial''\zeta\in L^2$，乘 $s^{1/2}$ 后趋零。
- **补一句**：$V''$ 在 $s$ 之后才选，它的图可以离 $\mathcal K'$ 任意近，须说明 $\Psi$ 的支集不碰图。理由：$\mathcal L_s$ 在 $M_{D_s}$ 中紧，而 $V''$ 中趋于图的点列离开每个紧集，故 $V''\cap\overline{\mathcal L_s}$ 与图有正距离；侧面用固定的 $\chi(x'')$ 截断。D 引理 P3 有此句，总纲漏了。

### 2.6 图卡比较：对
- *菱形引理*重推：沿 $c$ 到 $q$ 的类时曲线作连续性论证。小菱形由强因果性在图卡内；开性由整体双曲时空中菱形上半连续；闭性由 $J^+(c)\cap J^-(q)=\overline{J^+(c)\cap I^-(q)}$（$c\ll q$）。图卡菱形的紧性：它含于 $M$ 的紧菱形，故不能趋于图；锥的斜率使它不到侧面。**这一步不用度量连续到边界，弱延拓也适用。**
- 参考点的类时性：$c_6=(-4.5b,0)$ 到 $(-2.5b,1.7b)$ 的斜率为 $0.85$，留有余量。
- (ii) 的起点界：$\int_0^bH\,d\sigma\le Cb$ 给出某 $\sigma$ 处 $H\le C$。微分不等式对。

### 2.7 命题 2.7：对
- 选取次序无循环：$C_*$ 只依赖 $n,m,b$ 与普适常数；$G_0,H_1$ 依赖 $\mathcal K$，但不进入 (2.5) 的主常数。
- 数值：$e_0\cdot|\Theta_c|\cdot b^2\cdot\frac{mT}{by(T)}=C_*|\Theta_c|bm$，对。$m\le Cb^3$ 固定，$y(T)\to0$，故 $\|D_s-D\|_{\mathscr Y}\to0$；$D_s=D$ 于 $B_T$ 使 $C^\infty_{loc}$ 部分自动小。
- 开性：先定 $s_k$ 再定 $D''_k$ 的接近程度，正确。写法上建议用 $D''_k$ 自己从 $S_t$ 发出的前沿，在 $\mathcal K$ 附近（割点前）它与 $F_t$ 任意 $C^2$ 接近，这样 (2.1) 与竖线 Fubini 逐字可用。

### 2.8 Baire：对
- 集合 $E$、$E^+$ 不需要闭，也不需要 Baire 性质。只需“每个与 $E^+\cap\mathscr G_\infty$ 相交的非空开集含一个与 $E$ 不交的非空开子集”，这恰是 $E^+\cap\mathscr G_\infty$ 无处稠密。
- 扰动后 $D_s$ 的图卡若属同一 $\mathcal N_i$，由 K §4.2 与 $V$ 相差 $\le\varepsilon_0b$；$D_s=D$ 于 $B_t$ 时比较映射在 $\mathcal C$ 中是恒等。$C(\mathcal S,\mathfrak M)$ 第二可数（$\mathcal S$ 紧，$\mathfrak M$ 第二可数）。

## 3. 三个指定问题

**(1) 量词：成立。** 可数化的对象是“初值连同图卡在 $\mathcal S$ 上的限制”，不是某个延拓的图卡族。所以剩余集 $\mathscr G$ 先定，然后对一切延拓、一切边界图卡成立：任一图卡中若可见集正测度，在密度点取 $b=1/j$ 的小图卡，界 $n<\infty$ 存在，$D$ 就落入某个 $E^+_{b,n,i}$。可见集是 $\bigcap_t\{u_t>0\}$，$G_\delta$，可测；零测性在图卡变换下不变。

*引理 1.1 的更正（不影响定理 A）.* 图卡中图的上方 $\{x_0>f\}$ 可能还有 $\partial^\pm\iota(M)$ 的点，所以图不必是 $\partial^\pm$ 的相对开集，Lindelöf 不能直接用。
*补*：取 $\tilde M$ 的可数坐标盒族，配可数个线性标架方向；对每个含于 $\iota(M)$ 的有理小球 $B$（垂直于该方向、有理高度），令 $f_B(x)$ 为从 $B$ 沿该方向首次离开 $\iota(M)$ 的高度。$p\in\partial^\pm$ 处取接近的类时方向，$p$ 的稍下方属于 $\iota(M)$，故 $p$ 在某个 $f_B$ 的图上。这样的图只有可数个；再把 $B$ 取小，得边界图卡。

**(2) 空间：成立。**
- *完备*：在 $C^\infty_{loc}$ 加 $\|\cdot\|_{\mathscr Y}$ 下，真空约束闭，范数下半连续，故闭包完备。正定性是开条件：远处 $|h-\delta|\le C/R$，在范数下保持；紧部分由 $C^\infty_{loc}$ 控制。完备度量空间的开子集仍完备可度量。元素光滑，$h$ 完备。
- *稠密*：按定义。$\mathscr D^\infty$ 的元素 $n_R\lesssim R^{-1}$，范数有限；$R^{1/2}n_R\to0$ 在闭包中保持。
- *贫乏*：$\{|\partial h|\le n|x|^{-2},\,|K|\le n|x|^{-2}\ \text{于端上}\}$ 闭；引理 2.3 在任意远处加 $\mathscr Y$-任意小而 $\sup|K|\sim s^{-1/2}$ 的脉冲，故无内点；可数并含 $\mathscr D^\infty$。对。定理 S 的证明也对。
- 因此定理 A **不能**说成“泛型的全阶经典初值”；§3.3 的限制写得准确，摘要与标题处应保留。

**(3) 端数与完备性：覆盖。** $\rho$ 在每个端上真，$S_t$ 是各端球面之并，前沿、好半径、脉冲（只在有关端的外侧）都逐端成立；单端、双端、多端、极端视界都含。$\Sigma=$ 紧集 $\cup$ 端，故“不相对紧”等价于“对一切 $t$ 碰到 $A_t$”。证明**使用** $\Sigma$ 无边界且 $h$ 完备（整体双曲性、$J^-(q)\cap\Sigma$ 紧）；有内边界或不完备的初值不在内。可延拓时空不可时间定向无妨。

## 4. 弱延拓版本与过去方向
- **弱版本：补后对。** 各步在 $V$ 内部进行，$g$ 在那里光滑；图处的度量连续性没有用到。但陈述“只要求 $|g-\eta|\le\varepsilon_0$、$\Gamma\in L^2$”应补上仍需保留的两条：$V=\{x_0<f\}$ 是 $M$（$I^+(\Sigma)$ 中）的开子集，$f$ 为 Lipschitz，常数 $\le1+C\varepsilon_0$；$V$ 中趋于图的点列离开 $M$ 的每个紧集。没有后一条，把图卡从 $M$ 内部截断就得到平凡的“弱延拓”，引理 2.6(i) 的闭性也失效。
- **过去方向：对。** $(h,K)\mapsto(h,-K)$ 保持 $\mathscr D^\infty$ 与范数，两个剩余集取交。

## 5. 顺带核对
§3.4（固定一类图卡时，对经典初值的内容）对：$\mathscr D^\infty\subset\mathscr G_\infty$，且 $D\in\mathscr D^\infty\Rightarrow D_s\in\mathscr D^\infty$；若 $D_0$ 自己不在 $E^+$ 中，先在小邻域里换成 $E^+$ 中的经典初值，若没有则已成立。

## 6. 覆盖与未核实
- 重推：引理 2.1–2.6、命题 2.7、§2.8、§3.3–3.4、$\mathscr Y$ 的完备性。
- 打开原文核了陈述：1301.1072 Theorem 3、2308.13031 Lemma 2.5、2409.18838 Prop. 1.3（最后一条确含 $V\subset I^+(\Sigma,M)$）。三者的**证明**未核。
- 未逐式核（按标准结论接受）：引理 2.3(b) 中切向与高阶 $z$-导数的一致界、Cauchy 稳定性、波映照规范的存在唯一。未见疑点，不算实质缺口。
- 未查优先权。本席与原作者是同一模型的不同会话，不等于外部同行评审。
- 首个实质缺口：**无**。

交稿：2026-12-27 04:37:48
