# 研究席 K：定理 N′ 的集中核查、连贯证明，以及它与局部命题 (LOC) 的准确关系

## 0. 时间记录
- 准备始 2026-12-27 00:13:19；主攻始 00:19:11；主攻止 2026-12-27 00:43:54（墙钟约 25 分钟，**未满 55 分钟**：四项任务写完，并加做了 K2–K7、定理 T；最后两条路线见 §9 的 0、0′，未能排除 $\mathrm{DV}$ 后停）
- 续：2026-12-27 00:52:39 写完《稿_总纲.md》（始 00:44:32），累计主攻约 34 分钟。其中新补引理 4.2（边界生成元在延拓中的过去端点必在 $\partial^+$ 上），并核对 I2 定理 Y 的三处改动。
- 读过：第二轮说明、全局审视、D.md、I.md 全文，L.md §0–§1、§4–§8、§14–§16、§22、§24–§34。打开原文核对：2409.18838 Prop. 1.3；2308.13031 Lemma 2.5；Luk–Rodnianski 1301.1072 Theorem 2、3；Beig–Chruściel–Schoen gr-qc/0403042 Theorem 1.2、1.3、8.7，Prop. 4.2。

## 1. 一句话结论
**(1) 定理 N′ 成立，没有发现会推翻或缩小它的漏洞。** 有四处原稿写得不足以让外人核对，已在 §4 当场补上（图卡比较的典则映射、开性步骤的稳健版引理、真延拓到边界图卡的归约、图卡类的可数性）。另有一处**下游的说法需要改正**："在 $\mathscr D_*$ 中原猜想等价于只涉及紧集初值的命题"按字面没有证明；准确的是 §5 的夹逼关系（充分的与必要的紧集命题不同）。
**(2) 新的精确化约（定理 K6，任意渐近平坦拓扑都成立）**：原猜想 $\iff$ (B) 且 (N$^+$)。(B) 是单位球上真空初值在 $C^\infty(\mathbb B)$ 中的泛型命题（其 $D^+$ 不能越过一整片边界延拓，且可设时空 $C^0$ 接近平坦），与 $\Sigma$、无穷远、拓扑选择无关，含全部类空边界；(N$^+$) 说泛型 $D$ 的延拓没有整片由贯穿图卡的零生成元织成的边界（Cauchy 视界型）；K6′ 还可设边界上处处没有首点。弱延拓类中另有完全等价（定理 K7，用 M 席定理 6）。
**(3)** §6 的定理 T：$\mathscr D_*$ 中泛型初值，几乎每个局部边界点附近，远处能到达的部分是超多项式薄的。

---
## 2. 最终陈述（一页）

**初值空间.** $\Sigma$ 三维，紧集外为有限个渐近平坦端。固定 $\frac12<q<1$，$0<w<q-\frac12$，每个端上
$$\|(h-\delta,K)\|_*=\sup\langle x\rangle^q|h-\delta|+\|\langle x\rangle^w(\partial h,K)\|_{L^2}.$$
$\mathscr D^\infty$：光滑真空初值，$h-\delta=O_\infty(|x|^{-1})$，$K=O_\infty(|x|^{-2})$。$\mathscr D_*$：$\mathscr D^\infty$ 在拓扑 $C^\infty_{loc}(\Sigma)+\|\cdot\|_*$ 下（在 $h$ 正定的范围内）的闭包。$\mathscr D_*$ 是 Polish 空间（Fréchet 空间的闭集与开集之交；尾趋零故可分），元素是光滑、完备的真空初值。“泛型”＝属于某个剩余集。

**延拓.** $\iota:M\to\tilde M$ 为等距开嵌入，$\tilde M$ 连通，$\iota(M)\ne\tilde M$，$\tilde g$ 连续非退化、Christoffel 符号属于 $L^2_{loc}$。不要求 $\tilde M$ 可时间定向，不要求 $\tilde g$ 满足方程。

**边界图卡.** $p\in\partial^+\iota(M)$ 指 $p$ 是 $\tilde M$ 中一条类时曲线的端点，该曲线其余部分在 $\iota(M)$ 中且未来定向。对这样的 $p$ 和任意 $\varepsilon_0>0$，有以 $p$ 为原点的图卡和 Lipschitz 函数 $f$，使 $|\tilde g-\eta|<\varepsilon_0$，$V=\{x_0<f(x)\}\subset I^+(\Sigma,M)$，图 $\{x_0=f(x)\}\subset\partial^+\iota(M)$ 非时序。$x$ 处的边界点**从无穷远可见**：$P_x\cap\Sigma$ 在 $\Sigma$ 中不相对紧，$P_x=I^-(\{x\}\times(f(x)-\kappa,f(x)),M)$；否则称**局部**。$\partial^-$ 对称定义。

> **定理 N′.** 存在 $\mathscr D_*$ 的剩余集 $\mathscr G$，使对每个 $D\in\mathscr G$，其极大整体双曲发展 $M_D$ 的**每个** $C^0\cap W^{1,2}_{loc}$ 延拓、**每个**（未来或过去）边界图卡，可见点的集合 $\{x\}$ 是 $\mathbb R^3$ 中的 Lebesgue 零测集。等价地：$\partial^+\iota(M)\cup\partial^-\iota(M)$ 作为局部 Lipschitz 超曲面，其可见部分为 $\mathcal H^3$-零测。

**不假定**：对称、小性、接近 Kerr、终态、外部稳定、次极端、端的个数、无俘获面。
**不断言**：(i) 经典 $O(r^{-1})$ 初值中泛型者有此性质（它们在 $\mathscr D_*$ 中贫乏，I.md 命题 4）；(ii) 延拓不存在；(iii) 可见点完全不存在。

**依赖的公开定理.**
1. 边界图卡：Sbierski 2409.18838 Prop. 1.3。
2. MGHD 存在唯一（Choquet-Bruhat–Geroch），紧区域上 $C^\infty$ 的 Cauchy 稳定性。
3. 锥支解算子：Mao–Oh–Tao 2308.13031 Lemma 2.5（核 $\kappa(z/|z|)z_iz_j|z|^{-3}$ 及一个 $-2$ 次核，支于凸锥）。
4. 低正则特征初值问题：Luk–Rodnianski 1301.1072 Theorem 2、3。已核原文：两个方向的剪切只需 $L^2$（带三阶角导数），其余系数 $L^\infty$；存在区域含 $\{0\le\underline u\le\epsilon\}\times\{0\le u\le I\}$，$I$ 任意有限，$\epsilon$ 只依赖界 $c,C,I$；**不要求短方向的 $L^2$ 界小**。
5. Raychaudhuri、割点的标准性质；Calderón–Zygmund 的 $L^2$ 有界性；Baire、Lusin、Fubini。

---
## 3. 证明主线（指到各稿编号）

约定未来方向；过去方向由 $(h,K)\mapsto(h,-K)$ 得到，它是 $\mathscr D_*$ 的同胚。$\rho=|x|$ 于端上，$B_t=\{\rho\le t\}$，$A_t=\{\rho\ge t\}$，$S_t=\partial B_t$。

**第 1 步：首达前沿 [D §3.2].** 在图卡中令 $W_t(x)=\inf\{x_0:(x_0,x)\in V\cap J^+(A_t)\}$，$u_t=(f-W_t)^+$。则 $u_t$ 一致 Lipschitz，随 $t$ 递减，且 $u_t\to0$ 一致（因 $J^-(q)\cap\Sigma$ 紧）。$x$ 可见 $\iff u_t(x)>0$ 对一切 $t$。前沿 $F_t=\partial J^+(A_t)$ 由 $S_t$ 的内向零法测地线（切向 $k$，$-g(k,n_\Sigma)=1$）在割点之前的部分构成，差一个零测集。记 $\omega=-g(k,\partial_{x_0})$，$\mathcal A$ 为面积元。两条恒等式：
$$\partial_tW_t=\frac1{|\nabla\rho|\,\omega},\qquad dx=|\det g|^{-1/2}\mathcal A\,\omega\,ds\,d\theta. \tag{3.1}$$
相乘后 $\omega$ 消去，得**体积恒等式** [D (3.4)]：令 $y(t)=\int u_t\,dx$（在适当的图卡区域 $\Pi$ 上），则
$$\int_T^{2T}\!dt\int_{S_t}\!d\theta\int_{\Pi}\mathcal A\,ds\ \le\ C\,y(T)\ \longrightarrow0 .\tag{3.2}$$
含义：可见区域的四维体积有限，而它被 $t\in[T,2T]$ 的前沿扫过，所以多数前沿生成元在图卡中的**仿射长**很短。

**第 2 步：正测度的可见集给出一族蓝移生成元 [D 命题 5].** 设可见集在 $B_{b/8}$ 中测度 $m>0$。取 $T$ 使 $[T/2,8T]$ 为“好环”（初值在该环上按尺度接近平坦；泛型初值有任意大的好环，因为这是含 $\mathscr D^\infty$ 的 $G_\delta$ 条件 [I §2]）。好环上 $S_t$ 沿 $k$ 的初始扩张为负，故 $\mathcal A\le1$ 且沿生成元不增。由 (3.1) 右式，$m\le Cb\int_{\Theta_X}\mathcal A^*d\theta$，$\Theta_X$ 为击中可见部分的生成元；由 (3.2) 与 $\mathcal A\ge\mathcal A^*$，$\int_{\Theta_X}\mathcal A^*\Delta s\,d\theta\le Cy(T)/T$。Chebyshev：存在 $t\in[T,2T]$ 与 $\Theta_g\subset S_t$，$|\Theta_g|\ge cm/b$，其上每条生成元在图卡中升高 $\ge\frac34b$，而仿射长
$$\Delta s_\theta\ \le\ \frac{C\,b\,y(T)}{m\,T}.\tag{3.3}$$
正测度的可见**点**由此变成 $S_t$ 上正面积的**生成元**，下界 $cm/b$ 与 $T$ 无关。

**第 3 步：脉冲 [I 命题 1、2].** 取紧集 $\Theta_c\subset\Theta_g$，面积 $c'\min(m/b,1)$，及其小邻域 $O$；$\mathcal K$ 为 $O$ 上相应生成元段（从 $\Sigma$ 起，严格在割点前）。在 $S_t$ 外侧厚 $s$ 的薄层上加剪切
$s^{-1/2}\mathsf a_0P\,\Gamma_0(z/s)$，$\mathsf a_0^2\le e_0$，在 $\Theta_c$ 上 $=e_0$，再用外向锥支解算子修正约束。
 (a) *初值侧.* 修正支于 $A_t$，故 $D_s=D$ 于 $B_t$；$\limsup_{s\to0}\|D_s-D\|_*\le o_T(1)+C(T^{w}+T^q e_0^{1/2})e_0^{1/2}$。取
 $$e_0=C_*(n,m,b)\,y(T)/T=o(1/T)\tag{3.4}$$
 右端趋零。
 (b) *时空侧.* $\mathcal C=M_D\setminus J^+(A_t)$ 是 $M_D$ 与 $M_{D_s}$ 公共的开过去集，$\partial\mathcal C=F_t\supset\mathcal K$。对 $s\le s_0(D,\mathcal K,\mathsf a_0)$，$M_{D_s}$ 含层 $\mathcal L_s\cong\mathcal K\times[0,s]$，其中 $\mathcal K$ 横截方向 $l$ 的剪切为 $s^{-1/2}\mathsf a_0\mathcal A^{-1/2}P\,\Gamma_0(v/s)$，误差在 $L^2$ 中趋零。

**第 4 步：能量下界 [D 引理 P3].** 对 $M_{D_s}$ 的任一图卡 $V''$（$|g-\eta|\le\varepsilon_0$，$\int|\partial g|^2\le n$），用 $s^{1/2}\mathsf a_0\mathcal A^{-1/2}\Gamma_0'(v/s)P^{AB}\,l''\otimes e''_A\otimes l''\otimes e''_B$ 检验曲率并分部积分。曲率主项 $s^{-3/2}\mathsf a_0\mathcal A^{-1/2}\Gamma_0'P$ 与它配对得正项，得
$$\int_{\mathcal K\cap V''}\mathsf a_0^2\,\omega''^2ds'\,d\theta\ \le\ C(\Gamma_0)\,n+o_{s\to0}(1),\qquad C(\Gamma_0)\text{ 普适}.\tag{3.5}$$

**第 5 步：两图卡的比较 [D 引理 C、C′].** 若 $V''$ 与 $V$ 在低处的板 $\mathcal S$ 上坐标相差 $\le\varepsilon_0b$，则由时间分离在 $\mathcal C$ 上相同，两坐标在整个相关区域相差 $\le C\varepsilon_0b$（五点定位）。所以每条生成元段在 $V''$ 中也升高 $\ge c_2b$。$V''$ 对 $V$ 的 boost 除去 $\mathcal K$ 上任意小测度外有界，界与 $s$ 无关，(3.5) 因此可用。Cauchy–Schwarz 与 (3.3)、(3.4)：
$$\text{(3.5) 左端}\ \ge\ e_0\cdot\tfrac12|\Theta_c|\cdot\frac{(c_2b/2)^2}{\sup\Delta s_\theta}\ \ge\ c\,C_*\,|\Theta_c|\,b\,m .$$
$y(T)/T$ 恰好消去。取 $C_*$ 大即与 (3.5) 矛盾：$M_{D_s}$ 没有这样的 $V''$。

**第 6 步：Baire [D §6.5，补 §4.2–4.4].** 图卡按 $(b=1/j,\,n,\,\mathcal N_i)$ 分成可数类，$\mathcal N_i$ 规定板 $\mathcal S$ 的大致位置（精度 $\varepsilon_0b$）。$E_i$：有该类图卡的初值；$E_i^+$：有该类图卡且可见集正测度的初值。第 1–5 步说：任一非空开集 $\mathcal O$ 若含 $D\in E_i^+\cap\mathscr G_\infty$，则含某个 $D_s\notin E_i$，且 $D_s$ 有邻域与 $E_i$ 不交。故 $E_i^+\cap\mathscr G_\infty$ 无处稠密。若 $D$ 有延拓使某图卡的可见集正测度，则在该集的密度点处取小图卡，知 $D\in\bigcup_iE_i^+$。∎

**一句话的机制.** 可见点要在有限的图卡体积里收完无穷长时间的信号，所以晚期信号的仿射长 $\Delta s\lesssim y(T)/T$，能量放大 $b^2/\Delta s$ 胜过为使扰动变小而付出的 $e_0\sim y(T)/T$。

---
## 4. 逐环核对与补写

### 4.1 核对表
| 环节 | 结论 | 说明 |
|---|---|---|
| (3.1) 首达导数、投影公式 [D §3.2(iv)–(vii)] | 对 | $E$ 在 $\{s<s_c\}$ 单射；割点像是二维图在 Lipschitz 映射下的像，三维零测 |
| 可见 $\iff u_t(x)>0\ \forall t$ | 对 | 用 $I^+(J^+(A_t))=I^+(A_t)$；$\{x:\text{可见}\}=\bigcap_t\Omega_t$ 为 $G_\delta$，可测 |
| 命题 5（重点 (c)） | 对 | 生成元从 $\{|x|<b/8\}$ 向下到 $-b$ 时 $|x|\le1.4b$，留在 $\Pi$ 内；$\mathcal A^*\le1$ 用到好环，且须**所有端同时**是好环（I §2 的定义如此） |
| 命题 1（约束修正，重点 (d)） | 对 | 见 4.1.1 |
| 命题 2（层，重点 (a)） | 对 | 见 4.1.2 |
| P3 | 对 | 见 4.1.3 |
| 引理 C、C′ | 对，但只写了“两边度量完全相同”的情形 | 开性步骤需要近似版，见 4.3 |
| Baire（重点 (b)） | 对，可数性与开性写得太略 | 见 4.2、4.4 |
| 归约到边界图卡（重点 (e)） | 原稿只说“不失一般性” | 见 4.5 |

**4.1.1 约束修正.** I 的范数 $n_R(F)=\sum_\rho\sup_x(\rho^{-1}\int_{B_\rho}|F|^2)^{1/2}$ 恰使全部双线性项封闭。关键一项是 $\partial\mathsf S(FG)$：$\int_{B_\rho}Q^2\lesssim m(B_{2\rho})\sup_y\sum_\sigma\sigma^{-1}m(B_\sigma(y))$，由 $|\cdot|^{-2}*|\cdot|^{-2}=C|\cdot|^{-1}$；再对 $\rho$ 求和并用 $\sum_\rho(F_\rho G_\rho)^{1/2}\le(n(F)n(G))^{1/2}$。远处求和 $\sum_{R'\le R}(R/t)^{q-1}(R'/t)^{1-2q}$ 收敛恰需 $\frac12<q<1$，加权 $L^2$ 需 $2w+1<2q$。都复算无误。$\mathrm{supp}$ 在 $\{|x|\ge t\}$ 由锥与径向夹角 $<60^\circ$ 得 $|x|^2\ge|y|^2+|x-y|^2$，且电荷变化由 $r^{-1}$ 尾承担，**不需要矩条件，也不需要“无 KID”**。所以 $\mathcal C$ 的几何精确不变。I 2° 把 $D$ 在 $|x|\ge3t$ 之外换成规整的尾，这改变 $J^+(A_{3t})\subset J^+(A_t)$ 内的几何，不触及 $\mathcal C$，代价是 $D$ 的尾，随 $t\to\infty$ 趋零。层内 $h_2=O(s),\ \partial h_2=O(1)$ 是单独的小区域压缩（按半径三角化，$|x-y|\le2z$），压缩常数 $O(s^{1/2})$；“无对数”用到 $-3$ 次核在每个平面上的积分等于它的球面平均乘 $1/z$，即零。对。

**4.1.2 层在 MGHD 内.** 三点逐一成立：(i) $D_s-D$ 在 $S_t$ 无穷阶为零，故前沿两侧的解光滑相接；(ii) $\mathcal K$ 严格在割点前且紧，横向因果位移 $\lesssim(sI)^{1/2}\to0$，故闭曲面延拓不影响 $\mathcal K$ 上的层；(iii) $\mathcal C\cup(\Sigma\text{ 附近薄区})\cup\mathcal L_s$ 以 $\Sigma'\subset\Sigma$ 为 Cauchy 面，由极大性嵌入 $M_{D_s}$。闭曲面延拓后仍无共轭点：剪切乘 $0\le\zeta\le1$ 使 $(\sqrt{\mathcal A})''=-\frac12\zeta^2|\hat\chi|^2\sqrt{\mathcal A}$ 的势变小，Sturm 比较给出 $\sqrt{\mathcal A}$ 不减。定理 4 的常数：短方向数据界 $\int_0^s|\underline{\hat\chi}|^2dv\le C\sup\mathsf a_0^2$ 与 $s$ 无关，故 $\epsilon$ 与 $s$ 无关，取 $s\le\epsilon$ 即可。

**4.1.3 下界与扰动大小无关.** (3.5) 右端 $C(\Gamma_0)$ 不含 $D,\mathcal K,T$ 与 boost 界 $H_1$：主项中 $|\partial''v|\le C\omega''$，$l'',e''_A$ 在 $V''$ 中的分量由普适常数界定，两边都是 $\omega''^2\mathsf a_0^2$ 的同一积分，故 $c\tilde{\mathcal E}\le Cn^{1/2}\tilde{\mathcal E}^{1/2}+o(1)$。$H_1,\mathcal K$ 只进入 $o(1)$，而 $s$ 最后取。量词次序是
$$D,V\ \to\ T\ \to\ t,\Theta_c,\mathcal K,e_0\ \to\ G_0,H_1\ \to\ s\ \to\ V'' .$$
$V''$ 依赖 $s$，但前面各量的选取只用到 $V''$ 所属的类。**对。** 因此 D 的原路线（固定紧集、$s\to0$）自足；L §14 的 $(b,\varepsilon_1)$ 图卡、Riccati 与 $\mathsf a_0^2=e_0\mathcal A^*$ 是另一条正确的路线，定理 N′ 不需要它，§6 需要它。

### 4.2 典则比较映射与图卡类的可数性
**定义.** 固定 $D_0\in\mathscr D_*$ 与紧集 $Q_0\subset J^+(\Sigma)\cap M_{D_0}$，$J^-(Q_0)\cap J^+(\Sigma)\subset Q_0$。对 $D$ 近 $D_0$，令 $\Phi_D:N(Q_0)\to M_D$ 为波映照规范的比较映射：$\Phi_D^{-1}$ 是 $(M_D,g_D)\to(M_{D_0},g_{D_0})$ 的波映照，在 $\Sigma$ 上为恒等，把单位法向映为单位法向。Cauchy 稳定性给出：$D\to D_0$ 时 $\Phi_D^*g_D\to g_{D_0}$ 于 $C^\infty(Q_0)$。由唯一性与依赖区域：
$$D=D'\text{ 于 }B_t\ \Longrightarrow\ \Phi_D=\Phi_{D'}\text{ 于 }Q_0\setminus J^+(A_t)\quad(\text{在公共的 }\mathcal C\text{ 中取值}).\tag{4.1}$$
**可数性.** $\mathfrak M=\{(D,q):q\in I^+(\Sigma)\subset M_D\}$ 取 $(D,x,v)\mapsto\exp^D_x(v)$（$x\in\Sigma$，$v\in T_xM$）的商拓扑。该映射对 $(x,v)$ 是淹没（Jacobi 流是同构，沿测地线方向的变分可由 $v$ 实现），且对 $D$ 稳定，故是开映射；$\mathfrak M$ 第二可数。$\mathcal S$ 紧，故 $C(\mathcal S,\mathfrak M)$ 在紧开拓扑下第二可数，其任何子集 Lindelöf。对每个 $(D_0,\psi_0)$ 令
$$\mathcal N(D_0,\psi_0)=\{(D,\psi):D\in\mathcal U(D_0),\ \sup_{\mathcal S^+}|\psi_0^{-1}\Phi_D^{-1}\psi-\mathrm{id}|<\varepsilon_0b/10\},$$
$\mathcal S^+$ 为稍大的板，含 $(D_0,\psi_0)$ 的一个邻域。可数个 $\mathcal N_i$ 覆盖一切。同一 $\mathcal N_i$ 中的 $(D,\psi),(D'',\psi'')$，经 $\Phi_{D''}\Phi_D^{-1}$ 比较，在 $\mathcal S$ 上坐标相差 $\le\varepsilon_0b$（$\psi''(\mathcal S^+)$ 覆盖 $\psi(\mathcal S)$ 由度理论）。当 $D''=D_s$ 时由 (4.1) 该比较就是 $\mathcal C$ 的恒等。这正是第 5 步的输入。

### 4.3 引理 C 的稳健版（两边度量只是接近）
**引理 C\*.** 设 $V\subset M$、$V''\subset M''$ 为两个图卡（$|g-\eta|\le\varepsilon_0$），$\mathcal K'\subset V\cap\{x_0\ge-2.5b,|x|\le1.7b\}$ 紧，$Q=J^-(\mathcal K')\cap J^+(\Sigma)$。设 $\Phi:N(Q)\to M''$ 为开嵌入，把 $\Sigma$ 附近映到 $\Sigma''$ 附近，$\Phi^*g''$ 与 $g$ 在 $Q$ 上相差 $\le\delta$（$\delta\le\delta_0(g,Q)$），且在 $\mathcal S$ 上两坐标相差 $\le\varepsilon_0b$。则 $\Phi(\mathcal K')\subset V''$，坐标相差 $\le C\varepsilon_0b$。
*证.* 参考点 $c_1,\dots,c_6$ 如 D 引理 C。对 $q\in\mathcal K'$ 取 $c_6$ 到 $q$ 的直线段 $q(\sigma)$，它类时，在 $V$ 内，故在 $Q$ 内。令 $\Sigma_0$ 为使 $\Phi(q(\sigma'))\in V''$（$\sigma'\le\sigma$）的 $\sigma$ 之集，含 $0$，开。对 $\sigma\in\Sigma_0$，$\Phi$ 把 $c_j\to c_6\to q(\sigma)$ 映为 $V''$ 内的类时曲线，由菱形引理（L §1 引理 0，用 $M''$ 整体双曲）图卡菱形等于 $M''$ 中的菱形，故时间分离 $\tau''$ 满足 $|\tau''^2+\eta(\cdot,\cdot)|\le C\varepsilon_0b^2$；$V$ 中同样。$\Phi$ 近等距且定义在 $c_j$ 与 $q$ 之间的整个菱形上，故 $|\tau-\tau''|\le o_\delta(1)$（紧整体双曲区域上时间分离对光滑度量的 $C^0$ 扰动连续）。五个方程相减得 $|\varphi(q(\sigma))-q(\sigma)|\le C\varepsilon_0b$。*闭*：$\sigma_k\uparrow\sigma$，$\Phi(q(\sigma_k))\to\Phi(q(\sigma))\in M''$，坐标有界且离侧面有定距；其坐标极限若在图 $f''$ 上，则与“$V''$ 中趋于图的点列离开 $M''$ 的每个紧集”矛盾。故 $\sigma\in\Sigma_0$。∎
引理 C′ 的证明只用沿 $V''$ 竖线的微分不等式，$\Gamma_V$ 换成 $\Phi^*g''$ 与 $g$ 的公共 $C^1$ 界即可。

### 4.4 开性
**断言.** 存在 $s$ 与 $D_s$ 的邻域 $\mathcal O'\subset\mathcal O$ 使 $\mathcal O'\cap E_i=\emptyset$。
*证.* 否则取 $s_k\to0$，在 $D_{s_k}$ 的任意小邻域中有 $D''_k\in E_i$，图卡 $V''_k$。取紧集 $Q_k\subset M_{D_{s_k}}$ 含 $\mathcal S$ 的像、$\mathcal K$、层 $\mathcal L_{s_k}$ 及它们到 $\Sigma$ 的全部过去。先固定 $s_k$，再令 $D''_k$ 与 $D_{s_k}$ 接近到使 $\Phi_k:N(Q_k)\to M_{D''_k}$ 满足 $\|\Phi_k^*g''_k-g_{D_{s_k}}\|_{C^3(Q_k)}\le e^{-1/s_k}$（在固定的辅助度量下，再乘任意指定的小因子）。于是引理 C\*、C′ 适用，层内的联络与曲率公式只差 $o(1)$，P3 逐字成立，第 5 步的矛盾对大 $k$ 出现。∎
量词次序：$\mathcal O'$ 在 $s$ 之后选；断言对固定的 $i$ 与任意的 $\mathcal O$ 成立，这就是“无处稠密”。不需要 $E_i$ 或 $E_i^+$ 有 Baire 性质。

### 4.5 从“真延拓”到边界图卡
**引理 R.** 设 $\tilde M$ 连通，$\iota(M)\ne\tilde M$（$\tilde M$ 可以不可时间定向）。则 $\partial^+\iota(M)\cup\partial^-\iota(M)\neq\emptyset$，且它是可数个边界图卡的图之并。
*证.* 取 $p\in\partial\iota(M)$ 与其小坐标方盒 $U$，$|\tilde g-\eta|\le\varepsilon$。方盒中斜率 $\le\frac12$ 的直线段都类时，且任意两点可由有限条这种线段（向上或向下）在 $U$ 内相连。若每条从 $U\cap\iota(M)$ 出发的这种线段都不离开 $\iota(M)$，则 $U\subset\iota(M)$，与 $p\in U$ 矛盾。故有线段离开 $\iota(M)$，其首个离开点按该线段在 $M$ 中是未来还是过去定向，属于 $\partial^+$ 或 $\partial^-$。$\partial^\pm$ 的每点在某图卡的图上，$\tilde M$ 第二可数，由 Lindelöf 得可数覆盖。∎
- **不可定向**：时间定向只在 $\iota(M)$ 上使用；图卡中 $V$ 连通，$\partial_0$ 在 $V$ 上按 $M$ 的定向为未来。
- **不在 $\partial^\pm$ 上的边界点**（如“角”型极限点）：定理 N′ 对它们不作断言，也不需要，因为引理 R 保证真延拓总有整片 $\partial^+$ 或 $\partial^-$ 图卡。
- **同一点从两侧到达**：可见性按图卡的一侧 $V$ 定义，两侧各为一个图卡，分别适用。
- **换图卡**：小图卡在 $p$ 处作线性规范化使 $\tilde g(p)=\eta$；图的非时序性使它在新坐标下仍是 Lipschitz 图，坐标变换双 Lipschitz，零测性与正测度不变。延拓度量连续，故任意 $\varepsilon_0$ 都可在小尺度达到；类的定义只用 $|g-\eta|\le\varepsilon_0$ 与 $\int|\partial g|^2\le n$。

---
## 5. 与局部命题 (LOC) 的准确关系

记 $\mathbf{SCC}_*$：泛型 $D\in\mathscr D_*$ 的 $M_D$ 没有 $C^0\cap W^{1,2}_{loc}$ 延拓。$\mathrm{Ext}\subset\mathscr D_*$ 为可延拓者之集。对图卡 $V$，$L_R(V)=\{x:P_x\cap\Sigma\subset B_R\}=\{x:u_R(x)=0\}$ 是闭集，对 $R$ 递增，局部点集为 $\bigcup_RL_R$。

### 5.1 D 席的版本（两个方向都成立，但不是“紧集命题”）
**(LOC)**：泛型 $D\in\mathscr D_*$ 没有延拓使某边界图卡中局部点有正测度。
**命题 K1.** $\mathbf{SCC}_*\Longleftrightarrow$ (LOC)。
*证.* $\Rightarrow$ 平凡。$\Leftarrow$：由引理 R，真延拓有边界图卡，由定理 N′ 其中几乎处处为局部点，图卡底有正测度。∎
两个方向都对。但 (LOC) 谈的是 $M_D$ 的延拓，图卡中 $L_R$ 之外的部分可以伸出 $D^+(B_R)$，所以它**不只依赖** $D|_{B_R}$。D §6.5 已注明这一点；状态与审视中“等价于只涉及紧集初值的命题”的说法略去了它。

### 5.2 两个真正只依赖紧集初值的命题
令 $\mathcal V_R$ 为闭球 $B_R$ 上光滑真空初值的空间，$C^\infty(B_R)$ 拓扑（Polish）；$r_R:\mathscr D_*\to\mathcal V_R$ 为限制；$D^+(d)$ 为 $d|_{\mathrm{int}B_R}$ 的（未来）极大发展，它只依赖 $d$，并等距含于每个 $M_D$，$r_R(D)=d$。过去方向同样处理，以下并入。$\varepsilon_0$ 为普适小常数。

**强局部图卡 $\mathfrak I_R\subset\mathcal V_R$.** $d\in\mathfrak I_R$，若存在 $R'<R$、方盒 $U\subset\mathbb R^4$ 上的度量 $\tilde g\in C^0\cap W^{1,2}$、Lipschitz 函数 $f$，以及等距开嵌入 $\psi:\{x_0<f\}\cap U\to D^+(d)$，像中每点 $q$ 满足 $J^-(q)\cap\Sigma\subset B_{R'}$，且趋于图的点列在 $D^+(d)$ 中离开每个紧集。（即 $D^+(d)$ 自身可越过一整片边界延拓，这片边界的过去落在 $B_R$ 内部。）

**弱局部图卡 $\mathfrak L_R\subset\mathcal V_R$.** 只要求：有 Lipschitz 函数 $f_G$ 与 $\psi:G=\{x_0<f_G\}\cap U\to D^+(d)$ 为等距开嵌入，$g|_G$ 有 $C^0\cap W^{1,2}(U)$ 扩张，且正测度多的 $x$ 满足：$P_x\cap\Sigma\subset B_{R'}$ 且竖线 $c_x$ 在 $D^+(d)$ 中未来不可延。（$f_G$ 的图在其余的 $x$ 处可以只是 $D^+(d)$ 的边缘 $F_R$，不是 $M_D$ 的边界。）

$$\textbf{(LOC}^{s}\textbf{)}:\ \forall R,\ \mathfrak L_R\text{ 在 }\mathcal V_R\text{ 中贫乏};\qquad \textbf{(LOC}^{w}\textbf{)}:\ \forall R,\ \mathfrak I_R\text{ 在 }\mathcal V_R\text{ 中贫乏}.$$
（“$\mathfrak L_R$ 贫乏”指 $\mathfrak L_R\cap r_R(\mathscr U_R)$ 在 $\mathcal V_R$ 中贫乏，$\mathscr U_R$ 见 5.4；不能延成渐近平坦初值的 $d$ 不计。）因 $\mathfrak I_R\subset\mathfrak L_R$，(LOC$^s$)$\Rightarrow$(LOC$^w$)。

**稠密可见型 $\mathrm{DV}\subset\mathscr D_*$.** $D\in\mathrm{DV}$，若 $M_D$ 有延拓，使**每个**边界图卡中可见点都在图卡底稠密。（由定理 N′，对泛型 $D$ 它同时是零测的：即每个 $L_R$ 都是胖 Cantor 型的无处稠密闭集。）

**定理 K2.**
 (a) (LOC$^s$) $\Rightarrow\mathbf{SCC}_*\Rightarrow$ (LOC$^w$)。
 (b) $\mathbf{SCC}_*\Longleftrightarrow$ (LOC$^w$) 且 $\mathrm{DV}$ 贫乏。
 (c) (b) 对**任何**渐近平坦初值空间 $\mathscr X$（Polish，拓扑细于 $C^\infty_{loc}$，限制映射满足引理 K3）都成立：$\mathbf{SCC}_{\mathscr X}\iff$ (LOC$^w$) 且 $\mathrm{DV}_{\mathscr X}$ 贫乏。它的证明不用定理 N′。所以 (LOC$^w$) 是题目在一切拓扑下的公共必要条件，拓扑的选择只影响 $\mathrm{DV}$。因可见集是 $G_\delta$，$\mathrm{DV}$ 的意思就是“每个图卡中可见点是图上的剩余集”；在标准空间里它包含整片可见的 Cauchy 视界，在 $\mathscr D_*$ 中定理 N′ 使它只剩零测的情形。

*证.* 记 $\mathscr U_R\subset\mathscr D_*$ 为在环 $\{R<\rho<R+1\}$ 上无 KID 的初值，由 5.4 它开稠。
*(1) $\mathrm{Ext}$ 的点给出弱图卡.* 设 $D$ 有延拓，某图卡 $V$ 的局部点有正测度，则某 $|L_{R_0}|>0$。取 $R>R_0$，$G=V\setminus J^+(A_R)=\{x_0<\min(f,W_R)\}$。它是 $V$ 的开过去集，含于 $D^+(\mathrm{int}B_R)$，$\min(f,W_R)$ Lipschitz，在 $L_{R_0}$ 上等于 $f$。故 $r_R(D)\in\mathfrak L_R$。结合定理 N′ 与引理 R，在剩余集内 $\mathrm{Ext}\subset\bigcup_{R\in\mathbb N}r_R^{-1}(\mathfrak L_R)$。若 $\mathfrak L_R$ 贫乏，由引理 K3(i)，右端贫乏。得 (LOC$^s$)$\Rightarrow\mathbf{SCC}_*$。
*(2) 强图卡给出每个 $D$ 的延拓.* 设 $r_R(D)=d\in\mathfrak I_R$。令 $\tilde M=M_D\cup_\psi U$。只需验证 Hausdorff：若 $z_k\in\{x_0<f\}$ 趋于 $U$ 中的图上点，又 $\psi(z_k)\to m\in M_D$，则 $J^-(m)\cap\Sigma\subset\overline{\bigcup_k J^-(\psi(z_k))\cap\Sigma}\subset B_{R'}\subset\mathrm{int}B_R$（$J^-$ 在整体双曲时空中下半连续：$I^-(m)\subset\bigcup_k I^-(\psi(z_k))$），故 $m\in D^+(d)$，与“离开 $D^+(d)$ 的每个紧集”矛盾。所以 $\tilde M$ 是 $M_D$ 的 $C^0\cap W^{1,2}_{loc}$ 真延拓，$r_R^{-1}(\mathfrak I_R)\subset\mathrm{Ext}$。若 $\mathrm{Ext}$ 贫乏，由引理 K3(ii)，$\mathfrak I_R$ 贫乏。得 $\mathbf{SCC}_*\Rightarrow$(LOC$^w$)。
*(3) (b).* $\Rightarrow$：$\mathrm{DV}\subset\mathrm{Ext}$ 与 (2)。$\Leftarrow$：设 $D\in\mathrm{Ext}\setminus\mathrm{DV}$，取一个延拓与图卡，其可见点不稠密，则有闭球 $\bar B'\subset\bigcup_{R\in\mathbb N}L_R$；$L_R$ 闭，由 Baire 定理某 $L_{R'}$ 含开球 $B''$。限制在 $\{x\in B''\}$ 上，$V''\subset\bigcup_{x\in B''}P_x$，其点 $q$ 满足 $J^-(q)\cap\Sigma\subset B_{R'}$（$q\in P_x$ 时 $J^-(q)\subset P_x$）。故 $r_{R'+1}(D)\in\mathfrak I_{R'+1}$。于是 $\mathrm{Ext}\subset\mathrm{DV}\cup\bigcup_Rr_R^{-1}(\mathfrak I_R)$，用引理 K3(i)。∎

### 5.3 “等价”的两个方向：判断
- “局部命题 $\Rightarrow$ 原猜想”：对 (LOC$^s$) 成立；对 (LOC$^w$) 只差 $\mathrm{DV}$。
- “原猜想 $\Rightarrow$ 局部命题”：对 (LOC$^w$) 成立；对 (LOC$^s$) **没有证明，且没有理由指望它逐点成立**：$d\in\mathfrak L_R$ 只说 $D^+(d)$ 在一个胖 Cantor 型的集合上可延拓，而 $B_R$ 之外的信号可从间隙中进入并破坏延拓，所以可能 $\mathfrak L_R$ 非贫乏而泛型 $D$ 仍不可延拓。
- 因此“在 $\mathscr D_*$ 中，原猜想等价于只涉及紧集初值的命题”应改写为 **定理 K2(b)**。唯一的非紧残余是 $\mathrm{DV}$。定理 T（§6）限制了 $\mathrm{DV}$，但没有排除它。
- 对攻局部边界的各席：证明 (LOC$^s$) 就够；要否定原猜想，否定 (LOC$^w$) 就够，即造出紧球上初值的一个开集（或非贫乏集），其 $D^+$ 能越过一整片局部边界作 $C^0\cap W^{1,2}$ 延拓。后者不必管无穷远，而且同时否定所有拓扑下的版本。

### 5.4 限制映射保持贫乏性
**引理 K3.** (i) $A\subset\mathcal V_R$ 贫乏 $\Rightarrow r_R^{-1}(A)$ 贫乏。(ii) $r_R^{-1}(A)$ 贫乏 $\Rightarrow A\cap r_R(\mathscr U_R)$ 贫乏。
**(α) $\mathscr U_R$ 开稠.** 开：无 KID 是 $C^2\times C^1$ 级的开条件（BCS Prop. 4.2(3)）。稠：$\mathscr D^\infty$ 稠；对 $D\in\mathscr D^\infty$，用 BCS Theorem 1.3(1)（权 $r^{-\beta}$，$\beta\in(q,1]$，此拓扑细于 $\|\cdot\|_*$ 所需）取近旁无整体 KID 的真空初值，再在紧区域 $B_{\rho_0}$（$\rho_0$ 大，此时其上无 KID）用 BCS Theorem 8.7 作紧支光滑扰动，使环中某小球的任何邻域无 KID；远处如 I 命题 1 的 2° 换尾，使结果属于 $\mathscr D^\infty$。
**(β) $r_R$ 在 $\mathscr U_R$ 上近开**：对开集 $\mathcal O\subset\mathscr U_R$，$r_R(\mathcal O)\subset\mathrm{int}\,\overline{r_R(\mathcal O)}$。
*证.* 设 $D\in\mathcal O$；由下述常数对 $D$ 的稳定性可设 $D\in\mathscr D^\infty$。要证：$d'\in\mathcal V_R$ 与 $d=r_R(D)$ 在 $C^{m'}$ 中相差 $<\delta'$ 时，$d'\in\overline{r_R(\mathcal O)}$。取 $\Sigma$ 的微分同胚 $\phi_\kappa\to\mathrm{id}$（$\kappa\to0$），把 $B_{R+\kappa}$ 映到 $B_R$，在 $\rho\ge R+\frac12$ 为恒等。$\phi_\kappa^*d'$ 是 $B_{R+\kappa}$ 上的真空初值，$\phi_\kappa^*D$ 是 $\Sigma$ 上的真空初值，两者之差在 $B_{R+\kappa}$ 上为 $O(\delta')$。把差用 Seeley 算子延拓并在 $\rho\in(R+\frac12,R+\frac34)$ 截断，加到 $\phi_\kappa^*D$ 上；约束误差支于 $\{R+\kappa\le\rho\le R+\frac34\}$，大小 $O(\delta')$，在 $S_{R+\kappa}$ 上无穷阶为零。在 $\Omega_\kappa=\{R+\kappa<\rho<R+1\}$ 上无 KID，用 Chruściel–Delay gr-qc/0301073 Theorem 5.6 与 Prop. 5.7（幂权）修正；常数对 $\kappa$ 一致，因为 $\Omega_\kappa$ 经 $\phi_\kappa$ 型微分同胚化为固定区域。修正后得 $C^{k}$ 真空初值，$k$ 可预先取大，与 $D$ 相差 $O(\delta')$，在 $B_{R+\kappa}$ 上等于 $\phi_\kappa^*d'$，除 $S_{R+\kappa},S_{R+1}$ 外光滑。固定 $\kappa$，在这两张球面附近磨光，误差任意小、紧支于 $\{R+\kappa/2<\rho<R+\frac32\}$ 内部，再用指数权的 Theorem 5.9 与 Cor. 5.11 在 $\{R+\kappa/4<\rho<R+2\}$ 上修正，得光滑真空初值 $D'$，在 $\rho\ge R+2$ 处等于 $D$，$D'\in\mathcal O$（$\delta'$ 小），$r_R(D')=\phi_\kappa^*d'|_{B_R}\to d'$（$\kappa\to0$）。∎
**(γ) (i) 的证明.** 只需对闭无处稠密的 $N$。若 $r_R^{-1}(N)$ 含开集，则含 $\mathscr U_R$ 的非空开子集 $\mathcal O$，$\overline{r_R(\mathcal O)}\subset N$ 无内点，与 (β) 矛盾。
**(δ) (ii) 的证明.** （下面用到 $\mathscr U_R$ 有可数基，适用于 $\mathscr D_*$ 与 $\mathscr X$。I2 席的空间 $\mathscr Y$ 不可分，改用《稿_总纲.md》引理 4.3(ii) 的证明，那里不需要可数基。）*事实*：对开集 $\mathcal O\subset\mathscr U_R$，$r_R(\mathcal O)$ 在 $\Gamma=\mathrm{int}\,\overline{r_R(\mathcal O)}$ 中剩余。否则因 $r_R(\mathcal O)$ 是解析集、有 Baire 性质，存在开集 $\Gamma'\subset\Gamma$ 使 $r_R(\mathcal O)\cap\Gamma'$ 贫乏；$\mathcal O'=\mathcal O\cap r_R^{-1}(\Gamma')$ 非空开，被可数个 $r_R^{-1}(N_j)$（$N_j$ 闭无处稠密）覆盖，由 Baire 其一含开子集，与 (γ) 矛盾。现设 $r_R^{-1}(A)\cap\mathscr U_R\cap\bigcap_nW_n=\emptyset$，$W_n$ 为 $\mathscr U_R$ 的开稠子集。取 $\mathscr U_R$ 的可数基 $\{\mathcal O_k\}$。$\overline{r_R(\mathcal O_k\cap W_n)}\supset r_R(\mathcal O_k)$，故由事实 $E_{k,n}=r_R(\mathcal O_k)\setminus r_R(\mathcal O_k\cap W_n)$ 贫乏。若 $d\in r_R(\mathscr U_R)\setminus\bigcup E_{k,n}$，则每个 $W_n$ 在纤维 $r_R^{-1}(d)\cap\mathscr U_R$（Polish，非空）中稠密，故 $\bigcap_nW_n$ 与该纤维相交，$d\notin A$。∎

### 5.5 进一步分型：球型与贯穿类光型
图卡 $V$ 的图上一点 $p$，按 G 席分为 **(F) 首点**（一切过去极限因果曲线都立刻进入 $V$；“极限曲线”指 $V$ 中从 $v_k\to p$ 出发的过去因果曲线的极限，不限于竖线上的 $v_k$）与其余情形；若某条极限曲线 $\xi$ 在高度 $-a_0$ 处仍在图上，则它在 $0\le a\le a_0$ 整段在图上（否则 $\xi(a)\in V$，$V$ 为过去集，推出 $\xi(a_0)\in V$）。所以非首点必是图内一段因果极限曲线的未来端点；图非时序，故称它为图内的零生成元（在图可微处切平面为类光）。

称边界图卡 $V$ 为**球型**，若有紧球 $S\subset I^+(\Sigma)$（$\mathbb B$ 的光滑嵌入，类空，在 $M$ 中无因果关系），使 $V\subset D^+(\mathrm{int}S)$ 且 $J^-(V)\cap S$ 含于 $\mathrm{int}S$ 的紧子集。若另外 $J^-(V)\cap J^+(S)$ 含于一个 $|g-\eta|\le\varepsilon$ 的图卡，称为 **$\varepsilon$-球型**。称为**贯穿类光型**，若图上**每**点都是图内一条零生成元的未来端点，且该生成元向过去一直延到图卡侧面（图处处由贯穿图卡的零生成元织成，即局部为 Cauchy 视界型超曲面）。

**引理 K4（对任意延拓的任意边界图卡成立，不设强局部、不设泛型）.** (i) 若图上有首点 $p$，则对任意 $\varepsilon>0$ 图卡含一个 $\varepsilon$-球型子图卡；特别地首点及其附近的边界点都是局部的。(ii) 或者图卡含一个贯穿类光型子图卡，或者首点集在图上是稠密 $G_\delta$。
球型图卡必是强局部的（$J^-(V)\cap\Sigma\subset J^-(S)\cap\Sigma$ 紧）。所以下文“球型/贯穿类光型”的定义都用于任意边界图卡。
*(ii) 的证.* 令 $\Lambda_k$ 为图上有长（高度差）$\ge1/k$ 的图内过去零生成元的点集。由 Arzelà–Ascoli（斜率 $\le1.1$，图闭）$\Lambda_k$ 闭；首点集是 $\bigcap_k\Lambda_k^c$，为 $G_\delta$。若它不稠密，则某开片含于 $\bigcup_k\Lambda_k$，由 Baire 定理某 $\Lambda_k$ 含开片；取尺寸远小于 $1/k$ 的子图卡，每点的生成元都贯穿它。∎
*(i) 的证.* 取 $p=0$ 处 $\tilde g=\eta$ 的坐标，缩小到 $|g-\eta|\le\varepsilon$。令 $\mathcal J_r=\overline{J^-_V(B_r(p)\cap V)}=\{x_0\le-w_r(x)\}$，$\mathcal J_p=\bigcap_r\mathcal J_r=\{x_0\le-w(x)\}$，$w_r\uparrow w$ 局部一致。$\mathcal J_p\setminus\{p\}$ 的点恰是极限曲线上的点，故首点性即 $\mathcal J_p\setminus\{p\}\subset V$，也就是 $x\ne0$ 时 $-f(x)<w(x)$。又 $(1-C\varepsilon)|x|\le w\le(1+C\varepsilon)|x|$。（不能只用竖线定义的 $\overline{P_p}$：度量仅连续时它可能严格小于 $\mathcal J_p$。）
*造 $S$.* 取小 $\delta$ 与 $\kappa$，$s(x)=\max\{(1-\kappa)w(x),\delta/2\}$（$|x|\le\delta$），$S=\{x_0=-s(x)\}$。由 $\{\delta/4\le|x|\le\delta\}$ 的紧性，$\kappa$ 小时那里 $-f<(1-\kappa)w\le s$；$|x|<\delta/4$ 时 $-f\le1.1|x|<\delta/2$。故 $S\subset V$ 紧。每个 $w_r$ 的图非时序，故 $d(x_0+w_r)$ 几乎处处为未来因果余向量；这是凸约束，$w_r\to w$ 时保持，故 $g^{-1}(d(x_0+w),d(x_0+w))\le0$ a.e.；而 $\lambda\mapsto g^{-1}(d(x_0+\lambda w),d(x_0+\lambda w))$ 是凸二次函数，在 $\lambda=0$ 处 $\le-\frac12$，故 $\lambda=1-\kappa$ 处 $\le-\kappa/2$；未来类时余向量构成凸锥，$\max$ 与磨光都保持它。磨光后 $S$ 光滑类空，是圆球 $\{|x|\le\delta\}$ 上的图。又 $S\cap\mathcal J_p=\{w\le\delta/2\}$，在 $\{|x|\le0.6\delta\}$ 内（磨光后略变）。
*依赖区域.* $w_r\to w$ 一致，故 $r$ 小时 $B_r(p)\cap V$ 中点的过去因果曲线在图卡内到达 $S$，交点在 $\{w\le\delta/2\}$ 的小邻域内。取 $p$ 附近、$S$ 之上的子图卡即可。
*$S$ 无因果关系（$\delta$ 小时）.* 否则有 $\delta_k\to0$ 与 $q_k,q_k'\in S_{\delta_k}$ 及从 $q_k$ 到 $q_k'$ 的因果曲线。$S$ 在图卡内是非时序图，故曲线离开图卡；从 $q_k'$ 向过去走，它在离开图卡（尺寸 $b$ 固定）之前留在 $V$ 中，且先到达高度 $-b/2$ 的点 $z_k$，然后才到 $q_k$。$q_k'\to p$，故 $z_k$ 子列收敛到 $z\in\mathcal J_p\setminus\{p\}\subset V$。取 $z^+\gg z$，则 $q_k\in J^-(z^+)\cap J^+(\Sigma)$，后者紧；但 $q_k\to p$ 离开 $M$ 的每个紧集，矛盾。∎

令 $\mathcal V(\mathbb B)$ 为闭单位球 $\mathbb B\subset\mathbb R^3$ 上光滑真空初值的空间。$\mathfrak I^{\mathbb B}_\varepsilon$：其 $D^+(\mathrm{int}\,\mathbb B)$ 有强局部图卡 $V$（可作 $C^0\cap W^{1,2}$ 延拓，过去落在 $\mathrm{int}\,\mathbb B$ 的紧子集中），且 $J^-(V)$ 直到 $\mathbb B$ 含于一个 $|g-\eta|\le\varepsilon$ 的图卡。（数据本身在 $C^k$ 中可以很大；“$\varepsilon$”只说时空在 $C^0$ 意义下接近平坦。）$\mathcal V^{emb}$：能作为某个 $M_D$（$D\in\mathscr D_*$）中球 $S$ 的初值、且 $S$ 可延为稍大的球、外环上无 KID 者。

**定理 K5.** (a) 固定 $\varepsilon$。若 $\mathfrak I^{\mathbb B}_{2\varepsilon}\cap\mathcal V^{emb}$ 在 $\mathcal V(\mathbb B)$ 中贫乏，则 $\{D\in\mathscr D_*:M_D\text{ 有 }\varepsilon\text{-球型图卡}\}$ 贫乏；反之若 $\{D:M_D\text{ 有强局部图卡}\}$ 贫乏，则每个 $\mathfrak I^{\mathbb B}_\varepsilon\cap\mathcal V^{emb}$ 贫乏。
(b) 固定任意 $\varepsilon>0$。在 $\mathscr D_*$ 中，$\mathbf{SCC}_*$ 等价于下列三条同时成立：
 - **(B)** $\mathfrak I^{\mathbb B}_\varepsilon\cap\mathcal V^{emb}$ 贫乏：单位球上的泛型真空初值，其 $D^+$ 不能在 $C^0$ 接近平坦的图卡中越过一整片边界作 $C^0\cap W^{1,2}_{loc}$ 延拓；
 - **(N)** 对每个 $R$，泛型 $d\in\mathcal V_R$ 的 $D^+(d)$ 没有贯穿类光型的强局部图卡；
 - **(DV)** $\mathrm{DV}$ 贫乏。

*证.* (a) 令 $Z$ 为 $(D,S)$ 之集，$D\in\mathscr D_*$，$S:\mathbb B_2\to I^+(\Sigma)\subset M_D$ 为像类空、无因果关系的光滑嵌入。经 $\Phi_D$（§4.2），$Z$ 局部同胚于 $\mathcal U(D_0)\times$（$C^\infty(\mathbb B_2,M_{D_0})$ 的开集），故 $Z$ 第二可数、为 Baire 空间，$\pi_1(D,S)=D$ 局部是投影。$\pi_2(D,S)$ 为 $S|_{\mathbb B}$ 上的初值。$Z^\circ\subset Z$：外环 $\mathbb B_2\setminus\mathbb B$ 上无 KID；它开，且由 5.4(α) 的论证用于过 $S$ 的 Cauchy 面而稠（紧支扰动沿依赖区域演化回 $\Sigma$，仍是紧支小扰动）。$\pi_2$ 在 $Z^\circ$ 上近开：证明同 5.4(β)，在过 $S$ 的 Cauchy 面上做，再演化回 $\Sigma$。于是引理 K3 (i)(ii) 对 $\pi_2|_{Z^\circ}$ 成立，对 $\pi_1$ 是 Kuratowski–Ulam 定理。
*前半*：$\pi_2^{-1}(\mathfrak I^{\mathbb B}_{2\varepsilon})$ 贫乏，故对泛型 $D$，使 $\pi_2(D,S)\in\mathfrak I^{\mathbb B}_{2\varepsilon}$ 的 $S$ 之集在纤维中贫乏。若 $D$ 有 $\varepsilon$-球型图卡，球为 $S$，则 $S$ 的 $C^\infty$ 小变动 $S'$ 仍有 $V\subset D^+(\mathrm{int}S')$、过去落在紧子集内，且到 $S'$ 为止仍在 $|g-\eta|\le2\varepsilon$ 的图卡中，即这种 $S'$ 含非空开集，矛盾。
*后半*：若 $\pi_2(D,S)\in\mathfrak I^{\mathbb B}_\varepsilon$，则图卡的过去落在 $\mathrm{int}S$ 的紧子集中，$J^-(V)\cap\Sigma$ 相对紧，由定理 K2 证明 (2) 的粘合，$M_D$ 有强局部图卡。故 $\pi_2^{-1}(\mathfrak I^{\mathbb B}_\varepsilon)$ 贫乏，由引理 K3(ii) 得结论。
(b) 由引理 K3 与 $\{D:M_D$ 有强局部图卡$\}=\bigcup_Rr_R^{-1}(\mathfrak I_R)$，(LOC$^w$) 等价于该集贫乏。$\Rightarrow$：定理 K2(b)、(a) 后半，以及贯穿类光型是强局部图卡的一种。$\Leftarrow$：由引理 K4，有强局部图卡的 $D$ 或有贯穿类光型图卡，或（含首点）有 $\varepsilon/2$-球型图卡；两类由 (N) 与 (B)（(a) 前半）贫乏，再用定理 K2(b)。∎

**定理 K6（主化约；任意拓扑）.** 设 $\mathscr X$ 为光滑完备渐近平坦真空初值的 Polish 空间，拓扑细于 $C^\infty_{loc}$，且 5.4 的论证适用（特别地 $\mathscr X=\mathscr D_*$）。固定任意 $\varepsilon>0$。则
$$\mathbf{SCC}_{\mathscr X}\iff\text{(B)}\ \text{且}\ \text{(N}^+_{\mathscr X}):\ \text{泛型 }D\in\mathscr X\text{ 的 }M_D\text{ 没有 }C^0\cap W^{1,2}_{loc}\text{ 延拓含贯穿类光型图卡}.$$
*证.* 逐点地，引理 R 与 K4 给出：任何真延拓有 $\varepsilon/2$-球型图卡或贯穿类光型图卡。$\Leftarrow$：前者的 $D$ 由 (B) 与 K5(a) 前半贫乏，后者由 (N$^+$) 贫乏。$\Rightarrow$：(N$^+$) 平凡；(B) 由 K5(a) 后半（球型给出 $M_D$ 的真延拓）。∎
这里 $\mathrm{DV}$ 不再单列：$\mathrm{DV}$ 图卡没有首点（首点附近全是局部点），故由引理 K4(ii) 含贯穿类光型子图卡。于是**可见的 Cauchy 视界、局部裸奇性的视界、稠密可见型，都归入 (N$^+$)；其余一切边界（含全部类空边界）归入单位球命题 (B)**。在 $\mathscr D_*$ 中，定理 N′ 又使 (N$^+$) 的图卡几乎处处为局部点。

**加强 K6′（(N$^+$) 可再减弱）.** 定理 K6 中 (N$^+$) 可换成更弱的
 (N$^{++}$)：泛型 $D$ 没有这样的延拓，其 $\partial^\pm\iota(M)$ **处处没有首点**。
此时每个边界点都在一条完全位于 $\partial^+$（或 $\partial^-$）的因果曲线上，向过去（未来）只要端点仍在 $\partial^+$ 上就可继续，不会在延拓内部“起步”。
*证.* 若某个延拓有首点，引理 K4(i) 给出球型图卡，这种 $D$ 由 (B) 贫乏。其余可延拓的 $D$ 都属于 (N$^{++}$) 排除的集合。反向平凡。∎
所以带尖点的局部裸奇性，只要尖点本身落在延拓里，就归 (B)；(N$^{++}$) 只含尖点不在延拓里的视界（全局审视中的 (N2)）、囚禁型 (N3) 与可见型。

**定理 K7（弱类中的完全等价；用 M 席定理 6）.** 弱延拓类：图卡只要求 $|g-\eta|\le\varepsilon_0$、$\Gamma\in L^2$，不要求连续。在 $\mathscr D_*$ 中：泛型初值没有弱延拓 $\iff$ 不存在稳定局部奇性（M.md 定义：某基本开球 $\mathcal U$ 中**每个** $D$ 以同一 $(x,v,n)$ 有弱局部延拓）。
*证.* 定理 N′ 的证明只用到 $|g-\eta|\le\varepsilon_0$ 与 $\int|\partial g|^2\le n$（密度点处缩小图卡不需要重新规范化），故对弱图卡成立：泛型 $D$ 的弱图卡中几乎每点是局部的。若弱可延拓集非贫乏，则有局部点的弱可延拓集非贫乏，M 定理 6 (i)$\Rightarrow$(ii) 给出稳定局部奇性。反之 $\mathcal U$ 非贫乏。∎
这是目前唯一两个方向都成立、且右端只谈局部奇性的陈述；代价是换成弱类。对原题的 $C^0\cap W^{1,2}_{loc}$ 类，由弱类包含原类得到单向：**没有稳定局部奇性 $\Rightarrow\mathbf{SCC}_*$。** 用 L.md §41 的记号：在 $\mathscr D_*$ 中 (VS) $\Rightarrow$ 整个原猜想，而不只是其局部部分；弱类中二者等价。(VS) 对每个开球只需要**一个**初值。 依赖 M.md 引理 6.1（弱极限仍可延拓）；本席逐步读过，步骤 1、2、3（含单射性）复算无误；步骤 4 的 John–Nirenberg 型迭代只核了思路。

**含义.**
0. (B) 与初值拓扑、无穷远无关（$\mathcal V^{emb}$ 形式上依赖空间，但有好环的 $D$ 可在 $J^-(S)$ 之外换尾而不改变 $S$ 的初值，故对含 $\mathscr D^\infty$ 的各空间在贫乏集意义下相同），只有 (N$^+$) 依赖拓扑的选择。只需处理**整片**由贯穿零生成元织成的边界与**整片**由单位球决定的边界，不再需要几乎处处的分类。
1. 若原猜想在 $\mathscr D_*$ 中为假，除去 $\mathrm{DV}$，必在非贫乏多的初值上出现**整片开的**局部边界，过去落在紧集里，而且要么整片由**贯穿图卡的零生成元**织成（Cauchy 视界型），要么由单位球上的初值决定，时空在一个图卡中 $C^0$ 接近平坦，且首点在图上稠密。攻 (N2)/(N3) 的席位因此可以**假设整个图卡是贯穿类光型**，不必只在正测度集上工作；攻 (CR_ae) 的席位可以假设一切发生在 $C^0$ 接近平坦的单位球的依赖区域内。注意后一情形中非首点仍可能有正测度，那里的生成元都很短。
2. (B) 不含 $\Sigma$、$R$、无穷远、俘获面；拓扑是唯一无歧义的 $C^\infty(\mathbb B)$。单位球上小尺度裸奇点及其附近的视界也算在 (B) 内（只要裸奇点本身在图上）。
3. 若图卡中首点集有正 $\mathcal H^2$ 测度，还可要求归一化后 $\int|\Gamma|^2\le\varepsilon$（$\{\limsup r^{-2}\int_{B_r}|\tilde\Gamma|^2>0\}$ 为 $\mathcal H^2$-零集）。

---
## 6. 定理 T：几乎每个局部边界点处，远处能到达的部分是超多项式薄的
这一节收窄 (LOC$^s$) 与 (LOC$^w$) 之间的差。记 $\mathfrak v_T(x_0,r)=\int_{B_r(x_0)}u_T\,dx$，即 $V\cap J^+(A_T)$ 在 $x_0$ 上方 $r$-管中的四维体积；$x_0\in L_T\iff u_T(x_0)=0$。

> **定理 T.** 存在 $\mathscr D_*$ 的剩余集，使其中 $D$ 的任何 $C^0\cap W^{1,2}_{loc}$ 延拓、任何边界图卡中，几乎每个 $x_0$ 满足：对每个 $N$ 存在 $T$ 与 $r_0>0$，$\mathfrak v_T(x_0,r)\le r^N$（$r<r_0$）。从而 $\sup_{B_r(x_0)}u_T\le Cr^{N/4}$。

即：对几乎每个边界点 $p$ 与每个 $N$，有紧球 $B_T$，使 $p$ 附近的 $V$ 除去厚 $O(r^N)$ 的尖角外都在 $D^+(B_T)$ 中。$u_T$ 为 Lipschitz 时本来只有 $o(r)$（密度点）。

**推论.** 令 $\mathfrak L_R^{N}$ 为 $\mathfrak L_R$ 中另外满足“存在 Lipschitz 函数 $f\ge f_G$，使正测度多的上述 $x$ 有 $\sup_{B_r(x)}(f-f_G)\le r^N$（小 $r$）”者。若对某个 $N$ 与一切 $R$，$\mathfrak L^N_R$ 贫乏，则 $\mathbf{SCC}_*$ 成立。（定理 K2(1) 的证明取 $R\ge T$；$R$ 可数。）同样，定理 K2(b) 中的 $\mathrm{DV}$ 可换成其中满足定理 T 结论的子集。

### 6.1 小尺度的图卡比较
**引理 S.** 设 $V,V''$ 为 $(b,\varepsilon_0,\varepsilon_1)$ 型图卡（$|g-\eta|\le\varepsilon_0$，$\int|\Gamma|^2\le\varepsilon_1b^2$），在公共过去集 $\mathcal C=M_D\setminus J^+(A_t)$ 上按引理 C 比较，$\varphi$ 为坐标转换。有 $\mathrm{Bad}\subset B_{1.4b}$，$|\mathrm{Bad}|\le C\varepsilon_1^{1/2}b^3$，与普适常数 $C_1$：若 $u_t\le C r$ 于 $B_{10r}(x_0)$，$r\le b/C$，且 $B_r(x_0)\not\subset\mathrm{Bad}$，则有仿射 Lorentz 映射 $\Lambda$，线性部分 $\le C_1$，使在 $\mathcal C$ 中位于 $\{|x-x_0|\le4r\}$、距图深度 $\le C'r$ 的点上 $|\varphi-\Lambda|\le C_1\varepsilon_0r$。
*证.* $\mathrm{Bad}$ 取自 L §14(2)：$x\notin\mathrm{Bad}$ 时整条竖线 $c_x\cap\mathcal C$ 上 $|D\varphi|\le C_1$。取 $x_1\in B_r(x_0)\setminus\mathrm{Bad}$，在 $c_{x_1}$ 上取深度约 $C''r$、$C''r/2$ 的两点 $a\ll a'$（$C''$ 大于 $C$ 的固定倍数，故在 $\mathcal C$ 内）。$|\varphi(a)-\varphi(a')|\le C_1r$，由菱形引理 $\varphi$ 把 $J^+(a)\cap J^-(a')$ 映入 $V''$ 中直径 $\le C_1r$ 的菱形。在其中取时序链 $a=p_0\ll p_1\ll\dots\ll p_4\ll a'$，$p_i-p_{i-1}$ 线性无关、长 $\simeq r$。链中任意两点有时序关系，时间分离在两图卡中相同，故 $w_i=\varphi(p_i)-\varphi(p_0)$ 与 $v_i=p_i-p_0$ 的 $\eta$-Gram 矩阵相差 $\le C_1\varepsilon_0r^2$，而 $|w_i|\le C_1r$。于是把 $v_i$ 映为 $w_i$ 的线性映射与某个 Lorentz 映射相差 $C_1\varepsilon_0$，其范数 $\le C_1$。对所述区域中的 $q$，取链足够深使 $p_i\ll q$；五个时间分离相等再由五点定位给出 $|\varphi(q)-\Lambda q|\le C_1\varepsilon_0r$（$C_1$ 逐次换大）。∎

### 6.2 定理 T 的证明
固定 $N$，$J=4N+1$。令 $\varepsilon_0,\varepsilon_1$ 小，只依赖 $J$。称 $x_0$ 为 $N$-坏点，若它是局部的，且对**每个** $T$，$\limsup_{r\to0}r^{-N}\mathfrak v_T(x_0,r)=\infty$。$\mathfrak v_T$ 对 $T$ 递减，故不是坏点就满足结论。设坏点集 $Y$ 在某图卡中正测度。在 $Y$ 的密度点中取 $\int_{B_\rho}|\tilde\Gamma|^2=o(\rho^3)$ 者为原点（L §14(1)）并规范化，得 $(b,\varepsilon_0,\varepsilon_1)$ 型图卡，$|Y\cap B_{b/8}|\ge\frac12|B_{b/8}|$（线性换坐标只改变 $r$ 的常数倍，$N$ 换成稍小的数）。类 $E_i$：有该型图卡，板位置在 $\mathcal N_i$；$E_i^Y$：另有 $|Y\cap B_{b/8}|\ge\frac12|B_{b/8}|$。要证 $E_i^Y\cap\mathscr G_\infty$ 无处稠密。取开集 $\mathcal O$ 与 $D\in\mathcal O\cap E_i^Y\cap\mathscr G_\infty$，图卡 $V$。

**(1) 固定 $T$.** 取好环半径 $T\ge J$ 大，使 $\mathcal O$ 只在 $B_T$ 内检验 $C^k$ 范数，且 $Y'=Y\cap L_T\cap B_{b/8}$ 有 $|Y'|\ge\frac14|B_{b/8}|$（$L_T\uparrow$）。由 I 命题 1，存在 $\varepsilon'=\varepsilon'(\mathcal O,T)>0$：在 $S_t$（$t\in[T,2T]$）上强度 $\mathsf a_0$ 满足 $n(F)\le\varepsilon'$、$\int\mathsf a_0^2\le\varepsilon'$ 时 $D_s\in\mathcal O$（$s$ 小）；这里 $n(F)=\sum_\rho\big(\rho^{-1}\sup_x\int_{S_t\cap B_\rho(x)}\mathsf a_0^2\big)^{1/2}$，对 $\mathsf a_0$ 次可加，且 $\mathsf a_0^2\le E$、$\int\mathsf a_0^2\le E\mathbf A$ 时 $n(F)\le C(E\mathbf A^{1/2})^{1/2}$。**此后 $T,\varepsilon'$ 不变，只让 $r\to0$。**

**(2) 覆盖.** 每个 $x\in Y'$ 有任意小的 $r$ 使 $\mathfrak v_{2T}(x,r)\ge r^N$。Vitali：任给 $\delta$，有有限个 $x_k\in Y'$、$r_k<\delta$，$B_{4r_k}(x_k)$ 互不相交，$\sum_kr_k^3\ge c\,b^3$。

**(3) 选层与时刻.** 令 $t_j=T(1+j/J)$，$\varrho_{k,j}=(2-j/J)r_k$，$y_{k,j}=\int_{B_{\varrho_{k,j}}(x_k)}u_{t_j}dx$。因 $u_T(x_k)=0$，$y_{k,0}\le Cr_k^4$；又 $y_{k,J}\ge r_k^N$。若一切 $j$ 都有 $y_{k,j}<r_k^{1/4}y_{k,j-1}$，则 $y_{k,J}\le Cr_k^{4+J/4}<r_k^N$，矛盾。故有 $j=j(k)$ 使 $y_{k,j}\ge r_k^{1/4}y_{k,j-1}$。
对 $t\in[t_{j-1},t_j]$，令 $\Theta_k(t)\subset S_t$ 为在割点前击中 $\Phi_k=\{|x-x_k|<\varrho_{k,j},u_t>0\}$ 上前沿的生成元，$\mathcal A^*$ 为首次击中处的面积元，$\Delta s_\theta$ 为由此向过去下降高度 $h_k=r_k/(2J)$ 的仿射长（这段留在 $|x-x_k|<\varrho_{k,j-1}$ 内），$\mathbf a_k=\int_{\Theta_k}\mathcal A^*$，$\mathbf v_k=\int_{\Theta_k}\mathcal A^*\Delta s$。由体积恒等式 (3.2) 用于该管，$\int_{t_{j-1}}^{t_j}\mathbf v_k\,dt\le Cy_{k,j-1}$，故对该区间中至少一半的 $t$，$\mathbf v_k(t)\le CJT^{-1}y_{k,j-1}\le CJT^{-1}r_k^{-1/4}y_{k,j}$。对 $j$ 与 $t$ 用抽屉原理（权 $r_k^3$）：存在**公共**的 $t$ 与子族 $\mathcal F$，$\sum_{\mathcal F}r_k^3\ge c_Jb^3$，其中每个 $k$ 都满足此式。

**(4) 每管的几何.** 令 $U_k=\max_{\bar B_{\varrho_{k,j}}}u_t\le Cr_k$（因 $u_t(x_k)\le u_T(x_k)=0$）。同 I (6.2)：在最大点的 $cU_k$-球内前沿高度变化 $\le CU_k$，故 $\mathbf a_k\ge cU_k^2$；前沿非时序，故一条生成元在 $B_{2r_k}(x_k)$ 上的高度跨度 $\le Cr_k$，$|\Phi_k|\le Cr_k\mathbf a_k$，$y_{k,j}\le\int_{B_{\varrho_{k,j}}}u_t\le U_k|\Phi_k|\le Cr_kU_k\mathbf a_k$；向下再走高度 $r_k$ 得 $r_k\mathbf a_k\le Cr_k^3$。合起来（$T\ge J$）
$$\frac{\mathbf a_k^2}{\mathbf v_k}\ \ge\ c\,\frac{\mathbf a_k^2\,r_k^{1/4}}{y_{k,j}}\ \ge\ c\,r_k^{-3/4}\frac{\mathbf a_k}{U_k}\ \ge\ c\,r_k^{-3/4}\mathbf a_k^{1/2},\qquad r_k^{C_N}\le\mathbf a_k\le Cr_k^2 .\tag{6.1}$$

**(5) 脉冲强度.** 按 $r_k\in(2^{-i-1},2^{-i}]$、$\mathbf a_k\in(2^{-\alpha-1},2^{-\alpha}]$ 把 $\mathcal F$ 分成组 $g=(i,\alpha)$；对每个 $i$ 至多 $C_Ni$ 组。$K_g$ 为组内个数，$K_g\le C2^{3i}b^3$；$\mathbf A_g=\int\max_{k\in g}\mathbf 1_{\Theta_k}\mathcal A^*_k\,d\theta\le\min(K_g2^{-\alpha},C)$。取
$$E_g=c\,\varepsilon'^2\,i^{-6}\mathbf A_g^{-1/2},\qquad \mathsf a_0^2=\max_gE_g\max_{k\in g}\mathbf 1_{\Theta_k}\mathcal A_k^* .$$
则 $n(F)\le C\sum_g(E_g\mathbf A_g^{1/2})^{1/2}\le C\varepsilon'\sum_iC_Ni\cdot i^{-3}\le\varepsilon'$（$c$ 小，依赖 $N$），$\int\mathsf a_0^2\le\varepsilon'$。（光滑化与紧化如 D §6.5。）故 $D_s\in\mathcal O$。

**(6) 能量.** 设 $D_s\in E_i$，图卡 $V''$。$\mathcal F$ 中 $B_{r_k}(x_k)\subset\mathrm{Bad}$ 者权之和 $\le C|\mathrm{Bad}|\le C\varepsilon_1^{1/2}b^3\le\frac12\sum_{\mathcal F}r_k^3$（$\varepsilon_1$ 相对 $c_J$ 小）。对其余的 $k$，用引理 S：高度 $h_k$ 的因果位移在 $V''$ 中高度 $\ge c h_k/C_1-C_1\varepsilon_0r_k\ge c_Jr_k$（$\varepsilon_0$ 相对 $1/J$ 小）。不同 $k$ 的管不相交，同一生成元上的各段也不相交。由 (3.5)（除去 boost 大的任意小测度集，如 §3 第 5 步，对有限多个管同时进行）与 Cauchy–Schwarz、(6.1)，
$$C(\Gamma_0)\varepsilon_1b^2+o_s(1)\ \ge\ \sum_{k\text{ 好}}\int_{\Theta_k}E_{g(k)}\mathcal A^*_k\frac{(c_Jr_k)^2}{\Delta s_\theta}d\theta\ \ge\ c_J\sum_{k\text{ 好}}E_{g(k)}r_k^2\frac{\mathbf a_k^2}{\mathbf v_k}\ \ge\ c\,\varepsilon'^2\sum_{k\text{ 好}}i^{-6}\,\frac{r_k^{5/4}\mathbf a_k^{1/2}}{(K_g\mathbf a_k)^{1/2}} .$$
最后一个分式等于 $r_k^{5/4}K_g^{-1/2}\ge c\,r_k^{5/4+3/2}=c\,r_k^{-1/4}\,r_k^3$。所以右端
$$\ge\ c(N,b)\,\varepsilon'^2\ \inf_{r<\delta}\frac{r^{-1/4}}{\log^6(1/r)}\ \sum_{k\text{ 好}}r_k^3\ \ge\ c'(N,b)\,\varepsilon'^2\,\delta^{-1/5}.$$
$\varepsilon'$ 与 $\delta$ 无关，取 $\delta$ 小即矛盾。故某 $D_s\notin E_i$；开性同 §4.4。∎

*注 1（为什么停在多项式）.* 步数 $J$ 受 $\varepsilon_0J\ll1$ 限制，而图卡类须可数，故只能对每个固定 $N$ 做。
*注 2（与正则情形相容）.* 若边界附近几何正则，$\partial_tW_t$ 有正下界，$u_T(x_0)=0$ 推出 $x_0$ 附近 $u_{T+Cr}=0$，结论平凡。定理说的是：长时间**持续**存在的薄尖角需要蓝移，而大量尖角的蓝移被晚期脉冲检测到。
*注 3.* I 席定理 3 是对固定**可见**点令 $T\to\infty$；此处对几乎每个**局部**点固定 $T$ 令 $r\to0$，靠的是大量管子叠加。两者互不包含。

---
## 7. 首个实质缺口
就本席任务（定理 N′）：没有剩余的实质缺口。就原猜想：定理 K6 中的 (B) 与 (N$^+$)，都未证。就“把 (N$^+$) 也化为紧集命题”：在 $\mathscr D_*$ 中只差 $\mathrm{DV}$，即可见点稠密而零测的延拓。定理 T 与 I 席定理 3 说明此时可见部分在每个意义下都超多项式薄，但现有脉冲法排除不了单根可见“毛发”：约束方程的可解性要求束能量 $e\ll$ 束半径，而孤立可见点处能用的束半径与仿射长同阶（I §6 末）。

## 8. 未核实项
- Chruściel–Delay 定理与 BCS 定理的陈述已核原文；BCS Theorem 1.3 所用加权 $C^{k,\alpha}$ 拓扑与 $\|\cdot\|_*$ 的衔接、光滑化，只按本文 5.4(α) 的几句话处理，没有写成逐项估计。5.4(β) 中“对 $\kappa$ 一致”同样只给了理由。这些只影响 §5 中关于 $\mathcal V_R$、$\mathcal V(\mathbb B)$ 里“贫乏”的说法；若把“贫乏”改在 $\mathscr D_*$ 中用原像定义，定理 K2 不需要它们。
- 定理 N′ 的核查未做数值；D §8 已有的数值与符号核对未重跑。
- 定理 T、K2、K5、K6、引理 S、K4 只经本席一人推导。最该复查的是定理 T 的 (5)（$n(F)$ 对多尺度族的求和）与引理 S。
- I 命题 2 的 5° 引用 2009.08968 的估计编号，本席核对的是 1301.1072 的定理陈述，未逐条核对估计编号。

## 9. 试过并放弃的路线
0. *在可见管自身的尺度上比较，而不是与总能量 $n$ 比较*（启发式，可能对 (R1) 有用）。设可见点 $p$ 在时刻 $t$ 的剩余时间为 $U=u_t(p)$，并在窗口 $\tau$ 内只减半（$\tau_j=j^{-2}$，$U=2^{-j}$ 时总有这样的任意晚时刻，否则 $u$ 在有限时间内归零）。则半径 $U$ 的管中 $\Delta s\lesssim U^2/\tau$，$\omega\simeq\tau/U$。在 $S_t$ 上放半径 $U$、能量 $e=\varepsilon'U$ 的束仍满足约束可解性，到图卡里能量放大为 $\omega e=\varepsilon'\tau$，而同尺度的环箍阈值只是 $U$，所以它会在尺度 $U$ 上造成强聚焦，$\,\omega e/U=\varepsilon'\tau/U\to\infty$。这比“总能量超过 $n$”强得多，单根毛发也够用。两个障碍：(i) 它得到的是“扰动后该管被切断”，不是“扰动后不可延拓”，同时切断全部可见管要求管数 $\ll U^{-2}$，而计数论证（下面第 3 条）排除管数 $\gg U^{-2}$，恰在临界处相接，差对数；(ii) 另一图卡在单根管上的 boost 可以大于 $\varepsilon_0^{-1/2}$，此时 $|g-\eta|\le\varepsilon_0$ 对该管不含信息。
0′. *单根可见生成元、许多时刻的脉冲*（只算到量级）。沿图中极限生成元 $\xi$ 令 $\varphi_t(a)=u_t(\xi(a))$。按 $\varphi_t$ 减半的窗口逐个放能量 $\varepsilon'\varphi_t$ 的束，总束能量是几何级数；每窗增益约 $\varepsilon'h\tau_i$，$h$ 为 $\varphi_t(\cdot)$ 只加倍一次的高度，$\sum\tau_i=T$，$\varepsilon'\sim T^{-q}$。总增益 $\gtrsim T^{-q}\int_T^{2T}\frac{b\,dt}{1+\log(\varphi_t(b)/\varphi_t(0))}$。所以只剩“沿 $\xi$ 剩余时间之比超过 $\exp(T^{1-q-})$”的可见点，这比 I 席的条件 (6.3) 更接近内在条件，但仍不能对 $\mathrm{DV}$ 中的点排除。负责人已停掉可见例外集的压缩，故没有写全。
1. 证明 $\mathfrak L_R$ 非贫乏即 $\mathbf{SCC}_*$ 失败，从而得到只含紧集的完全等价：粘合 $M_D\cup U$ 在间隙点处要求把图卡越过 $F_R$ 延到 $M_D$ 中，间隙里的几何由 $B_R$ 外的初值决定，不受控。
2. 用 de Giorgi 型的可和缩盒（D 定理 B）排除 $\mathrm{DV}$ 中的单根可见管：时间方向的坍缩可用自适应窗口 $\tau=y^\kappa$ 处理（否则 $y$ 在有限时间内归零），空间方向需要高度 $h\to0$ 的段，而另一图卡在细管上的 boost 只在测度意义下受控，管的测度比坏集小，失败。
3. 用计数代替单管：数量 $K$、尺度 $r$、持续时间 $\tau$ 的管族总能量约 $K^{1/2}r\tau$，需要 $K\gg r^{-2}$。稠密的间隙总可以只有有限周长，恰在临界，得不到矛盾。（副产品，未写成证明：这个计数似乎给出可见集 Hausdorff 维数 $\le2$；因不影响终局，没有继续。）

## 10. 给其他席的接口
- 可直接引用：定理 N′（§2）；引理 C\*、R、K4；定理 K2、K5、K6、K6′、K7。
- 引用 (LOC) 时请写明是哪一个：D 的 (LOC)（$M_D$ 的延拓，等价）、(LOC$^s$)（紧集命题，充分）、(LOC$^w$)（紧集命题，必要，且对各种拓扑都必要）。
