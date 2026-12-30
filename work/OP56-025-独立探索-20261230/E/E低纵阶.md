# 入射剪切可沿生成线急变的情形

E 负责人，接 [E缩角管](E缩角管.md)。以下给一条不使用入射面上 $\partial_u^2\gamma,\partial_u^3\gamma$ 整程界的办法，重点是证明比较估计闭合。末端测量先保留原来的两个高阶界于终段，后文另作说明。全部结果均须入射面上相应的角向界等几何前提。这里 $S=B^{o(1)}$，$r=e^{-u/2}$，与前稿相同。

## 1　保留一阶，去掉入射方向的裸 Weyl

在缩角稿 §1 中对 $\gamma$ 的假设只用 $0\le i\le1$，固定 $k_0=16$，角导上限可取 $k_0+25$。依旧是 $r\partial_\theta$。取缩角稿 §2 的 $U=\partial_u+c,V=\partial_v$ 规范和所有撇号量。把以下量当作独立比较的分量：
\[
  (X,Y',Z,W,\bar Y'),\quad
  \mathcal A,\quad P,\quad\mathcal C_1=(\bar\eta',L_v).
\]
$\mathcal A$ 沿用缩角稿 (4)，$\eta'=r\eta,\ \bar\eta'=r\bar\eta$，$W$ 在本稿为重整曲率 $( -a K_\gamma,a\check\sigma)$，$\check\sigma$ 用 Dafermos–Luk (2.25)。故 $W=Z+P*Q$，星号只代表固定线性组合的代数缩并，有关精确符号由 Gauss 和旋度式给定。$\bar X$ 在下面的比较中彻底消失。参考量在首面由原稿的顺序恢复，直接跳过 $\bar X$，全程不需对 $P$ 求 $u$ 导数。

使用三行曲率能量
\[
       (UX,VY'),\qquad(UY',VZ),\qquad(UW,V\bar Y'). \tag{1}
\]
前两行同缩角稿，第三行用 Dafermos–Luk (3.7) 的 $U$ 侧和 (3.6) 的 $V\bar Y'$ 侧，$V\bar Y'$ 中把 $Z$ 写成 $W-P*Q$。记 $\mathcal D'$ 为 $r$ 倍角协变导数。与缩角稿相同的主部及权之外，第三行仅多出下列含导数的类型
\[
    UW:\ O(\mathfrak a\,P\mathcal D'\eta'),\qquad
    V\bar Y':\ O(P\mathcal D'Q+Q\mathcal D'P). \tag{2}
\]
$\mathfrak a=a/r^2$。其余零阶项只由上述保留量代数组合得到。$P$ 不用 $UP$，改用交叉 Ricci 式
\[
      \not D_V P=2\mathfrak a\,\mathcal D'_{(i}\bar\eta'_{j)}
           + 2\mathfrak a\,\bar\eta'_i\bar\eta'_j
           -aK_\gamma \delta_{ij}-\tfrac12(qP+pQ)_{ij},
          \qquad p=\mathrm{tr}P,\quad q=\mathrm{tr}Q . \tag{3}
\]
注意 $W$ 同时出现在 (1) 和 (3)，并始终满足代数关系。其余输运和交换仍同缩角稿，$\mathcal C_1$ 的 $U$ 输运不含 $\bar X$。

## 2　多一阶角导所需的四个辅助量

取
\[
  \pi=p/\mathfrak a,\qquad \tau=q/\mathfrak a,\qquad
  \mu=\mathrm{div}'\eta'+ Z_\rho/\mathfrak a,\qquad
  \bar\mu=\mathrm{div}'\bar\eta'+ W_\rho/\mathfrak a .
\]
其中 $\mathrm{div}'=r\,\mathrm{div}$，写号使 $V\eta'$ 中为 $-Y'$、$V(Z_\rho/\mathfrak a)$ 中为 $\mathrm{div}'Y'$，$U\bar\eta'$ 中为 $+\bar Y'$、$U(W_\rho/\mathfrak a)$ 中为 $-\mathrm{div}'\bar Y'$，即 Dafermos–Luk 的符号。用 $U\log r=-1/2$，
\[
         U\pi=-\pi-|P|^2/\mathfrak a,\qquad
         V\tau=-|Q|^2/\mathfrak a. \tag{4}
\]
先取一次 $D_i'=re_i$ 求导再比较两个解，故在其余 $k$ 次角微分时，平移差项至多需要 $k$ 阶 $\Delta(c/r)$。$\mathcal D'\log\mathfrak a=\eta'+\bar\eta'$，上式的 $D_i'\mathfrak a$ 不另损一阶。

乘积求导并用屏协变交换，两个质量量满足（只列含一阶角导的项）
\[
 \begin{array}{ll}
 V\mu: & O(Q\mathcal D'T'+ T'\mathcal D'Q),\\
 U\bar\mu: &-\bar\mu+ O(P\mathcal D'T'+T'\mathcal D'P),
 \end{array}\qquad T'=(\eta',\bar\eta'). \tag{5}
\]
其余项是保留量的零阶缩并。确实，散度与输运交换给 $Q\mathcal D'\eta'$ 或 $P\mathcal D'\bar\eta'$，以及 $\mathrm{Riem}^{\rm screen}(V,r e)$ 或 $\mathrm{Riem}^{\rm screen}(U,r e)$ 乘扭率；这两个屏曲率分别为 $O(Y'+QT')$ 和 $O(\bar Y'+PT')$。在 $U$ 式中两次 $r$ 的微分给 $-\mathrm{div}'\bar\eta'$，$U(W_\rho/\mathfrak a)$ 同理有 $-W_\rho/\mathfrak a$，二者合并为 $-\bar\mu$。散度中的 $\mathrm{div}' Y'$ 或 $\mathrm{div}'\bar Y'$ 恰被曲率式抵消。$U(W_\rho/\mathfrak a)$ 的其余导数项由 (2) 给出。此处选择两种不同的质量定义是为了同时免去 $\bar X$ 和多一阶的曲率导数。

由两条 Codazzi 及两条扭率旋度式，
\[
 \begin{array}{ll}
 \mathrm{div}'\widehat P=\tfrac12\mathcal D'p+O(\bar Y'+PT'),&
 \mathrm{div}'\widehat Q=\tfrac12\mathcal D'q+O(Y'+QT'),\\
 \mathrm{curl}'\eta',\ \mathrm{curl}'\bar\eta'=O((Z+P*Q)/\mathfrak a) .
 \end{array}\tag{6}
\]
故 $\mathcal D'P,\mathcal D'Q,\mathcal D'\eta',\mathcal D'\bar\eta'$ 可用 (4)–(6) 加权 Hodge 联合估计。$\mathrm{div}'$ 和 $\mathrm{curl}'$ 中的标架角联络是 $rD_{\rm ang}$，只用已列的 $k$ 阶量。

## 3　侧壁和角椭圆估计

在前稿收缩盘上取
\[
    \varphi=(h-v/\sqrt d)^2-|\theta|^2/r^2 .
\]
$d$ 是带宽，$1/S\le h\le 1$。除 $U\varphi=O(Sd)$ 的内盘可能为正外，其沿 $U,V$ 的衰减有利。更精确地，令 $z=\theta/r$，则 $U\varphi=-|z|^2+O(Sd |z|)$，$-V\varphi\ge h/\sqrt d$，$|D'\varphi|\le S|z|$。在 $|z|\ge h/4$ 时两项足以吸收曲率流中微分 $\varphi^2$ 的所有角项；更内处 $\varphi^{-1}\le S$，把角项作为 $S$ 乘配对量之积，$U\varphi$ 的正部消耗至多 $Sd$。这里 $V$ 方程不作零阶长边能量。

以下球面范数全部用 $d\nu=r^{-2}d\mu_\gamma$，以 $\mathcal H^j$ 记
$\sum_{i\le j}\|\varphi (D')^i f\|_{L^2(d\nu)}$，$\dot{\mathcal H}^j$ 取恰好 $j$ 阶。与前稿相同，先对低阶所有保留量假设与旧量相差不超过 $d^{1/2}$。则
\[
     \|f\|_{H'_{j-1}}\le S\|f\|_{\mathcal H^j},\qquad j\ge1. \tag{7}
\]
这是在径向对最后一阶以下的导数用 Hardy 不等式，内盘直接估计。在外环上以 $x$ 为到边距离，分部 $\int |g|^2 dx=\int (x)'|g|^2 dx$ 即得，另加内环截断代价。对标架分量的有序导数逐个使用，径向导是 $D'$ 的有界组合。因而加权阶丢一级即可作全盘闭合所需的低阶 Sobolev，不会在侧壁引入新的高阶假设。

**角 Hodge。** 对无迹二张量或一形式分别用散度或散度旋度系统。记 $Z_1$ 为任一待估计差，左边按新联络对分量作角导。以 $m$ 为缩角稿中的指数权，$\rho_*=\sqrt{|P^0(u,0,\theta)|^2+(1+L_*)^{-2}}$。对权 $w=1,m,m\rho_*$ 中任一个，固定 $u,v$ 时有
\[
 \|\sqrt w\,\varphi D'^{k+1} Z_1\|_2
 \le C_k\|\sqrt w\,\varphi D'^k\mathcal D'_{\rm Hodge}Z_1\|_2
       + S\big(\|Z_1\|_{H'_k}+\|\Delta {\rm coeff}\|_{\mathcal H^k}\big). \tag{8}
\]
对实际差方程，右端最后项收取标架、旋转及低阶乘积差。在使用分量证 (8) 时，直接对每个 $D'_I Z_1$ 施加一次 Hodge，把差分量视为新标架中的张量。角换阶涉及至多 $k$ 阶 $rD_{\rm ang}$，乘低阶量即可，旧角算子和新角算子之差作用在已知旧量上。带权的一阶估计可直接从二维 Weitzenböck 恒等式施于 $\varphi\sqrt w\,D'_I Z_1$ 得到，后者边界为零。主常数 $C_k$ 与 $S$ 无关；$r^2 K_\gamma$ 有界于 $S$，$D'(\varphi\sqrt w)$ 的大小亦至多 $S$，后者需未带 $\varphi$ 的 $k$ 阶项。这一项不能由 (7) 直接回代，须用下面的输运估计。实际用于 $P,Q$ 时先估无迹部，再加迹部，右端最高迹导取 $\mathfrak a D'\pi,\mathfrak a D'\tau$ 的 $k$ 阶，转回时用 $\mathcal D'\mathfrak a=\mathfrak a T'$。可以在 (4) 中直接以 $\mathfrak a D'\pi,\mathfrak a D'\tau$ 作变量，避免在最高阶系数上引入 $S$。第一式乘回后自乘为 $L_u$，第二式为 $L_v$。

**沿特征边的 Hardy。** 凡 $v=0$ 差为零的量 $G$，有
\[
  \|G\|_{L^2_{u,v,\nu}}\le S\sqrt d\,\|\varphi VG\|_{L^2_{u,v,\nu}} . \tag{9}
\]
在 $V\varphi\le-h/\sqrt d$ 上积分 $V(\varphi |G|^2)$，面积变化 $q$ 有界于 $S$，小项吸收即可。沿 $U$，有
\[
  \|G\|_{L^2_{u,v,\nu}}\le S\big(
       \|G|_{u=0}\|_{L^2_{v,\nu}}+\|\varphi G\|_{L^2_{u,v,\nu}}
             +\|\varphi UG\|_{L^2_{u,v,\nu}}\big). \tag{10}
\]
证明在 $|z|\ge h/4$ 外环用 $-U\varphi\gtrsim h^2$；为处理 $U$ 的面积项，可将 $S\int\varphi |G|^2$ 用无权量的小倍数和 $S\int\varphi^2|G|^2$ 估计。内盘直接用 $\varphi^{-1}\le S$。两式均可在任意前截矩形使用，因为上边通量符号有利。这使角 Hodge 即使在缩小且有侧壁的管上也能使用。


## 4　估计闭合

本节所有能量均对解的差取。先与首面冻结量比较，再与真旧解比较。继续使用缩角稿 §3 的初边 $A$、$V$ 方程参考残差 $H$，两次分别为 $(d,1)$ 和 $(A_0,0)$。冻结量满足所有角恒等式和所有 $U$ 方程，$V$ 方向的已知残差可微至所需角阶，因 (3) 不含 $UP$。短边上 $U$ 组的初差为 $O(Sd(A+H))$，曲率及质量初差可为 $O(S(A+dH))$。对 (4) 一次角微分后亦保有此界，按远脉冲 §6 选初片阶数时多留两阶即可。

记 $F_*,G_*$ 为 (1) 中各行左列和右列的正阶零通量范数之和，即与缩角稿 §3 对应，球范数用 $\dot{\mathcal H}^j$，$1\le j\le k$。$N=\|\Delta X\|_\infty$。以下记号中 $\Delta$ 一律省略：
\[
\begin{aligned}
 A_*&=\sup_v\|\mathcal A\|_{L^2_u\mathcal H^k},&
 P_*&=\sup_v\|P\|_{L^2_u\mathcal H^k},&
 C_*&=\sup_{u,v}\|\mathcal C_1\|_{\mathcal H^k},\\
 D_*&=\sup_{u,v}\big(\|(\mathcal A,P,Y',Z,W)\|_{\mathcal H^{k-1}}
                     +\|\bar Y'\|_{\mathcal H^{k-2}}\big),&
 T_*&=G_*+A_*+C_*+D_*+P_*,\\
 E_*&=\| (P,Q,\eta',\bar\eta')\|_{L^2_{u,v}\mathcal H^{k+1}} .
\end{aligned}
\]
$Y',Z,\bar Y'$ 都在 $G_*$ 中。特别地由 $W=Z+P*Q$，$\|\Delta W\|_{L^2_{u,v}\mathcal H^k}\le S\sqrt d\,T_*$，虽然它同时也是 $F_*$ 的一部分。此处及下文所有 $L^2_{u,v}$ 积分均在相应的收缩盘上。

先有
\[
\begin{split}
 A_*+D_*&\le S\{\sqrt d F_*+d(N+T_*+H)\},\\
 P_*&\le S\{\sqrt d E_*+d(T_*+H)\},\\
 C_*&\le S\{d(A+H)+G_*+P_*+A_*+D_*\},\\
 N&\le S(A+C_*+D_*). \tag{11}
\end{split}
\]
对 $A_*$ 直接积分各 $V$ 输运，其中 $X$ 用 $F_*,N$，$Y',Z$ 用 $G_*,D_*$；对 $D_*$ 的 $P$ 用 (3) 中 $\bar\eta'$ 的 $k$ 阶，$Y',Z$ 用 $V$ 方程，分别需 $X,Y'$ 的 $k$ 阶短边积分，$\bar Y'$ 的 $k-2$ 阶只需 $Z$ 的 $k-1$ 阶，$W$ 用代数关系。$P_*$ 用 (3) 的 $k$ 阶，故多出 $\sqrt d E_*$。$C_*$ 先逐点零阶、再沿 $U$ 以 $m\varphi^2$ 正阶能量，$\bar\eta'$ 的自乘为 $-1/2+O(|P|)$，$L_v$ 的源为 $Z,\mathfrak a T'^2$ 类，均如前稿。最后 $N$ 随 $U$ 输运。这些估计中在低阶作 Sobolev 时用 (7)，故取 $k\ge16$；$X$ 低阶同前稿由其 $U$ 方程另外恢复。未用到 $\partial_u P$。

下面核查多一阶费用。设
\[
   M_*=\sqrt d\,(T_*+F_*+A+H)+dN .
\]
则
\[
                        E_*\le S M_* .\tag{12}
\]
分以下步骤。

1. 在 (8) 中所需的四个未加权 $\|\Delta \cdot\|_{L^2_{u,v}H'_k}$ 之和不超过 $S(M_*+\sqrt d E_*)$。对 $P,Q,\eta'$ 用 (9) 于每个 $D'_I$ 的差。$P$ 需多一阶 $\bar\eta'$，给 $\sqrt d E_*$；$Q$ 用 $X$，给 $\sqrt d F_*+dN$；$\eta'$ 用 $Y'$，给 $d T_*$。其他代数项、换阶项和冻结残差均符合界。对 $\bar\eta'$ 用 (10)，其 $U$ 方向只需 $P,\mathcal A,\mathcal C_1,\bar Y'$ 的 $k$ 阶，初边和其余项至多 $S M_*$。这里 $G$ 取 $D_I'$ 作用在分量差上，交换场自身的系数不含额外导数。

2. $Q,\eta'$ 先用 (4)、(5) 沿 $V$ 估 $\mathfrak a D'\tau,\mu$，再用 (6)、(8)。初值在 $v=0$ 相同。定阶 $V$ 方程的右端至多含四个待估量的 $k+1$ 阶和其余已计量的 $k$ 阶，$X$ 即便出现也只用 $F_*+\sqrt d\,N$。沿 $V$ 的短积分在 $L^2_{u,v}$ 中给因子 $d$，故
\[
         \|\Delta(Q,\eta')\|_{L^2_{u,v}\mathcal H^{k+1}}
                        \le S(M_*+\sqrt d E_*).
\]
一阶 Hodge 的散度、旋度低阶项可能交叉涉及 $\bar\eta'$ 或 $P$，但都至多 $k$ 阶，已计费用。

3. 为估 $P$，先沿 $U$ 对 $\mathfrak a D'\pi$ 的 $k$ 阶差作能量。在 (4) 求导，唯一多一阶的项为 $-2P\cdot D'P$，其余最高自乘仅 $L_u$、$-1/2$、旋转和 $O(|P|)$。交换 $k$ 次同样成立，$r^2$ 的变化已经计入 $L_u$，归一化面积的 $+1$ 被交换衰减吸收。对两解差，最高多一阶项可写作新 $P$ 乘 $D'^{k+1}\Delta P$；系数差乘旧量给常规低阶项。由于 $|P|\lesssim\rho_*$，在 $m\varphi^2$ 能量上它所需的费用为
\[
 C(k)\|\sqrt{m\rho_*}\,\varphi D'^{k+1}\Delta P\|_{L^2_{u,v,\nu}}^2 .
\]
用 (8) 取 $w=m\rho_*$，及 (6)，此量至多为同权的 $D'^k\Delta(\mathfrak a D'\pi)$ 平方乘**绝对的** $C'(k)$，加 $S(M_*^2+dE_*^2)$。取定义 $m$ 的指数系数大于该绝对常数，便由 $U m$ 吸收。所有 $S$ 倍的已知乘积差用 Young 不等式分配到 $\rho_*$ 阻尼，$\rho_*^{-1}\le 1+L_*$ 不造成额外增长。由 $m,\rho_*$ 及逆至多 $S$ 再用 (8)，得 $P$ 的 $L^2_{u,v}\mathcal H^{k+1}$ 至多 $S(M_*+\sqrt d E_*)$。

4. 最后对 $\bar\mu$ 用 (5)。$P,\eta'$ 的多一阶已得，唯一需吸收的是 $P\mathcal D'\bar\eta'$。用 $w=m\rho_*$ 的 (8) 和 $\mathrm{div}'\bar\eta'=\bar\mu-W_\rho/\mathfrak a$，与步骤 3 相同，能量中最高自乘只花费 $C(k)\rho_*$。初边 $\bar\mu$ 允许 $O(S(A+dH))$，按 $v$ 积分给 $\sqrt d$。这给 $\bar\eta'$ 的同一上界。合并并吸收 $S\sqrt d E_*$ 即 (12)。

以上步骤 3、4 只需对恰好 $k$ 阶作加权能量，较低阶质量或迹导本身均已由 $T_*$ 的 $k$ 阶控制。对 (8) 中差系数引起的高阶乘低阶项，先验低阶界保证 $S$ 上界。对 (4) 先求一阶角导再取差这一顺序特别重要，它使 $U$ 的平移系数在所有式子都只需 $k$ 阶。

最后，曲率能量为
\[
   F_*^2+G_*^2\le S\left\{
     d(A^2+N^2)+\sqrt d F_*T_*+d T_*^2
          +dH(G_*+D_*)+\sqrt d T_* E_*\right\} .\tag{13}
\]
前稿的证明逐项适用，旁加的侧壁权由 §3 处理，(2) 的体项由 $\|\Delta W\|_{L^2_{u,v}\mathcal H^k}$ 及 $\|\Delta\bar Y'\|_{L^2_{u,v}\mathcal H^k}$ 均为 $O(S\sqrt d\,T_*)$ 得最后一项，故不需把 $E_*$ 无小因子乘 $F_*$。用 (11)、(12) 消去 $E_*$，再用 $T_*\le S(G_*+\sqrt d F_*+d(A+H))$、$N\le S(A+T_*)$，即
\[
         F_*+T_*\le S(\sqrt d\, A+dH),\qquad N\le S(A+dH).
\]
这里 $dH$ 项用 Young 吸收，所有纯齐次长边项已在 $m$ 权中处理。与缩角稿 §3 一样，用 $X$ 输运恢复低阶 $\mathcal H^{k-2}$，加 (7) 闭合暂假。因 $k=16$，在逐点使用至多 $\lfloor k/2\rfloor+1$ 阶时，最低的 $k-2$ 阶仍留有足够余量。对固定 $B$ 的延续，可由 $V\bar X$ 方程从首面光滑数据恢复 $\bar X$ 的低阶界，允许依赖该 $B$ 的任意常数，然后采用未重整全曲率系统延续。没有用未受控的 $U P$ 在任何统一常数中作估计。

在 $u$ 终段另有 $\partial_u^2\gamma,\partial_u^3\gamma$ 及其缩放角导界时，裸 $\bar X$ 从 $V$ 方程和局部首面值恢复，包括 $U\bar X$。$U$ 微分时 $UP$ 已由 $\bar X$ 给出，$U\bar Y'$ 用含 $\mathcal D'\bar X$ 的 Bianchi 式。$V X$ 在全程用 $V$ 微分 $UX$ 再沿 $U$ 输运，$VP$ 由 (3) 给，余项仍与缩角稿相同。故只在终段另假 $\gamma$ 的两阶额外控制便有该稿 §4 的全部结论。尚未在一般情形获得入射面几何假设。
