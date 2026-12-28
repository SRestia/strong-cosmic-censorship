# R9 T　从内侧真空取得弱 Raychaudhuri 不等式

2026-12-27 UTC 11:08:27 新席接单，依 [R9 部署](R9-全局审视.md) 和 [原题](R1-全局审视.md)。只用物理侧真空。以下仿射高斯零图仍是额外的几何假设，不能假定在每个原题弱出口取得这种图。工作从 [R7-L §§1–2](R7-L.md) 起步。与该稿 §§3–9 相比，本稿不要求平移消失、内侧零叶族、全联络层界或锥差的角向导数界。以下强迹只按趋于边界的对数平均取，可以没有任何全联络有界层。

## 1　无需对边界取导数的恒等式

设
\[
 g=2\,dr\,dv+H\,dv^2+q_{AB}(dy^A+b^A dv)(dy^B+b^B dv),
 \qquad H|_{r=0}=0 .
\]
在 $r>0$ 内光滑真空，至底连续、非退化、局部 $W^{1,2}$，$q$ 正定。$b_0$ 不必为零。令 $x=(v,y)$，$\mu=\sqrt{\det q}$，$Y=\partial_v-b^A\partial_A$，$L=Y-H\partial_r/2$，并写
\[
 U=\tfrac12q^{-1}\partial_r q,\quad
 B=\tfrac12q^{-1}(\partial_vq-\mathcal L_bq-H\partial_rq/2),
 \quad \ell=\operatorname{tr}U,\quad\theta=\operatorname{tr}B,
 \qquad \omega^A=\tfrac12\partial_r b^A .
\]
帽为屏幕无迹部分，$d_y,\nabla_q$ 指角微分及对应梯度。另记
\[
 f=H_r,\qquad K=f-2\theta,\qquad D=f-\theta .
\]
这里 $K$ 不指高斯曲率。$\operatorname{div}_x,\operatorname{div}_y$ 用坐标体积。真空内侧有精确恒等式
\[
\begin{split}
 2\operatorname{div}_x(\mu\theta Y)-\partial_r(\mu HD)
  ={}&\mu(\theta^2-2|\widehat B|^2-f^2)\\
   &+\mu H(4|\omega|^2-2\operatorname{tr}(\widehat U\widehat B)-\ell D)
      -\operatorname{div}_y(\mu\nabla_q H+2\mu H\omega^\sharp).
\end{split}\tag{1}
\]
确实，由 R7-L (4) 有
\[
 2\operatorname{div}_g(\theta L)
   =\theta^2-2|\widehat B|^2-2f\theta
       -\Delta_q H-2\omega^\sharp(H),\quad
 K_r=2\operatorname{div}_q\omega^\sharp-4|\omega|^2+2\operatorname{tr}(UB).
\]
把 $\omega^\sharp(H)$ 分部后出现 $2H\operatorname{div}_q\omega^\sharp$，用第二式代入，再把 $\mu HK_r$ 的径向散度移到左侧。两处 $f\theta$ 相消，得到 (1)。

## 2　对数平均和两个单侧量

固定小 $a>0$，在任意内紧 $x$ 盘上取
\[
 w=(r+R)^{-1},\quad M=\log((a+R)/R),\qquad
 \langle u\rangle=M^{-1}\int_0^a w u\,dr,\qquad Z=H/(r+R).
\]
沿一列 $R\downarrow0$ 假定
\[
 \int\langle K^2\rangle\,dx=O(1),\qquad
 \int\langle H_+|\omega|^2\rangle\,dx=O(1).
 \tag{2}
\]
第二项在 $H\le0$ 时为零，有 $H_+=O(r)$ 时趋零。两个条件仅需在各内紧盘成立。取子列使 $\langle K\rangle\rightharpoonup K_0$ 于 $L^2$，并有局部非负测度极限
\[
  \mu_0\langle|K-K_0|^2\rangle\,dx\rightharpoonup\mathcal V,\qquad
  \langle\mu H_+|\omega|^2\rangle\,dx\rightharpoonup\mathcal T .
\]

**定理。** 迹 $\theta_0=\mu_0^{-1}\operatorname{div}_x(\mu_0Y_0)$ 及屏幕第二基本形式 $B_0$ 均有 $L^2_{\rm loc}$ 代表，后者按下文的半阶配对解释。成立分布不等式
\[
  2\operatorname{div}_x(\mu_0\theta_0Y_0)
  +\mu_0(2|\widehat B_0|^2+\theta_0^2+K_0\theta_0)
       \ \le\ \tfrac13\mathcal V+4\mathcal T .
 \tag{3}
\]
特别地，无源开片 $\operatorname{div}_x(\mu_0Y_0)=0$ 上，若 $\mathcal V=\mathcal T=0$，则 $B_0=0$。在任意这种无源片，即使不要求 $\mathcal V,\mathcal T$ 消失，二者之和的绝对连续部分也必须足以支付屏幕形变。纯奇异集中不能支付非零的 $L^2$ 形变。

## 3　估计径向误差

关键是 $Z$ 的平均与 $f$ 的相关项有准确系数。因 $\partial_r Z=w(f-Z)$，
\[
 \langle Z(f-Z)\rangle=Z(a)^2/(2M),\qquad
 \langle f-Z\rangle= Z(a)/M,\qquad
 \langle Z^2\rangle\le\langle f^2\rangle .
 \tag{4}
\]
第一式和 Cauchy 给最后一式。另由 $\ell=(\log\mu)_r$ 和 $\ell_r=-|U|^2$，
\[
  e(\delta)=\sup_{x}\int_0^\delta r|U|^2\,dr=o(1).
 \tag{5}
\]
这里及以后内紧盘可稍扩。$\ell$ 非增，负部一致有界，$r\ell(r)\le\log\mu(r)-\log\mu_0$。对 $-r\ell_r$ 分部即得 (5)。由 $H(0)=0$，逐线 $H(r)^2\le r\int_0^r f(p)^2dp$，且 $w$ 非增。交换积分即有
\[
   \int_0^\delta w H^2|U|^2\,dr
       \le e(\delta)\int_0^\delta w f^2\,dr . \tag{6}
\]
在 $\delta<r<a$ 的任一固定内带，所有平均误差都为 $O_\delta(M^{-1})$。

以 $\phi(x)=\eta^2$ 非负光滑紧支测试 (1)，径向用 $w/M$。在 $a$ 的端项是 $O(M^{-1})$。在零端，固定 $R$ 后以宽度 $\varepsilon$ 的平滑截断逼近，新增项趋零，因 $H/r,D\in L^2(dr\,dx)$。前者由径向 Hardy 不等式。角散度项的平均趋零，对 $\nabla_qH$ 再角分部一次，绝对代价至多
\[
  C M^{-1}\int |H/r|(1+|\partial_y q|+|\omega|)\,dr\,dx .
\]
于是
\[
\begin{split}
 \int\phi\langle\mu(2|\widehat B|^2+f^2-\theta^2-ZD)\rangle\,dx
  ={}& 2\int\langle\mu\theta Y\phi\rangle\,dx\\
   &+\int\phi\langle\mu H(4|\omega|^2
                -2\operatorname{tr}(\widehat U\widehat B)-\ell D)\rangle\,dx+o(1).
\end{split}\tag{7}
\]
先证明 $\int\phi\langle|\widehat B|^2+f^2+\theta^2\rangle=O(1)$。写
\[
 f^2-\theta^2-ZD
   =\tfrac34 f^2+\tfrac12Kf-\tfrac14 K^2-\tfrac12 Z(f+K).
 \tag{8}
\]
在此二次型前把 $\mu$ 换为 $\mu_0$，仅产生 $o_\delta(1)$ 乘 $\int\phi\langle f^2+K^2\rangle$ 与 $O_\delta(M^{-1})$，由 (4) 及连续性。由 (4)，平均 $\tfrac34 f^2-\tfrac12 Z f$ 至少为 $\tfrac14\langle f^2\rangle$。含 $K$ 项用 (2) 和 Young 不等式吸收。右边含 $U$ 项用 (6)，代价至多 $C\sqrt{e(\delta)}$ 乘待估量加 $O_\delta(M^{-1})$，也可吸收。第一项由 $|Y\phi|\le C|\eta|$ 控制，$\theta=(f-K)/2$，余下用 (2)。取 $\delta$ 充分小得界。此后先送 $R\to0$ 再送 $\delta\to0$，所有含 $U$ 的误差实际趋零，二次型系数可换为底值。

## 4　迹及正号

由 $\mu\theta=\operatorname{div}_x(\mu Y)-H\partial_r\mu/2$ 和 Hardy 界，
$\langle\theta\rangle\rightharpoonup\theta_0$ 于 $L^2$。于是 $\langle f\rangle,\langle Z\rangle$ 均弱趋于 $f_0=K_0+2\theta_0$，由 (4)。屏幕协变分量 $qB$ 的平均弱趋于
\[
  q_0 B_0=\tfrac12(\partial_v q_0-\mathcal L_{b_0}q_0).
\]
为说明配对，$q,b$ 在每个 $r$ 截面强半阶趋于底值。可在稍大盒上用 $W^{1,2}$ 延拓与平移连续性，再用固定平面迹定理。故 $b\,\partial_yq$ 等项按 $H^{1/2},H^{-1/2}$ 配对收敛，$H\partial_rq$ 的平均由 Hardy 趋零。由连续正定性即可升指标、取迹与无迹部。

记 $F=f-f_0,\ z=Z-f_0,\ k=K-K_0$。在 (8) 中减去底值后，线性项测试极限为零，且 $\langle z(F-z)\rangle$ 由 (4) 在局部 $L^1$ 趋零。故二次差项有如下等式，误差按局部 $L^1$ 理解，
\[
\begin{split}
 \left\langle\tfrac34 F^2+\tfrac12 kF-\tfrac14 k^2-\tfrac12 z(F+k)\right\rangle
   =\left\langle\tfrac34(F-z+k/3)^2+\tfrac14 z^2-\tfrac13 k^2\right\rangle+o(1).
\end{split}\tag{9}
\]
底值是 $-\theta_0^2+f_0\theta_0=\theta_0^2+K_0\theta_0$。回到 (7)，对屏幕项用 Jensen 和弱下半连续性，舍去 (9) 中两项非负平方和右边 $H$ 负部，得到 (3)。平方形式的非负测试已足够，可用 $\eta=\chi\sqrt{\phi+\varepsilon}$ 逼近通常非负测试，$\chi$ 在其支集邻域为一。证毕。

若在无源片有 $\mathcal V=\mathcal T=0$，由 (7)–(9) 还得到 $\widehat B,\theta,f-f_0,Z-f_0$ 的对数平均平方全部趋零。这是内侧真实量的结论。

## 5　完全切向的形变及另一个无层界判据

可以彻底消掉 (1) 的径向屏幕导数。设
\[
 C=B+HU/2=\tfrac12 q^{-1}(\partial_v q-\mathcal L_b q),\qquad
 u=\operatorname{tr}C=\mu^{-1}\operatorname{div}_x(\mu Y).
\]
则不要求 (2) 即有
\[
\begin{split}
 2\operatorname{div}_x(\mu\theta Y)-\partial_r\{\mu H(f-u)\}
   =\mu\{u^2-2|\widehat C|^2-f^2+4H|\omega|^2\}
       -\operatorname{div}_y(\mu\nabla_qH+2\mu H\omega^\sharp).
\end{split}\tag{10}
\]
只需在 (1) 两边同时加 $\partial_r(\mu H^2\ell)/2$，由 $\ell_r=-|U|^2$，右边的新增项恰是
$\mu Hf\ell+\mu H^2(\ell^2-|U|^2)/2$，将迹和无迹项分别配平方即得。

**推论。** 无源片上，若 $H=O(r)$ 且仅有 $\int\langle u^2\rangle dx\to0$，则 $B_0=0$。这里未要求任何法向导数有迹，也不要求 $K$ 有强迹。实际上只需
\[
   \limsup\int\phi\langle\mu(u^2-Zu)\rangle\,dx\le0
   \quad(\phi\ge0\text{ 内紧光滑})
   \tag{11}
\]
即可。式 (11) 允许未消失的膨胀振荡。

证明。照 (7) 用 $w/M$ 测 (10)。$\int\langle\mu\theta Y\phi\rangle$ 趋零，可直接以 $\mu\theta=\operatorname{div}_x(\mu Y)-H\partial_r\mu/2$ 先处理 $Y\phi$ 中的系数。如果只知道 (11)，因 $Z$ 一致有界，Young 不等式先给 $\int\phi\langle u^2\rangle=O(1)$，故可将 $\theta$ 换成 $u$ 再用 $\langle\mu u\rangle$ 弱趋零及 $Y$ 连续。$H|\omega|^2$ 的平均绝对值趋零。另一方面
\[
  \langle\mu(f^2-Zf)\rangle
    =\langle\mu(f-Z)^2\rangle+
      \frac{\mu(a)Z(a)^2-\int_0^a\mu_r Z^2\,dr}{2M}.
\]
最后一项在局部 $L^1$ 趋零，因 $Z$ 一致有界，$\mu_r$ 体可积。因此有直接的平衡
\[
 \int\phi\langle\mu(2|\widehat C|^2+(f-Z)^2)\rangle\,dx
    =\int\phi\langle\mu(u^2-Zu)\rangle\,dx+o(1). \tag{12}
\]
由 (11)，左侧趋零。按 §4 的半阶配对即得 $\widehat B_0=0$，无源式给其迹为零。若对 $u$ 有强零迹则由 $Z$ 有界自动有 (11)。证毕。

**适用范围及缺口。** (10) 对仿射图仅用原弱正则性及内侧真空。主定理和推论分别给出对数平均下的带缺陷符号及纯切向判据。一般原图尚未得到可保弱正则的仿射横截，也未证明 (2) 或 (11) 中的附加标量控制。无源只使 $u$ 分布趋零，不能据此将其平方删去。下一步可对 (10) 改用非仿射横截，或从真实回返的面积单调性检验 (11)。还未解决原题。本文未作新颖性判断。

UTC 11:08:27 接单，至 R9 轮界 11:33:34 共 25 分 07 秒。11:31:40 发起的 §5 推导落稿至 11:37:08 回显，实际自然经过 28 分 41 秒，无已知故障，不补时，跨界部分不重复计入后轮。
