# R05　以 Green 函数变动入射面，控制每个抛物角帽的真实四体积

接 004 [零平面](../004/R05-真外锥的零平面标定.md)（Z）和[双面实测](../004/R05-共同外锥的双面实测.md)（W），使用 Z (17) 及 W (1)(4)。沿用[指定一张近零平面 §6](R05-指定一张近零平面与留程二次矩.md)的小角帽约定。这里的截口不靠 §1–5 的逆演，直接由 Z 和 W 改。未对 Z、W 的上游作独立终审。

固定本端无中心开过去 P，\(C_A\) 上 \(D_A(P)\) 在一足小帽内，\(U=P\cap I^+(F_A)\)。用 \(v\) 作原外部入射坐标，\(\theta\) 是 \(C_A\) 的出射末角标号。对 \(p\in U\) 定义
\[
  r(p)=\max\{v:(v,\theta)\in C_A\cap J^-(p)\text{ 对某 }\theta\}.
\]
晚时即原片上本端初影最大**面积半径**。确初影极大足通向 p 的零线须正交初球向内，在外区沿固定 v 到 \(C_A\)，反向也成立。允许最大值有多个获胜角。

**定理 1。** \(U_R=U\cap\{R\le r\le2R\}\)。任意 \(\theta_*\) 及 \(R^{-1/2}\le\delta\le1\) 同时有
\[
 \boxed{\quad
 \big|\{p\in U_R:\ \exists\ \text{一个获胜角在 }B_\delta(\theta_*)\}\big|_4
                                      \le C_{P,A}R^3\delta^2 .
 \quad}                                                          \tag{1}
\]
特别真实角体积密度 \(M_P\in L^\infty(d\Omega)\)。若 P 有向且 \(D(P)\ne\mathbb S^2\)，可固定有限快度变片使之落入小帽；\(L^\infty\) 性可读回原固定片。(1) 的有限壳断言是在本文所用片上的相应原径入足。没有假设无内割、无竖返、指定终端光能或测地接收者。

## 1　基准叶和规定的正密度

在覆盖上述小帽的固定稍宽内盘，取 Z §5 产生的真速度截口 \(v=f(s,y)\)，y 是光滑种子角。其
\[
 H=\log C_D,\quad \Delta_{q_\infty}H=1,\quad
  \partial_s f=C_D+O_{C^1}(s^{-a}),\quad
       f/s=C_D+O_{C^1}(s^{-a}),\quad a>1/2 .
\]
固定起点的常数并入上界，a 随时可减小仍大于 \(1/2\)。可在一固定光滑紧域族内**按 \(\theta_*\)** 选择 D，使在该内盘上
\[
 C_D(\theta)-C_D(\theta_*)\asymp d_\circ(\theta,\theta_*)^2 .      \tag{2}
\]
确在[指定叶 (7)](R05-指定一张近零平面与留程二次矩.md) 取 \(\epsilon=0\)，先把种子上的圆盘边界用固定光滑角标逼近，由末角盘中调和内估计，模型的梯度、二阶 Hessian 均任意接近。由参数球内的度数，在给定内点取得精确临界点，严格凸性给 (2)。只须对 \(\theta_*\) 落在所选稍宽小帽内考虑；其余稍大角半径用总量。Z、W 的常数在这一固定紧域族上共同。

以下 \(\gamma_s\) 为 Z 截口度量，\(A_s=\sqrt{\det\gamma_s}\,\gamma_s^{-1}\) 是其角坐标中的张量密度。由 W (1) 及 Z (5)
\[
 \|A_s-A_\infty\|_\infty+s\|\partial_s A_s\|_\infty
                       \lesssim s^{-a},\qquad
        A_\infty=\sqrt{\det q_\infty}\,q_\infty^{-1}.             \tag{3}
\]
取角盘中一固定种子坐标，以中心 \(y_*=\theta^{-1}(\theta_*)\) 的 \(A_\infty(y_*)\) 作正线性等温化，记线性坐标为 x，中心移到零，因变换常数一致，仍可用 y 记角点。\(A_\infty(0)=I,\ A_\infty=I+O(|x|^\alpha)\)，\(\alpha\) 可取固定接近一。

令 \(0<d_*<d_0\) 为可任取的目标宽度，\(d_0\) 小于共同内盘的余量。另取 \(1/2<B<\infty\)，使 \(B\alpha>1/2\)，例如可取 \(B=1\)。选光滑正函数
\[
    d(h)\asymp \max(d_*,h^{-B}),\quad
    |d'|\le C d/h,\qquad d(h)=d_*\ \text{在 }h^{-B}\le d_*/2 .
\]
只在 \(d\asymp h^{-B}\) 时才有 \(d'\ne0\)。选非负光滑径向的非增小圆斑 \(\rho\)，支于单位盘，积分一，在半径 \(1/2\) 内有正下界。记
\[
        \rho_d(x)=d^{-2}\rho(x/d),\qquad
        F=-\rho_d .
\]
各密度按 \(dx\)；目标是令变截口的 \(\lambda'_0 S'_0\gtrsim1+\rho_d\)。d 的渐变用于使整尾的费用可对任意 \(d_*\) 统一。

## 2　真正的斜截口和集中部分的导数

在每个足晚 h 解
\[
          r(h,y)=h+u(h,y),\qquad
          -\operatorname{div}(A_{h+u}d_y u)=\rho_{d(h)},\qquad
                            u|_{\partial D}=0.                    \tag{4}
\]
同 W (5)，现在不以源的高导数共界估计。取 \(p>2\) 充分接近二，\(\varepsilon=B(1-2/p)\) 充分小于 \(a-1/2,\ B\alpha-1/2\)。在 \(W^{-1,p}\) 中，
\(\|\rho_d\|\le C_p d^{2/p-1}\le C h^\varepsilon\)，例如直接用截断对数势的一阶导数。由 (3) 和固定 \(A_\infty\) 的一致 Dirichlet 估计，冻结 u 的解算子在 \(W^{1,p}_0\) 的 \(C h^\varepsilon\) 球内自映，Lipschitz 常数 \(O(h^{-1-a+\varepsilon})\)。这里使用 \(W^{1,p}\hookrightarrow C^0\)，不需控制 \(D_yA_{h+u}\) 的一致模。故有唯一的该球内光滑解，光滑依赖 h。有限 h 上先由 Hölder 的 u 及散度式提升到 \(C^{1,\alpha'}\) 再升阶；参数可用同一收缩的微分。写 \(u_\infty\) 为同一右端用 \(A_\infty\) 解得，则
\[
 \|u\|_{W^{1,p}}\le C h^\varepsilon,\qquad
 \|u-u_\infty\|_{W^{1,p}}\le C h^{-a+\varepsilon},\qquad
     u(h,y)=\frac1{2\pi}\log\frac1{d(h)+|x|}+O(1).               \tag{5}
\]
最后一式在共同内盘用，且全盘 \(0\le u\le C(1+\log h)\)。在末角球的立体投影上 \(A_\infty\) 为单位阵，Green 核在内紧部与 \(-(2\pi)^{-1}\log|z-z'|\) 差有界；从 x 到该角为一致双 Lipschitz，源在 x 盘有共同的重标密度上界且总量一。这给 (5)，外盘由最大值原理。

要点是 \(u_h\) 有一个可完全分离的集中项。在平直 x 盘令 w 解
\(-\Delta_x w=\partial_h\rho_d\)，取其在 \(|x|\ge d\) 为零。由径向 Gauss 公式，
\[
     |d_x w|\le C |d'/d|\,|x|\rho_d,\qquad
     \|w\|_\infty\lesssim 1/h,\qquad
     \|w\|_{W^{1,p}}\lesssim h^{-1+\varepsilon}.                 \tag{6}
\]
确 \(\partial_h\rho_d=-(d'/d)\operatorname{div}(x\rho_d)\)，可直接取 \(dw=(d'/d)x^\flat\rho_d\)。与 (4) 的 h 微分相减，有
\[
                     \|u_h-w\|_{W^{1,p}}
                             \le C h^{-1-a_1},\qquad a_1>1/2 .    \tag{7}
\]
确主项误差 \((A_{h+u}-I)dw\) 的 \(L^p\) 界至多
\(C(h^{-a}+h^{-B\alpha})h^{-1+\varepsilon}\)，因 w 非零时 \(d\asymp h^{-B}\)。余项 \((1+u_h)(\partial_s A)_{h+u}du\) 的界 \(C(1+\|u_h\|_\infty)h^{-1-a+\varepsilon}\) 直接吸收。于是 \(g=\partial_h r=1+O(1/h)>0\)。

## 3　统一无对数费用

给变截口仍用 W (1) 的相位 \(p(r,y)\) 及 W (4) 的零旋转。由 W (4)，\(\lambda_0 S_0\asymp1,\ b=O(r^{-a})\)（按角坐标），\(\operatorname{tr}B_L/2-\kappa\ge c/h\)（此处 \(B_L\) 是出射二形）。故
\[
  \lambda'_0 S'_0\ge c\left(1+\rho_d+|d_y u|^2/h\right).
                                                                    \tag{8}
\]
确 \(\lambda'_0\Delta_{\gamma_r}r=-\rho_d\)，交项可由平方吸收，仅损 \(C h^{1-2a}\)。乘 \(g\) 与否均等价。再有
\[
  c'_0\le C\frac{h^2}{1+\rho_d}
                \big(h^{-2-2a}|d_yu|^2+|d_yu_h|^2\big),
       \qquad \int_{h_0}^\infty\int_D c'_0\,dy\,dh\le C .        \tag{9}
\]
第一式即 W (4) 第一行及 \(\lambda'_0\asymp h^2\)。第二式由 (5)、(7)；唯集中项 w 用
\[
      h^2\int \frac{|dw|^2}{1+\rho_d}\,dx
          \le C\mathbf1_{\{d'\ne0\}}\int |x|^2\rho_d\,dx
          \le C h^{-2B}.
\]
这是取 \(B>1/2\) 的原因。所有常数独立于最终圆斑宽度和中心。由 (5) 仍可按 Z §6 在所计窄盘外补球，截口的顺序由 \(g>0\) 保证。速度沿外锥，故 \(\partial_h\lambda'_0=\lambda'_0\vartheta'_0\)；第一行仍是单列、\(d_{\rm 光}=0\)。按 Z (17) 及 W (6) 后的论证，
\[
      \mathcal D_Q(h)\le C,\qquad
       \int_D(1+\rho_{d(h)})\,l_Q(h,y)\,dy\le C
                     \quad(h\ge h_0,\ Q\subseteq P).             \tag{10}
\]
所有高度按本质读即可。\(l_Q\) 自变截口到离开 Q、首割或不完整的仿射长。后式由 \(1-\sqrt J\ge S'_0 l_Q/2\) 和 (8) 得。真实 P 的入射高度为 W (7)，以 \(-\nabla h\) 定仿射规。

## 4　把圆斑覆盖到全部真实获胜足

取 \(B=1\)，令 \(d_*=K\delta\)，K 为足大的固定数；若 \(K\delta\ge d_0\) 用[去对数 (1)](R03-去掉无中心对数.md) 即够。任取定理 1 左边的 p，记其一个所问原获胜角为 \(\theta_0\)。以变截口首达给 p 的高度 h，任一相应获胜角记 \(\theta'\)。两者均在 (2) 的共同较宽小盘内，因为 \(C_A\) 上的高度相互可比，\(h\asymp R\)，后者由原足给 h 下界，再由 \(v\le r(p)\) 给上界。因 \(\delta\ge R^{-1/2}\)，此时 \(d(h)=d_*\)。有
\[
      f(h+u(h,\theta'),\theta')\ \le\ r(p)\
                    \le\ f(h+u(h,\theta_0),\theta_0).             \tag{11}
\]
前式是原最大，后式是新最大，未预设两个获胜者在角上相近。

令 \(w=d_\circ(\theta',\theta_*)\)。从 (2)、\(f/s=C_D+O_{C^1}(s^{-a})\) 和 (11)，在高度 \(h+u(h,\theta_0)\) 比较两角，再在 \(\theta'\) 以 \(\partial_s f\asymp1\) 比较高度，得
\[
        c R w^2\le C R\delta^2+C R^{1-a}(w+\delta)
                       + C\log(2+w/\delta).
\]
最后一项用 (5) 于两角取差，常数对 \(K\ge1\) 统一。因 \(a>1/2\)、\(R\delta^2\ge1\)，即得 \(w\le C_*\delta\)。种子 x 坐标共同可比，故可预先选 K 使 \(|x(\theta')|\le d_*/2\)，从而 \(\rho_d(\theta')\gtrsim \delta^{-2}\)。

变截口真实换元为 \(dV_g=\lambda_l\,dy\,dl\,dh\)，割迹四体积零，且 \(\lambda_l\le\lambda'_0\lesssim R^2\)。由 (10) 得所求真四体积至多
\[
    C R^2\int_{h\asymp R}
        \int_{\rho_d\gtrsim\delta^{-2}} l_P(h,y)\,dy\,dh
                            \ \le\ C R^3\delta^2 .
\]
这证 (1)。保留固定角帽再令 R 趋无穷，径入真实口和原片预测角误差一致趋零；真实四体积极限使每个开角帽的角质量 \(\lesssim\delta^2\)，定理中 \(L^\infty\) 结论随即成立。固定变片、换同一内球或两固定起球的处理如指定叶 §6。∎

## 5　还可直接使用的更小尺度

令 \(B>1/2\) 任意固定。对任一 \(p\in U_R\) 若有 \(\theta_0\in B_\delta(\theta_*)\) 为原获胜角，且对所有离中心 \(w>K_0\delta\) 的真实可达外锥角及相应 v 有
\[
          r(p)-v\ge C_1\log(2+w/\delta),\qquad
          \delta\ge R^{-B},                                      \tag{12}
\]
则在基准叶满足
\( f(h,\theta')-f(h,\theta_0)\ge-C_2\)
于比较所需的 \(h\asymp R\) 时，(1) 对所有这样的 p 也成立。事实上当 \(\delta\le R^{-1/2}\) 时，这个基准叶条件已由 (2) 及 \(R^{1-2a}\le C\) 自动满足。只须选 \(C_1\) 足大，把 (11) 左端的 \(r(p)\) 再减去 (12) 的余量，即排去 \(w>K_0\delta\)。若取 \(d_*=K\delta\) 时因 \(h/R\) 常数使 \(h^{-B}>d_*/2\)，可扩大固定 K 或先选更大固定 B。(12) 是关于该真顶点在整个外锥上的额外支撑假设；没有在小尺度无条件使用它。
