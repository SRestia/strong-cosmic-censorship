# R2 负责人　单连通脱开区的接触排除

本稿攻 [R11-P §§3–6](../OP56-025-GPT标准轮-20261227/R11-P.md) 的等面积情形。用 [R1-L §4 式 (8)](R1-L.md) 的移动切口公式，不假设全盘有正图逼近。目标在去掉 [R1-L §5](R1-L.md) 的切点密度条件，允许每个内切盘的切点全落在异常集。

## 1　命题

沿用 R1-L §4 的 $C^0\cap W^{1,2}$ 仿射图，$H_0=b_0=0$、$\partial_v\mu_0=0$。屏幕小圆盘 $D$ 及相邻时间带 $I$ 上，接触集 $C$ 相对闭且与 $v$ 无关。设 $O$ 为 $D\setminus C$ 的一个分支。在 $I\times O$ 上 $R$ 正且局部 Lipschitz，记 $\Theta_R$ 为切口未来膨胀密度，假定
\[
 \Theta_R\ge0,\quad R_v\ge c |d_yR|^2-A R,\quad
 R(v,y)\le A\,{\rm dist}(y,C)^2 .                                \tag{1}
\]
只在所测接触点邻域要求最后一项。取足够小的图，线性改 $y$ 后 $q$ 一致接近单位阵。则若 $O$ 单连通，$\partial O\cap D$ 不能具有从 $O$ 看的正调和测度。

## 2　选取不集中到狭小物理角盘的边界测度

取 Riemann 映射 $F:\mathbb D\to O$。近边界写 $f(x,t)=F(e^{-t+ix})$，$x$ 为圆周角，$t\in(0,1)$，$a=|f_x|$。以下圆周长度常数按需要归一。Koebe 定理给
\[
 d(f(x,t),\partial O)\asymp t a(x,t),\qquad
 |\partial\log a|\lesssim1/t .                                    \tag{2}
\]
$\log |F'|$ 为调和 Bloch 函数。取逼近它的有界增量二进鞅 $S_n(x)$，$|S_n-\log a(x,2^{-n})|\le C$，参见 [Bishop 讲义 §3.2](https://www.math.stonybrook.edu/~bishop/classes/math627.S22/CF/CF_main.pdf#page=57) 所述的经典逼近。直接可取各二进区间 $J$ 上 $\log F'$ 的边界复均值之实部。解析原函数连续至圆周，因为径向增长至多对数；积分由两端原函数相减给出极限。把弧移到深度 $|J|$，减去中点该深度的常数后，竖边代价 $\le C\int_0^{|J|}(1+\log(|J|/s))ds$，故均值与深层值相差有界。鞅性质由可加性，增量界由 (2)。

令 $M\ge1$，$\Phi_n=(1+(S_n-S_0)/M)_+$，这是非负下鞅。在整圆从密度 1 开始，在每个父区间把已有总质量按两个子区间的 $\Phi_{n+1}$ 比例分配。因下鞅性，所得各层密度均 $\le\Phi_n$，若两项同零则母质量已为零。

所得概率 $\nu_M$ 无原子，随 $M\to\infty$ 弱收敛到均匀测度（逐有限层收敛）。$t\asymp 2^{-n}$ 时，由邻近二进格和 (2)
\[
 \nu_M([x-C_0t,x+C_0t])/t\le C_{C_0}(n+1),\qquad
 \nu_M([x-C_0t,x+C_0t])/t\le C_{C_0,M} a(x,t).                 \tag{3}
\]
第二式用 $(1+s/M)_+\le C_M e^s$。第一式对 $M$ 一致。

反设命题不成立。可取某个 $M$，再将 $\nu_M$ 限制到正测紧集归一化为 $\nu$，使支撑各点的 $f$ 径向极限**一致**落在 $C$ 的某个内紧部分。证明如下。对每个 $n$ 取宽度、深度均约 $2^{-n}$ 的圆周 Whitney 格；每格像直径 $s_B\asymp 2^{-n}a_B$，面积与 $s_B^2$ 可比。同代格像互不交，故沿径向在该代的振荡对 $\nu_M$ 的积分至多
\[
 C\left(\sum_{B\ {\rm 同代}}s_B^2\right)^{1/2}
       \big((n+1)2^{-n}\big)^{1/2}.
\]
对均匀测度也成立，按 $n$ 可和，尾关于 $M$ 一致趋零。所以径向极限几乎处处存在，边界像测度对 $M\to\infty$ 弱收敛于调和测度。取内紧部分和 Egorov 即得。切勿从圆周弱收敛直接假定某个预选的正 Lebesgue 测度集有正 $\nu_M$ 质量。

因所有晚代格像面积和趋零，(3) 的格及固定倍邻格若遇 $\nu$，其像均在图的真正内部，距人工边界有固定余量。其到实际接触集的距离与 $ta$ 可比。两条 (3) 对 $\nu$ 仍成立，常数可依选取。再由有界增量鞅的 Azuma 估计和第一条 (3)，在 $t$ 尺度上将 $\nu$ 以任意固定有界紧支概率核平滑所得密度 $w$ 满足
\[
        \int w(x,t)|\log a(x,t)|dx=O(\sqrt{(n+1)\log(n+2)})=o(n).    \tag{4}
\]
确实密度 $\le C(n+1)$，而均匀测度的尾界为 $C\exp(-c u^2/(n+1))$，两者合用即可。

## 3　熵与紧支测试

取非负偶的光滑紧支核 $K$，积分一且 $|K'|^2\le C K$，如某个光滑核的平方。令
\[
 w=K_t*\nu,\qquad b=(zK(z))_t*\nu,\qquad
  G_t(x)=t^{-1}G(x/t),\qquad \partial_t w+\partial_x b=0 .
\]
本节及下文的 $b$ 仅指圆周上的标量通量。写 $w_*=\nu([x-Ct,x+Ct])/t$，$C$ 大于核半径。则
\[
 w+|b|\lesssim w_*,\quad |b|\lesssim w,\quad
 |t\nabla w|^2+|b|^2\lesssim w w_* ,
 \quad t^j(|\nabla^j w|+|\nabla^j b|)\lesssim_j w_* .
\]

对固定小 $t_0$，$T\downarrow0$，$L=\log(1/T)$，零分母处以零计，有
\[
  \int_T^{t_0}\!\int \frac{|t\nabla w|^2+|b|^2}{w}\,dx\,\frac{dt}{t}=o(L). \tag{5}
\]
这里给出不需卷积在支撑边缘有正下界的证明。用有限套平移二进格，任一核窗能放进其中某套的尺度 $2^{-n+j_0}\asymp t$ 的父格 $J$，且窗及核端点有余量。可取两套相差周长三分之一、$j_0$ 充分大。每层分开估计。记 $p_J$ 为将 $\nu|_J/\nu(J)$ 重标至单位区间的概率，$D_J$ 为它对均匀概率的有界 Lipschitz 距离。三个核 $t w_x,t w_t,b$ 均有零平均，故在所选格内由 $C D_J\nu(J)/|J|$ 控制，而 $w$ 与 $\nu(J)/|J|$ 之差同样受控。当 $D_J$ 小时比值至多 $C D_J^2\nu(J)/|J|$，否则直接用平方估计（局部 $w_*$ 只取核窗），增大常数仍成立。

固定整数 $m$，$D_J$ 至多 $C2^{-m}$ 加细分 $m$ 代后离散质量的总变差。由 Pinsker 和相对熵的链式法则，
\[
  \sum_{J\in\mathcal D_k}\nu(J)D_J^2
       \le C 4^{-m}+ C(H_{k+m}-H_k),\qquad
 H_k=\sum_{J\in\mathcal D_k}\nu(J)\log\frac{\nu(J)}{|J|/2\pi}.
\]

由 (3) 有 $H_k\le C+\log(k+1)$，对 $k$ 求和，先取平均极限再令 $m\to\infty$ 即得 (5)。

## 4　曲率与法联络的代价

以下固定光滑非负 $v$ 权 $\eta$，紧支于 $I$ 且积分一，$\lambda$ 在 $(0,1)$ 取均匀测度。$h=\lambda R$，沿用 R1-L 的 $Z_\lambda=\Omega_h+d_y\log R$。取光滑 $\chi(t)$，在 $[T,t_0]$ 等于一，在 $[T/2,2t_0]$ 外为零，$|(t\partial_t)^j\chi|\le C_j$，两端分别单调。因支撑全在脱开区内，对每个固定 $T$ 均可用 (8) 的 $\lambda$ 积分式，测试
\[
           \varphi(f(x,t))=\chi(t)^2 t w(x,t).
\]
近边界映射为单射，$t_0$ 足够小。对每个 Whitney 格 $B$，记 $s\asymp ta$ 为物理尺度，$m_B$ 为 $\nu$ 在固定倍邻窗质量。由 (3)，$m_B\lesssim s$ 且每代 $\sum m_B\lesssim1$。物理坐标中测试前两阶导数及本身受 $C m_B s^{-j}$ 控制。用格的光滑单位分解，稍加大格像有界重叠。允许固定细分，使每个扩展格像位于 $O$ 中一颗半径 $\asymp s$ 的球中，稍倍球仍在 $O$ 且重叠有界；由 (2) 及反映射的局部畸变得此标准 Whitney 性质。

记 $E(y,v)=1+\int_0^{r_*}|\partial g|^2dr$，在上述略大球乘时间区间的积分记 $E_B$。全部 $\sum E_B=O(1)$。由 (1)，$R\le C s^2$。在 $r_0\in[s,2s]$ 取一层 $\int|\partial g(r_0)|^2\le C E_B/s$。以此层作 R1-L §4 第二步联络原函数的起点，得到每个格
\[
 \left|\int \eta\,\varphi_B\,\mu_h K_h\,dy\,dv\right|
       \le C m_B\left(\sqrt{E_B/s}+ E_B/s\right).
\]
确实固定层和一次径向积分的线性项分别用 $s\sqrt{E_B/s}$、$s^{3/2}\sqrt{E_B}$，再乘相应一阶和二阶测试界。乘积项由 $E_B$ 支付。因此所测曲率密度的总贡献 $O(\sqrt L+1)$。这里保留了跨全部代的有界重叠，避免逐个奇异接触点作正则假设。

对于
\[
  \mathcal T=\int\eta\,\chi^2\,(w,b)\cdot
              ((f^*\Omega_h)_t,(f^*\Omega_h)_x)\,dx\,dt\,dv\,d\lambda
\]
同样的估计处理 Codazzi 中的所有项，只剩变上限及移动切口代价。具体由 R1-L (10) 前的 $\partial_r\omega$ 式，每格的物理向量场测试是 $O(m_B/s)$，一阶 $O(m_B/s^2)$，固定层项、移出散度的项和体积分乘积项仍按上式计。最后两种误差按 $\lambda$ 平均后受 $C\sqrt E |d_yR|/\sqrt R$ 控制。

取 $R<1$，定义
\[
 M(t)=\int \eta(v) w(x,t)\,[-\log R(v,f(x,t))]\,dv\,dx .
\]
在物理坐标还原最后误差的测试长度至多 $C\chi^2 w/a$。Cauchy 后一因子由 $\int E$ 控制，另一因子的平方至多
\[
 C\int \chi^4 w^2 \eta^2\, |d_yR|^2/R \,dx\,dt\,dv
 \ \le\ C\int_{T/2}^{2t_0}\chi^4(1+|\log t|)(1+M(t))\,dt .       \tag{6}
\]
这里用 (1) 除以 $R$ 乘 $\eta^2$ 沿 $v$ 分部，$|(\eta^2)'|\le C\eta$，并用 (3) 的 $w\le C(1+|\log t|)$。不能将物理梯度改为圆盘梯度。故 $|\mathcal T|$ 至多 $O(\sqrt L+1)$ 加 (6) 右端平方根。

## 5　径向不等式

写 $\mathcal Z=f^* Z_\lambda$，用 $dx\,dt\,dv\,d\lambda$，按 $t,x$ 顺序排分量。二维中拉回 $\mu_h q_h^{-1}$ 的 Dirichlet 形式只多一个旋转共轭，系数矩阵 $A$ 满足 $\|A-I\|\le\epsilon$。R1-L (8) 用 $\eta\varphi$ 测试和 §4 的曲率界给
\[
 (1-\epsilon)B^2\le C(\sqrt L+1)+\int\eta\,A\mathcal Z\cdot d(\chi^2tw),
 \qquad B^2=\int\eta\chi^2 tw|\mathcal Z|^2 .
\]

项 $\chi^2w\,dt$ 给的对偶范数为 $\le\sqrt{L+O(1)}$，项 $\chi^2t\,dw$ 由 (5) 给 $o(\sqrt L)$，端部由 $\int t|\chi'|^2dt=O(1)$ 给 $O(1)$。故
\[
 B\le\left({1+\epsilon\over1-\epsilon}+o(1)\right)\sqrt L .
\]
又 $\int \chi^2 b^2/(tw)\,dx\,dt=o(L)$。将 $\mathcal Z$ 与 $\eta\chi^2(w,b)$ 配对，得上界 $(\frac{1+\epsilon}{1-\epsilon}+o(1))L$。因通量 $(w,b)$ 无散，$d\log R$ 部分的配对恰为 $\int(\chi^2)' M(t)dt$，其中固定大端过渡的代价有界。由 §4 的 $\mathcal T$ 估计，只须消去 (6) 右边对未知量的依赖。

令 $u=-\log t$，下端截断 $\chi^2=\xi(u-L)$，$\xi$ 自 1 光滑递减至 0，过渡宽度 $\log 2$，如 R1-L §5 末段取 $-\xi'\ge c\xi^4$ 于过渡带后四分之三。写
\[
      P_L=\int_L^{L+\log 2}(-\xi'(u-L))\,M(e^{-u})du .
\]
将 $L$ 遍历步长 $(\log 2)/2$ 的数列，过渡带的中半段互接覆盖。因 $(1+u)e^{-u}$ 可和，(6) 右端至多 $C(1+\max_{l\le L} P_l)$，最后一小段由 $-\xi'\ge c\xi^4$ 控制。故

\[
 P_L\le\left({1+\epsilon\over1-\epsilon}+o(1)\right)L
                 + C\sqrt{1+\max_{l\le L} P_l}.
\]
先取最大值得 $P_L=O(L)$，代回有 $\limsup P_L/L<2$。但 (1)、(2)、(4) 在测试支撑上给
\[
 M(e^{-u})\ge 2u-2\int w\log a\,dx-C\ge 2u-o(u),
\]
矛盾。这证明 §1 的命题。

**直接范围。** 若屏幕接触集局部把盘分开，且所用脱开分支单连通、边界的真实部分有正调和测度，上述已排除。特别可取一条连通接触集伸到盘外且盘内无别的孔的情形。孤立接触点、许多互不连通的接触分支以及无所用坐标和符号的情形并未由这条命题排除。

## 6　允许人为切缝

可以把单连通要求局部化。设有单连通开域 $U\subset O$，其 Riemann 映射 $F$ 所给的圆周调和测度对真正的 $\partial O\cap D$ 有正质量。设在 $O$ 内的人工缝边是局部有限条解析弧的并，允许两岸，端点可数，且各岸总长有限。则 (1) 也不能成立。人工圆边 $\partial D$ 不计入缝长。特别能处理局部有有限个互离孔，切开后仍有可达的真正边界弧的情形。可达的充分例子是可从内侧接近的光滑开弧。一般还须核实切开后调和测度的条件。

**证明。** 仍用 §§2–5 的 $F,\nu_M$，现在映至 $U$。需要对人工缝的去除和 $R\le C s^2$ 作两处修正。

先取非负连续测试 $p$，支撑紧含在 $D$，使真正边界上的调和积分正。径向像在每条缝的光滑内弧时属于 $F$ 的常规延拓弧，按两岸计。具体地取一小半盘，在该侧逆映射 $F^{-1}$ 的模趋于一，因圆盘内紧集像紧。局部取对数将实部按零边值作奇反射，再取谐共轭给复解析延拓。由 Hopf 引理逆导数非零，故这些原像为开弧。对这些圆周开弧，$\nu_M$ 受密度
\[
      (1+(\log|F'|-S_0)/M)_+
\]
控制，由层密度上界在任一内紧弧上一致取极限即得。这里 $S_0$ 按圆周平均取。故这些弧上的 $p$ 积分至多为通常调和积分加 $O(1/M)$，因为 $\int_{\rm 弧}|F'|dx$ 由计岸长度控制。

可数端点无质量。事实上固定 $0<\delta<1/5$，由 Azuma 与 (3) 的第一项及 Borel–Cantelli，$\nu_M$ 几乎处处有
\[
                t^\delta\le a(x,t)\le t^{-\delta}
\]
于一切充分小 $t$（先二进再由 (2) 放宽指数）。只需对某个统一的起始代处理。若径向极限是指定点，径向积分使相应格像都在该点半径 $C t^{1-\delta}$ 的球中，而面积各至少 $c t^{2+2\delta}$。同代互不重叠，故质量至多 $C(1+|\log t|)t^{1-4\delta}\to0$。因此 $\nu_M$ 径向像的 $p$ 积分减去缝边部分，在 $M$ 足够大时仍严格正，正如 §2 所需。

取对应的正测紧集，令 $\delta$ 条件从统一代开始成立。核窗中各点到实际接触集距离至多 $C t^{1-\delta}$（径向积分和邻格畸变）。故在测试支撑上
\[
        R\le C t^{2-2\delta}=o(s),\qquad s\gtrsim t^{1+\delta}.
\]
§4 的固定层 $[s,2s]$ 仍全部有效，物理格重叠只对 $U$ 作 Whitney 估计。下界变成 $M(e^{-u})\ge(2-2\delta)u-O(1)$，仍矛盾。证毕。

## 7　一处接触需要什么方向的能量

返回 R1-L §5 的角锥定理。下面用靠近接触的抛物尺度替换其 (12)。仍在 (1) 及仿射无源图上，另有 $|b|^2\le C r$，这正是 R11-P (6) 中的平移条件。对给定接触点 $y_0$，假定每个固定大 $K$ 均有
\[
 \int_{I\times B_{2\rho}(y_0)}\int_0^{2K\rho^2}
                   |\partial_y q|^2 dr\,dy\,dv=O_K(\rho^2).      \tag{7}
\]
则不存在开角严格大于 $\pi/2$ 的内扇形。这里只检验纯角导数，容许径向和纵向能量在角标上高度集中。例如单有 $\partial_y q\in L^4$ 即在每点成立，无需对其余方向提高指数。

**证明。** 只核查 R1-L §5 中曲率和法联络的逐环代价。记 $s=K\rho^2$，$K$ 比 (1) 的二次接触常数充分大。把固定起层在 $[s,2s]$ 用非负光滑概率核作平均，核导数 $O(s^{-2})$。以下积分区域均为 (7) 的角柱及层深。由 (7) 与径向平方积分绝对连续性，
\[
 \iiint |U|\,|\partial_y q|=o_K(\rho),\qquad
 \iiint |U|\le C_K\rho^2 \left(\iiint |U|^2\right)^{1/2}=o_K(\rho^2),
\]
$U=q^{-1}\partial_r q/2$。

对于 $\mu_h K_h$ 配对，移动原函数的体内乘积仅为 $O(|U|\,|\partial_y q|)$，散度项用第二个小量，因此代价 $o_K(1)$。固定层的联络一形式 $B(q)\partial_i q$ 先冻结 $B$ 在 $q(0,v,y_0)$。主项转移角导数，减去与 $y$ 无关的值，以连续模得 $o_K(1)$。余项乘系数振荡，按 (7) 在所选层平均，$|\partial_y q|$ 的角时 $L^2$ 平均有界，测试一阶导数 $O(1/\rho)$，仍为 $o_K(1)$。

对 $\Omega_h$ 使用原始 Codazzi，保持 $\ell\omega$，其余体乘积仍为 $O(|U|\,|\partial_y q|)$。用 $\omega=q\,\partial_r b/2$ 沿径向分部，$\partial_r\ell=-|U|^2$，于是
\[
 \left|\int_h^{r_0}\ell\omega\,dr\right|
 \le C\sqrt{s}\left(|\ell(h)|+|\ell(r_0)|+\int_0^{2s}|U|^2 dr\right).
\]
括号在 $I\times B_{2\rho}$ 上积分趋零，因 $\sup|\ell|$ 受固定内层与全部径向能量控制。故乘 $O(1/\rho)$ 测试为 $o_K(1)$。对起层 $\omega(r_0)$ 按选层核再做一次径向分部，主项代价 $C\rho/\sqrt{s}=C/\sqrt K$，误差至多 $C(\rho\sqrt{s})^{-1}\iiint |U|=o_K(1)$。

最后，R1-L (14) 中变上限及 $U\,dh$ 的逐环代价改为
\[
 C\sqrt{e_j}\left(1+\int_j^{j+1}\chi^4 M\,ds'\right)^{1/2},
 \qquad e_j=\int_{I\times\{e^{-j-1}<|y-y_0|<e^{-j}\}}E(v,y)\,dv\,dy .
\]
这里 $s'$ 指 R1-L 的负对数半径。因 $\sum_j e_j<\infty$，有 $\sum_{j\le S}\sqrt{e_j}=o(\sqrt S)$，由分离有限头部再对尾作 Cauchy 即得。故 R1-L 末式的右边至多
\[
 S\!\left[\sqrt{\int|\psi'|^2+C\epsilon}+C_\psi/\sqrt K+o_K(1)\right]
             +o(\sqrt S)\sqrt{1+\max_{k\le S}L_k}.
\]
先定 $K$ 大，再用运行最大值得 $\max L_k=O(S)$，故仍和下界 $2S-O(1)$ 矛盾。

**推论。** 若 (7) 在角盘每点成立，接触集在该连通盘只有全或空。若两部分都有点，从正侧取到接触集距离小于到盘边距离的一点，其内切圆盘与接触点给出反例扇形。若由 (1) 的平方接触推出，则只需在稍缩小的时间带内使用它。该推论不要求脱开区的拓扑条件。未从一般 $W^{1,2}$ 推出每点的 (7)。
