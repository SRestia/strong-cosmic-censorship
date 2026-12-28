# OP56-025 · D 席独立记录

2026-12-26 北京时间 14:21:18 接单准备，14:21:44 主攻开始，计划有效 60 分钟至 15:21:44。受派子席 /root/d。负责人要求 GPT-6.3 Astra High Fast，继承启动配置。席内未见单独模型、档位、速度或额度回显。只研究本题。

## 结论与最短核查路径

**原猜想未决。** 未找到反例，未得到覆盖单端和任意非对称数据开集的稠密性证明。以下均按本席候选数学推导交卷，未经独立审稿。优先读 F1、G2、H1–H3、文末 H5、I。可先跳过较早的 F2–F4。H5 已去掉 H4 中对正则方向膨胀导数的额外假设。

1. **一般数据的泛型归约。** F1 由任意未来弱延拓构造单位类时切丛上的非负密度，G2 加垂直导数和纤维支集双曲直径界。存在这种有正末端质量的密度是可数个相对闭条件的并。排除每项的内部即可，不需直接对一列延拓图取极限。I2 末式是相应有限时段的充分检验。
2. **两类出口的独立充分条件。** H 在双零条带内由小矩形平移获得精确平方阈值，I 在类空切片上比较体积收缩与速度增长。稠密数据若几乎所有有限寿命测地种子均由这两类可数覆盖，便可完成第一步。没有从真空约束推出这一假设。前后时间方向分别做即可。
3. **较具体的内区结果。** B 及“B 的独立核查与输入收缩”在列明的光滑旋转特征问题估计下，推出所覆盖弱零面几乎逐条生成线的发散。A′ 可直接用于候选图正测度垂线，H 可用于相空间密度。B 隔离列出的上游证明断点，引用的早期估计仅按所列假设使用，未重证全部上游。它没有验证一般渐近平坦 Cauchy 数据的外部、全部内部或所有出口。

主要未闭合量词是对**每个**数据开集和**每项**有限检验找到一次成功扰动。局部结果再强也不能把已知的近 Kerr 开集认作全空间稠密集。此处不建议按已解、反例或已终审计。

## 口径

[Dafermos–Luk §1.4.1 猜想 3](https://arxiv.org/pdf/1710.01722#page=21) 规定渐近平坦真空初值的泛型、极大 Cauchy 发展，以及连续度量且 Christoffel 符号局部平方可积的不可延拓性，未给具体初值拓扑。按题卡取四维、光滑完备、含单端且无对称或近 Kerr 假设。固定三流形及有限多个标准端坐标，可取每端全阶加权一致导数半范数拓扑（取 1/2<q<1，对 h−δ 和 K 的第 j 阶分别乘 r^{q+j} 和 r^{1+q+j}，紧部光滑拓扑），在对应真空约束数据相对空间逐类取残余集。这是解释约定。延拓为嵌入到连通同维光滑流形的真开像，度量连续 Lorentz 非退化，弱联络局部平方可积，与度量局部 W^{1,2} 等价。无延拓侧场方程、背景坐标延续或对称性要求。

## 近期文献定位

- [Luk–Sbierski 2604.04877](https://arxiv.org/abs/2604.04877) 以带上下界的光滑特征数据为起点，得到动态 Kerr 内部弱零奇性和 Lipschitz 排除。后者单独不能排除局部 W^{1,2}。
- [Li, Hexagon 2612.01346v1](https://hexagonmath.org/pdf/2612.01346v1) 第 1.1 定理声称在 Luk 双侧奇特征数据、几乎逐条初始生成线剪切能量发散时排除任意光滑结构的未来连续 W^{1,2} 延拓。属预印本，需核方法及条件。此处编号系 Hexagon，非 arXiv。
- 题卡 [Hexagon 2612.02729v1](https://hexagonmath.org/2612.02729v1) 为 T³ 上 T² 对称非零扭曲情形，结论主指数 4。[2612.31023](https://arxiv.org/abs/2612.31023) 为 S³ Gowdy 的 C² 结论。均不解决本题。

- [OpenAI 2026-09-23 预印本](https://github.com/openai/math/blob/main/preprints/Generic-Future-Inextendibility-with-Square-Integrable-Connection-Near-a-Fixed-Kerr-Spacetime-September-23-2026/paper.pdf) 已读原文第 1–5 页和 §3，定理 1.2 声称每个固定 $0<|\mathfrak a|<M$ 的 Kerr 双端桥，在权为 $r^{1+j},r^{2+j}$、第十阶半范数小的邻域，允许未来 $C^0\cap W^{1,2}$ 延拓的全发展所对应数据为第一纲。此权与上列任意指定 $q<1$ 不同，可另取 $q=1$ 与它接轨。其正测度测地线论证见命题 3.4，依赖 Kerr 的有限波包实验和另外两篇预印本全部上游未核，不据此宣称通用结论。

## 局部定理 A：二维屏中以伴随矩阵提取光学能量

本席以 [Li §2、§4](https://hexagonmath.org/pdf/2612.01346v1) 的观察者变量为起点。下面的伴随矩阵及变权、以最小奇异值和仿射膨胀传到固定参考生成线是本席推导。证明不预设参考图到候选延拓图的导数有界，不需要对初始角标签作比较，也不取奇端二次矩。没有逐篇排除其他来源已有同法的可能。

### 定义与结论

设光滑四维时空中有双零条带
\[
 I_u\times(v_0,v_*)\times F,\qquad
 g=-a(du\otimes dv+dv\otimes du)+\gamma_{AB}(dy^A-s^Adu)(dy^B-s^Bdu).
\]
这里 $v_*<\infty$，$F$ 为闭曲面，$a$ 正，$u,v$ 向未来递增。取 $K=-\nabla v=a^{-1}(\partial_u+s)$，$L=\partial_v=-a\nabla u$，故 $g(K,L)=-1$。屏为 $TF$，$D$ 为屏投影联络。记
\[
 \nabla_X K=\tau(X)K+BX,\quad \nabla_X L=-\tau(X)L+CX,\quad
 \nabla_K L=\theta,\quad \alpha=-L\log a
\]
其中 $X$ 为屏向量，$B,C$ 对称，$\nabla_K K=0,\ \nabla_L L=-\alpha L,\ \nabla_L K=\alpha K-\tau^\sharp$。在每个紧内区 $J\Subset I$，假设
\[
 a+a^{-1}+|s|_h\le c,\quad c^{-1}h\le\gamma\le ch,\quad
 |B|+|\theta|+|\tau|\le c,
\]
\[
 |\alpha|+|C|+|D_H C|+|D_K C|\le M_J(v),\qquad M_J\in L^1((v_0,v_*)).
 \tag{A1}
\]
$h$ 为固定光滑曲面度量，$D_H$ 沿屏，$|C|$ 用 $\gamma$ 的 Hilbert–Schmidt 范数。先假设 $\mathrm{Ric}(L,L)=0$，其余真空方程未用。

考虑任意连续非退化度量延拓中的紧含坐标图，其时间坐标为 $t$，空间坐标为 $z$，$\partial_t$ 一致类时。设原时空侧的联络在此图中 $L^2$，原像开集内存在正三维测度的 $z$，其向未来垂线末段属于本条带，$v\uparrow v_*$，$u$ 落在同一 $J\Subset I$。每线末端为延拓边界点。末段可以是 Lipschitz 边界图下的末段。

**结论。** 若条带为整个原时空，或候选图沿垂线与条带的相关交集单次穿越（一般情形的局部化条件见下），有正 $du\,d\mu_h$ 测度的 $(u,y)$ 满足
\[
 \int_{v_1}^{v_*} |C(u,v,y)|^2\,dv<\infty,\quad v_0<v_1<v_* .
 \tag{A2}
\]
故若在几乎每条参考 $L$ 生成线上都发散，则上述任意延拓图均不存在。

### 观察者与正测度管

在延拓图的光滑侧取 $T=(-g_{tt})^{-1/2}\partial_t$，$b=-g(T,K)=T(v)$，$\bar b=-g(T,L)=aT(u)$，$T=\bar b K+bL+w$。有 $2b\bar b=1+|w|^2$ 以及 $|\nabla T|_T\lesssim|\widetilde\Gamma|$，其中 $T$ 范数采用 $g+2T^\flat\otimes T^\flat$，与图内欧氏范数等价。写 $A_T=\nabla_TT$，直接微分得
\[
 T\log b=\alpha b+2\tau(w)-B(w,w)/b-g(K,A_T)/b,
\]
\[
 T\log\bar b=-\alpha b-(\theta^\flat+\tau)(w)-C(w,w)/\bar b-g(L,A_T)/\bar b .
\]
故右边绝对值和由 $c[(1+M_J(v))T(v)+T(u)+|\widetilde\Gamma|]$ 控制。Fubini 及 $u,v$ 单调给几乎每线 $b,\bar b$ 上下正界，常数可逐线而异。可数穷尽后保留正测度族 $E$，使这些界、距延拓图边缘的正余量、公共末段 $v_1<v<v_*$ 一致。$dy/dv,du/dv$ 一致有界，故末端 $x_\infty(z)=(u_\infty(z),y_\infty(z))$ 存在。且 $(x_\infty)_\#(\mathbf1_E dz)\le c_E\,du\,d\mu_h$。事实上对连续非负 $j$ 及任意紧支非负 $\eta(v)$，把
\[
 \int\eta(v)\int_E j(x(v,z))\,dz\,dv
\]
按 $v=v(t,z)$ 换元，由 $\partial_t v$ 有界、两图体积密度可比和嵌入单射，控制为 $c_E\int\eta(v)\,dv\int j\,du\,d\mu_h$。由连续性及极限即得。这一步与 Li 引理 2.1、2.2 一致，保留整个三维末端标签。


**局部化。** 上述单次穿越条件在有给定正测度末段的情形可去掉。取公共较早图时间 $t_0$，小开基底上的 $t_0$ 截面在条带内，经可数穷尽保留正测度的末段族。令 $A$ 为延拓图内、$t>t_0$ 且落在条带的开集，令 $A_0$ 为从 $t_0$ 起整段在条带内的点集。$A_0$ 在 $A$ 中既开且闭。开性由紧段得出。对其序列趋于 $A$ 中一点，因始末均在紧内区，沿线 $u,v$ 单调，整段落在同一紧内积块乘紧 $F$ 内。此紧集在延拓中的像闭，故极限整段仍在条带。以下只在 $A_0$ 积分并用图截断避开 $t_0$，遂每垂线只穿越一次。末段若最初仅逐线给出，公共 $t_0$ 可取有理数，再按可数小开基底划分。

### 无需界定图转换导数的流

以下取图足够小并选 $dt$ 为一致类时时间协向量。**从此流计算改取未归一的 $T=-\nabla t$**，重新记 $b=-g(T,K)$、$\bar b=-g(T,L)$。若原图的 $dt$ 不合条件，可沿同一批垂线作保持 $\partial_t$ 的线性改时 $t\mapsto t+\ell(z)$ 并局部缩图，穷尽保留正测度。新旧 $T$ 对任意未来零向量的能量以固定常数等价，这是图内紧锥比较。故所选管上界和积分 (A6) 不变，$|\nabla T|$ 仍由 $c|\widetilde\Gamma|$ 控制。取任意局部屏正交标架 $E_i$，令 $Z_i=g(T,E_i)/b,\ q=|Z|^2,\ S_i=E_i+Z_iK,\ k=K/b$。$S_i$ 为 $T$ 静止空间的正交单位向量，$k$ 有界，$\bar b/b=(q+|g(T,T)|/b^2)/2$。在屏联络标架一点正规化后使用恒等式
\[
 \begin{split}
 S_i\log b&=\tau_i-(BZ)_i-g(k,\nabla_{S_i}T),\\
 S_i Z_j&=-C_{ij}-(\bar b/b)B_{ij}-Z_i\theta_j-Z_j\tau_i+Z_j(BZ)_i+
 b^{-1}g(S_j,\nabla_{S_i}T),\\
 \operatorname{div}(bS_i)&=b(Z_i\operatorname{tr}B-(BZ)_i).
 \end{split}\tag{A3}
\]
这些式子可从 $\nabla_{E_i}E_j=C_{ij}K+B_{ij}L$，$\nabla_KE_j=\theta_jK$ 和上列定义逐项展开。特别是第三式中 $\operatorname{div}S_i$ 产生 $g(S_i,\nabla_k T)$，$S_i\log b$ 产生 $-g(k,\nabla_{S_i}T)$，严格消去使用未归一梯度的 Hessian 对称性。一般单位垂线没有这一消去。完整收缩与标架无关。

定义
\[
 d=\det C,\quad P=\frac{d^2}{1+|C|^2},\quad Q=\frac{d\,\operatorname{adj} C}{1+|C|^2},
 \quad \ell=1+b^{-1},\quad R=\frac{Z}{\ell+q},\quad W=b Q_{ij} R_j S_i .
 \tag{A4}
\]
二维给 $CQ=P\,\mathrm{Id},\ |Q|\le\sqrt P,\ |DQ|\le c|DC|$。$D_ZR=(\ell+q)^{-1}\mathrm{Id}-2Z\otimes Z/(\ell+q)^2$，迹为 $2\ell/(\ell+q)^2$。将 (A3) 代入 $\operatorname{div}W$ 得
\[
 \operatorname{div}W=-2\mathcal P+\mathcal E,\qquad
 \mathcal P=\frac{b\ell P}{(\ell+q)^2},
 \quad
 |\mathcal E|\le c(1+b)M_J(v)+c\sqrt{\mathcal P}\,|\widetilde\Gamma| .
 \tag{A5}
\]
此处可把 $1$ 加入 $M_J$。细核如下。

- $S_iQ$ 项由 $cb(|D_H C|+|D_K C|)$ 控制，因为 $|R|\lesssim1,\sqrt q|R|\le1$。$\operatorname{div}(bS_i)$ 项至多 $cb|Q|$。
- $S_i Z_j+C_{ij}$ 中不含图联络的项为 $O(1+q+b^{-2})$，乘 $b|Q|\,|D_ZR|$ 后至多 $c(1+b)|Q|$。含图联络的项为 $O(b^{-1}|\widetilde\Gamma|)$，乘后为 $O(\sqrt{\mathcal P}|\widetilde\Gamma|)$，因 $b\ell\ge1$。
- $S_i\ell=-b^{-1} S_i\log b$。对 $\ell$ 的微分贡献至多
\[
 c |Q|\frac{\sqrt q(1+\sqrt q+|\widetilde\Gamma|)}{(\ell+q)^2},
\]
同样受控。这一变权处理了小 $b$，全程不用给候选图换坐标加双 Lipschitz 假设。

对 (A5) 取紧支图截断与紧支 $u$ 截断的乘积 $\varphi\in[0,1]$，在已选管上为一。若有额外条带下界则选择更晚的 $v_1$。$|W\varphi|\le c b|Q|$，因为 $|S_i|_T=1$，$S_i u=Z_i/a$。再乘 $\eta(v)$ 紧支于 $(v_1,v_*)$，$0\le\eta\le1$，有 $W\eta=0$。每次积分分部仅发生在光滑原像内部，因紧支的 $v,u$ 截断及紧 $F$ 给出原像中紧集，且 $A_0$ 相对闭。体积写作 $d\mu_g$。在所选交叠区域，
\[
 \int (1+b)M_J(v)\,d\mu_g <\infty .
 \tag{A6}
\]
不含 $b$ 的部分按参考体积估计，含 $b$ 的部分在图内用 $b\asymp\partial_t v$ 沿垂线换元。因而由 Young 不等式得到
\[
 \int \eta\varphi\mathcal P\,d\mu_g
 \le c+c\int|\widetilde\Gamma|^2\,d\mu_g.
 \tag{A7}
\]
穷尽 $v$ 末端。在正测度管上 $b,\bar b,q$ 有界且 $b$ 有正下界，故 $\int_{v_1}^{v_*}P(x(v,z),v)\,dv<\infty$ 对几乎每个 $z\in E$ 成立。


### 真空膨胀补回另一主曲率

写 $m=\operatorname{tr} C$，$\lambda_1,\lambda_2$ 为特征值，按绝对值从大到小排列。若 $|\lambda_1|\ge1$ 则 $P\ge\lambda_2^2/3$，若小于一则 $\lambda_2^2\le1$，因而
\[
 |C|^2\le 2m^2+3\lambda_2^2\le2m^2+3+9P.
\]
Raychaudhuri 方程为 $Lm=-\alpha m-|C|^2$。沿已选移动垂线以 $v$ 为参数，导向为 $L+(\bar b/b)K+w/b$，后两项作用于 $m$ 的绝对值总和至多 $c_E M_J(v)$。因此
\[
 |dm/dv|\le (|\alpha|+2|m|)|m|+3+9P+c_E M_J(v).
\]
(A1) 使括号内系数可积，其余加项沿几乎每一条所选垂线可积。Gronwall 给出 $|m|$ 逐线有界。另一方面沿固定 $(u,y)$ 参考生成线有
\[
 \partial_v(m/a)=-|C|^2/a.
\]
若其 (A2) 失败，则 $m/a$ 单调趋向 $-\infty$。内区连续性给出更强的联合极限。任取 $N$，先选 $v_N$ 使该标签的 $m/a<-N$，这在此固定横截面上的一个标签邻域内也成立，单调性使它对整邻域的所有 $v\ge v_N$ 都成立。趋于此标签的移动垂线必有 $m/a\to-\infty$，与上面逐线有界冲突。因此所选管几乎处处的末端标签均满足 (A2)。因末端分布受 $du\,d\mu_h$ 控制且质量正，结论得证。

**适用范围。** 若 $\mathrm{Ric}(L,L)\ge0$ 且有 $L^1_vL^\infty_{J,F}$ 包络，它只在 Gronwall 右端另加可积项，单调性仍成立。若 $\mathrm{Ric}(L,L)\ge0$ 却没有可积控制，此论证不能直接推出沿移动垂线有界。任一版本都没有单凭参考坐标的 $\Gamma\notin L^2$ 推出任意延拓不可能。


### 变体 A′：仿射奇生成线的相反移位规范

后文用到
\[
 g=-a(du\otimes dv+dv\otimes du)+\gamma_{AB}(dy^A-s^A dv)(dy^B-s^B dv),
 \qquad K=\partial_u,\quad L=-\nabla u=a^{-1}(\partial_v+s) .
\]
维持 (A1) 中 $C,D_H C,D_K C$ 的可积控制以及度量界，改取 $\nabla_K K=\beta K$，$\nabla_K L=-\beta L+\tau^\sharp$，$\nabla_L K=\zeta$ 水平，$\nabla_L L=0$，要求 $|\beta|+|\zeta|+|\tau|+|B|$ 有界。此时无需奇侧的 $L\log a$ 界。另设 $\int\sup_{u\in J,y\in F}|\nabla^h_y s|\,dv<\infty$。结论改为沿真实生成线 $dy/dv=s(u,v,y)$ 满足 (A2) 的初值标签有正测度。

证明中单位垂线给 $b=aT(v)$、$\bar b=T(u)$。原两个对数等式的右端相应为
\[
 \beta\bar b+(\tau-\zeta^\flat)(w)-B(w,w)/b-g(K,A_T)/b,\quad
 -\beta\bar b-2\tau(w)-C(w,w)/\bar b-g(L,A_T)/\bar b.
\]
梯度观察者的 (A3) 第一式加 $\beta Z_i$，第二式取 $\theta=\tau^\sharp$ 并加 $-\beta Z_i Z_j$，第三式加 $b(\tau_i+\zeta_i+\beta Z_i)$，均为已控低阶项。$S_i u=Z_i$，$S_i v=0$，(A5)–(A7) 仍成立。移动垂线以 $v$ 为参数的切向量为 $a(L+(\bar b/b)K+w/b)$，固定生成线上则 $\frac{d}{dv}m=-a|C|^2$。由于移位有界及角导数包络可积，真实生成线在每个固定 $u$ 上从共同早截面到 $v$ 截面的角流及逆一致双 Lipschitz，且随 $v\uparrow v_*$ 一致收敛，终端映射及逆对 $u,y$ 联合连续。故端点测度仍绝对连续，移动标签趋于其对应的固定生成线标签，以上单调性论证逐字适用。

### 当前进度

14:31 北京时间前后，累计有效约 10 分钟，无中断。局部定理 A、A′ 为本席候选，正在独立复核及尝试连接公开的旋转真空内区估计。


## 旋转内区应用 B：对光滑特征问题的局部结论

以下以 [Luk–Sbierski, arXiv:2604.04877v1](https://arxiv.org/pdf/2604.04877)（简称 LS）的早期内区估计为输入，具体列出所需各项。**没有采用 LS 最后一步引理 8.55 或定理 4.38 的结论**。未独立复核全部全局 PDE 估计。

### 文献中一个须隔离的断点

[LS 第 126 页引理 8.55](https://arxiv.org/pdf/2604.04877#page=126) 的积分假设是先把指数原函数对空间积分，再取模平方。照原文令紧集 $K=[-1,1]$，$f(t,y)=y/t$，$\mathfrak a=1,\ \mathfrak b=0$。$f,\partial_t f\in L^2_tL^\infty_y$，每个上限的空间积分恒为零，但 $p=1$ 时 $\int_K\int_1^\infty t|f|^2\,dt\,dy=\infty$。原证最后一步的 Cauchy–Schwarz 不允许从含有空间变量权函数的积分中抽出带符号的无权空间积分。这是引理本身的反例，不是真空发展反例。下述方法保留空间平方，最后逐生成线积分。

### 命题与输入

取 LS 定理 1.2 和 §4.1 的严格旋转次极端、光滑特征数据及其高阶上下界（$q\ge7$，$q_-<q$ 充分近，初始阶数足够大）。以下证明**凡满足所列 LS 中间估计的内区，在任意连续非退化且原像侧 $\Gamma\in L^2$ 的候选延拓图中，不存在正三维测度的一族类时坐标垂线，于末段趋于其所覆盖的开放 Cauchy 视界 $-\infty<u<u_f$**。这里“正测度”指图内空间基底，既不预设候选图延续了双零坐标，也不要求解延拓侧方程。结论也给出真实生成线几乎处处的剪切加膨胀能量发散。开放视界以外的正则人工切口、全 MGHD 的其他出口及单独一条例外锚曲线均不在该结论中。

用 $t=\underline u$ 记 LS 的未压缩参数（此节非候选图时间），$\kappa=2\kappa_->0$，$V=\underline u_{\mathcal{CH}^+}=-e^{-\kappa t}/\kappa$，$y=\vartheta_{\mathcal{CH}^+}$。在任意固定 $J\Subset(-\infty,u_f)$ 取 $t$ 足够大，记 $A=\Omega^4\alpha_{\rm LS}$，$\chi=\chi_{\rm LS}$。所用输入如下。

1. LS §4.2.5、定理 1.2 第 2 项、命题 4.40、6.56 的 (6.57)、6.112、8.45。度量为 A′ 形式，$a=2\Omega_{\mathcal{CH}^+}^2\asymp1$，$s=b_{\mathcal{CH}^+}$，$K=\mathfrak e_3,\ L=\mathfrak e_4/2$，$C=\chi/2$，$\Omega^2\asymp e^{-\kappa t}$，$dV=e^{-\kappa t}dt$。$s$ 有界，屏角导数有可积统一包络。正规侧的 $\underline\chi,\underline\omega,\eta,\underline\eta$ 有界，给 A′ 的 $B,\beta,\tau,\zeta$ 有界。奇侧从 (6.57) 的角导数配合球面 Sobolev 及光滑 Kerr 背景得到
\[
 |\chi|+|D_H\chi|\lesssim_J 1+e^{\kappa t}t^{-\nu},
 \qquad \nu=\min\{(q_--3)/2,(q+3)/4\}>1.
\]
$D_K\chi$ 可直接用混合零结构方程控制。其右端包含正规侧系数及其角导数、与 $\chi$ 线性的乘积以及 $\rho,\sigma$，由 LS 命题 8.45 第 1、3、5、7、8 项和命题 4.40 同样受上式包络控制。这是 $V$ 可积的包络。式中不微分奇侧 lapse。
2. LS 证明命题 8.29 所得 (8.33)–(8.34)。在过渡面 $\Gamma$ 用 $s_+=v_+$ 及角 $\omega=\vartheta_=$，$\psi_0$ 写为有限维自旋 2 的 $l=2$ 谐波和 $H(s_+,\omega)$ 加余项 $R$，其中
\[
 \int^\infty s_+^q\|H(s_+)\|_2^2\,ds_+=\infty,\qquad
 \int^\infty s_+^q\|R(s_+)\|_2^2\,ds_+<\infty.
\]
绕轴角平移只改系数相位。LS 命题 8.39 证明中的 (8.43) 及其后误差积分给 $|\psi_0|\lesssim |A|_\Gamma+G$，$\int^\infty s_+^q\|G\|_2^2 ds_+<\infty$。
3. LS §8.1 投影 $\Pi:(t,y)\mapsto (s_+,\omega)$ 是到其像的微分同胚。由 (8.20)–(8.23) 及其证明，$s_+\asymp t$，$D\Pi$ 和逆有界，参考面积下体积 Jacobian 两侧有界。对充分晚的 $t$，$\partial_t s_+\ge c>0$，因为 (8.20) 的首项为 $2+O(|\Delta|)+O(1)(\widetilde b^{\theta_*}|_{u_f}+O(e^{-\kappa t}))$，小量由其初值小性或大 $t$ 衰减保证。
4. LS 定理 8.47 证明中 (8.53) **之前**的逐点 Bianchi–Gronwall 估计，及 (8.53) 后的误差估计给
\[
 |A|_\Gamma^2(\Pi(t,y))\lesssim_J |A(u,t,y)|^2+G_1(t,y),\qquad
 \int^\infty t^q\!\int_{\mathbb S^2}G_1(t,y)\,d\mu_h\,dt<\infty .
 \tag{B1}
\]
这里 $G_1\ge0$ 为其 $I,II$ 项沿 $u'$ 的积分，行列式密度在有限正则角图中可比。关键在于该式逐点成立，余项在整球可积，亦可用于随 $t$ 变化的可测角集。LS 命题 8.54 第 1 项给 $A,D_{\mathfrak e'_4}A\in L^2_t L^\infty_{u,y}$，其中 $\mathfrak e'_4=\Omega^2\mathfrak e_4$。


### 第一步：把开角窗下界加强到真实生成线上的正测度集

对任意 $d>0$ 有 $c_d>0$ 使所有面积至少 $d$ 的可测角集 $E$ 和上述有限维谐波空间的 $h_2$ 满足
\[
 \int_E|h_2|^2\ge c_d\int_{\mathbb S^2}|h_2|^2 .
\]
否则取归一化反例序列，在有限维单位球面取一致收敛子列（用球面线丛范数）。极限非零，在去极点图中为解析函数，零集测度为零。取其模小于某个正小量的区域面积小于 $d/2$，即矛盾。故即使 $E$ 逐 $s_+$ 变动，只要面积有正下界，在所得集合上 $H$ 的加权平方积分仍无穷。由输入 2，$A|_\Gamma$ 同样如此。

固定 $u\in J$。令 $Y_t(x)$ 为真实生成线在时间 $t$ 的角位置，$x$ 是共同早截面的角标签，即
\[
 dY_t/dt=e^{-\kappa t}s(u,V(t),Y_t),\qquad
 d/dt\ \text{沿此线即}\ \mathfrak e'_4 .
\]
角流 Jacobian 一致双边可比。映射 $\Phi(t,x)=\Pi(t,Y_t(x))$ 仍为到像的微分同胚，体积 Jacobian 一致双边可比，且固定 $x$ 有 $c\le ds_+/dt\le C$，因为 $|dY_t/dt|\lesssim_J e^{-\kappa t}$。因此在每个充分大的固定 $s_+$ 上，$x$ 到 $\omega$ 的截面单射映射 Jacobian 为完整 Jacobian 的绝对值除以 $ds_+/dt$，有一致正下界。若早截面可测集 $E_0$ 面积正，则 $(t,x)$ 中 $x\in E_0$ 的像在每个充分晚 $s_+$ 的截面面积均有正下界。由上段及 (B1) 换元，
\[
 \int_{E_0}\int^\infty t^q |A(u,t,Y_t(x))|^2\,dt\,d\mu_h(x)=\infty .
 \tag{B2}
\]
若内积分有限的标签集有正测度，取某个有限子水平集即可矛盾。因此对每个固定 $u$ 的几乎所有真实生成线，内积分无穷。此处不可从“任意开角窗上无穷”直接推出此结论。

### 第二步：逐线的曲率到光学能量

沿任一真实生成线取平行屏标架。输入 4 给 $A,D_t A\in L^2(dt)$，故 $A$ 一致有界。仿射的 $\mathfrak e_4$ 满足 Sachs 方程
\[
 D_t\chi=-\Omega^2\chi^2-\Omega^{-2}A .
\]
如曲率符号相反，只需反转 $A$。假设 $\int^\infty e^{-\kappa t}|\chi|^2dt<\infty$。取在固定下端后为一、远端截断于 $T+1$，且 $[t_0+1,T]$ 上为一、导数一致有界的光滑 $\xi_T$，$0\le\xi_T\le1$。令 $p=\xi_T t^q e^{-\kappa t}$。与 $p A$ 配对并分部，
\[
 \int p\,\Omega^{-2}|A|^2dt
 =\int\langle D_t(p A),\chi\rangle\,dt
   -\int p\,\Omega^2\langle A,\chi^2\rangle\,dt .
\]
首项按 Cauchy–Schwarz 一致有界，因为 $e^{\kappa t/2}D_t(pA)$ 一致 $L^2$，次项至多 $c\int e^{-\kappa t}|\chi|^2dt$。左边控制 $\int\xi_T t^q|A|^2dt$，与 (B2) 的逐线无穷相矛盾。于是几乎每条真实生成线上 $\int|\chi|^2dV=\infty$。通过 Fubini 及 A′ 得到命题。事实上若全部发散只来自迹，Raychaudhuri 和迹的 $L^1$ 包络也会推出迹有界，故无迹剪切平方也发散。

**本结论与先行工作的关系。** LS 的输入是光滑特征数据而非已由一般渐近平坦真空约束数据推出的假设。上述角集加强、沿射线的 Sachs 分部及 A′ 用于任意图中正测度的穿越，不主张证明其关于一条特定锚测地线的所有结论。LS 最后积分引理的空间抵消断点不用于本推导。所列早期估计按预印本长期推导的中间结果引用，尚未逐项复核其上游。


## 全局充分条件 C：只需控制几乎所有有限寿命测地线

设光滑整体双曲发展 $M$ 有光滑 Cauchy 面 $\Sigma$。对 $\Sigma$ 上未来单位类时测地线种子取任一光滑正体积（例如用诱导度量把切向速度送到 $T^*\Sigma$ 的典范体积）。假设存在可数个满足 A 或 A′ 的双零开条带，且各条带朝指定面的参考生成线几乎处处不满足 (A2)。若除零测度的种子外，每条未来有限固有寿命的类时测地线末段均落在某条带内，$v\to v_*$ 且 $u$ 趋内点，则 $M$ 无未来 $C^0$ 且 $\Gamma\in L^2_{\mathrm{loc}}$ 的延拓。过去同理，两向并用则无真延拓。该条件也允许未来类时完备的情形。

**证明。** 反设有未来延拓。用 [OpenAI 近 Kerr 预印本 §§3.1–3.2](https://github.com/openai/math/blob/main/preprints/Generic-Future-Inextendibility-with-Square-Integrable-Connection-Near-a-Fixed-Kerr-Spacetime-September-23-2026/paper.pdf) 引理 3.2、3.3、命题 3.4 证明中的首出图与窄锥构造。这里不调用其 Kerr 部分。简述如下以明确所需的定量版本。

- 取首出图 $t=f(z)$ 和其下方的内部柱，$f$ 有 Lipschitz 常数 $L_f$。小图中 $|(dz/dt)|<c$ 为一致未来类时锥。图可在未来延拓定义的一条类时退出曲线末端建立。直立内段到达首次退出边界，通用窄锥折线同伦排除首出图过陡，原理为固定内部两端点的因果曲线族若首条在原像内，则靠原像的紧因果钻石及开闭性，整族在原像内。
- 对图上点 $(f(z_0),z_0)$ 附近边长 $O(r)$ 的盒子，沿图点平均可在 $r\downarrow0$ 时选到 $\int_{\rm box}|\widetilde\Gamma|=o(r^3)$，因每点在底标签中的重叠测度为 $O(r^3)$，而大并集落在消失厚度的图层。自 $t_0=f(z_0)-r$ 的小球 $|z-z_0|<\rho r$ 发出小斜率单位测地线，初始相空间体积 $\asymp r^3$。任意足够小固定 $\varepsilon>0$ 均可把斜率停界选为 $\varepsilon<\min(c/8,1/(4+4L_f))$，起始斜率小于 $\varepsilon/2$，并选 $L_f(\rho+2\varepsilon)<1/2$。在到达停界、首出、$t=f(z_0)+r$ 三者之前，典范动量有界。质量壳解出时间动量后，空间截面上的 $(z,p)$ 流为时变 Hamilton 流，保持 $dz\,dp$。故测地线段上 $|\widetilde\Gamma|$ 的时间积分对初始种子积分为 $o(r^3)$。斜率变化率由 $c_1|\widetilde\Gamma|$ 控制，遂有正测度族不触停界。它们不能到达盒顶，因为要先过图。位置有界速，若在图下终止则内区光滑性可继续，故末端正是 $(t_*,z_\infty)=(f(z_\infty),z_\infty)$。相应固有时间有限。把起点沿测地流送回 $\Sigma$，局部横截面映射是光滑局部微分同胚，故原假设的零测集拉回仍为零。此处只需小盒处在 $\Sigma$ 未来，退出曲线取足够晚即可。
- **末端分布。** 记此正测度族为 $D$，初始测度 $d\lambda=dz\,dp$。对非负连续函数 $h$，取 $\delta\downarrow0$。由有界斜率、Lipschitz 图及截面体积保持，
\[
 \int_D h(z_\infty)\,d\lambda
 =\lim_{\delta\downarrow0}\frac1\delta\int_D\!\int_{t_*-\delta}^{t_*}h(z(t))\,dt\,d\lambda
 \le c_2\int h(z)\,dz .
\]
事实上末段全在 $0<f(z)-t\le(1+L_f\varepsilon)\delta$ 的图层，动量纤维体积有界。盒中时间跨度下界一致，或先取共同末段长度子族。末端映射的可测性由内部光滑流及首次到界时间给出。
- **传到垂线。** 取正测度子族在同一条带趋同一面，紧内 $u$ 区间可再可数穷尽。对任一种子，令 $d>0$ 足够小，考虑 $(t_*-d,z_\infty)$。它与测地线上时刻 $t_*-2d,\ t_*-d/2$ 的两点构成未来类时折线，因为两段斜率至多 $2\varepsilon$。按空间坐标线性同伦至原测地线段全程留在图内窄锥。该条带自身具有紧内因果钻石，因 $u,v$ 单调且中间落在紧内积块乘紧曲面，$u+v$ 为时间函数。故同伦开闭性可直接对条带使用，折线整条在条带内，特别是所取垂线点的 $u,v$ 均夹在测地线两端的对应值之间。让 $d$ 变小，垂线趋同一面且 $u$ 仍在紧内区。末端分布估计即给正测度的此类垂线基底，矛盾于 A 或 A′。
- 在连通同维延拓中，真开像到像外可沿有限条局部正反类时线段连通（可达等价类开），第一条首次离开像的线段给至少一向类时退出，故两向结论足够。

该充分条件未证明题卡数据的泛型发展满足所需的测地线分类。可数条带这一条件应针对给定发展的内禀光滑几何作出，不能从参考图画出的 Penrose 图自动推出。


## 类空边界的附加判据 D

双零条带未覆盖所有设想的奇端。下面是独立于 A 的同步规范计算，给出可直接在另一类边界上使用的必要条件。这里不把同步规范的存在视为已知。

设四维光滑真空时空有同步规范局部条带
\[
 g=-d\tau^2+h(\tau,x),\qquad \tau_0<\tau<\tau_*<\infty,\qquad x\in U\subset\mathbb R^3.
\]
$h$ 在每个紧内空间片上连续延至 $\tau_*$ 且一致正定。取 $N=\partial_\tau$，$B=\frac12h^{-1}\partial_\tau h$，$m=\operatorname{tr}B$，$\Lambda=\max\{0,-\lambda_{\min}(B)\}$。假设每条末段在紧内空间片中并趋 $\tau_*$ 的光滑未来类时曲线满足
\[
 \limsup_{\delta\downarrow0}
 \frac{\int_{\tau_1}^{\tau_*-\delta}\Lambda(\tau,x(\tau))\,d\tau}{\log(1/\delta)}<1 .
 \tag{D1}
\]
$\tau_1$ 可按曲线任选。特别地，$\int_{\tau_1}^{\tau_*-\delta}\sup_{U'}\Lambda\,d\tau\le C+c\log(1/\delta)$，$c<1$，对各紧内片 $U'$ 成立即足够。

若有任意连续非退化且原像侧 $\widetilde\Gamma\in L^2_{\rm loc}$ 的候选图，并有一列条带内点同时趋于该图内一点及参考坐标 $(\tau_*,x_*)$，$x_*\in U$，则存在非空开球 $U_1\Subset U$ 及 $\tau_2<\tau_*$ 使
\[
 \int_{\tau_2}^{\tau_*}\int_{U_1}|B|_h^2\,d\mu_h\,d\tau<\infty.
 \tag{D2}
\]
$U_1$ 可在 $x_*$ 的任意预给小邻域内找到。因此每个开球上发散时，排除任意上述候选图。没有假设参考切向导数有统一上界。

### 第一步：两个图共同覆盖一个开片

在候选图内取小坐标盒 $(t,z)$，时间轴一致类时，$dt$ 一致类时。取足够晚的序列点，在其 $t=t_0$ 截面上取很小的空间基球 $D$，闭球均在条带内，参考标签在 $x_*$ 的预给小邻域内，$\tau_*-\tau$ 一致很小。由 $|dx/d\tau|\le C$ 和 $\partial_t\tau\ge c>0$，所有这些垂线在达到 $\tau_*$ 前不会离开紧含图盒和参考空间小邻域。若提前停止则由条带内的紧性可继续。因此在所有共同的晚 $\tau$ 水平，垂线给出光滑图 $t=t_\tau(z)$ 及参考空间映射 $X_\tau(z)$。此映射单射且局部微分同胚。图是类空的，故 $|D_z t_\tau|\le C$。比较诱导度量得 $|D_z X_\tau|\le C$。又因 $|\partial_\tau X_\tau|\le C$，$X_\tau$ 在闭球上一致收敛至 Lipschitz 映射 $F$。

令 $T_0$ 为候选图的单位垂线切向量，$b_0=-g(T_0,N)\ge1$。比较四维体积，得 $|\det D_z X_\tau|\asymp b_0^{-1}$。沿垂线写 $T_0=b_0N+w$，有
\[
 \frac{d}{d\tau}\log b_0
 =-B(w,w)/b_0^2-g(\nabla_{T_0}T_0,N)/b_0^2
 \le \Lambda+C|\widetilde\Gamma|/b_0 .
\]
最后项沿几乎每条垂线可积，因为 $d\tau/dt\asymp b_0$。据 (D1)，在某个紧内子球的一族正测度垂线上，$b_0\le C\delta^{-c}$，$\delta=\tau_*-\tau$，某固定 $c<1$。这些统一常数可用可数穷尽选出。

取 $\phi\ge0$ 光滑紧支于 $D$，在该子球等一。设
\[
 V(\tau)=\int_{X_\tau(D)}\phi(z(\tau,x))\,dx
       =\int_D\phi(z)|\det D_zX_\tau|\,dz .
\]
特意用固定 $dx$。于是 $V(\tau)\gtrsim\delta^c$。另一方面 $|V'(\tau)|\le C$，因为积分内对 $\tau$ 求导是 $N(\phi(z))$，其大小至多 $C b_0$，与 Jacobian 抵消。严谨地说，每个内区时间附近都可把函数在 $X_\tau(D)$ 外延零，因 $\phi$ 在基球边缘消失而不生边界项。若 $F(\overline D)$ 零测，则 $V\to0$，故 $V\le C\delta$，矛盾。$F(\partial D)$ 因 Lipschitz 为零测，从而选到 $F(z_0)\notin F(\partial D)$，$z_0\in D$。一致收敛和开映射性说明其某个固定小邻球在所有晚水平都包含于 $X_\tau(D)$，因为 $X_\tau(z_0)$ 在球中而 $X_\tau(\partial D)$ 不交球。得到整个参考积块落在紧含候选图中。


### 第二步：用动量约束消去切向导数

在共同积块上取一个一致未来类时的光滑坐标向量场 $T$，令 $b=-g(T,N)$，$T=b(N+\zeta)$，$\zeta$ 对 $\tau$ 切向，$|\zeta|<1$。设 $P=B-m\,\mathrm{Id}$。真空动量约束给 $\operatorname{div}_h P=0$。在 $\tau$ 水平正交标架 $e_i$ 中逐项微分，
\[
 (\nabla_i^h\zeta)_j=-B_{ij}+(B\zeta)_i\zeta_j+
 b^{-1}g(\nabla_{e_i}T,e_j+\zeta_jN).
\]
$e_i$ 的候选图欧氏范数至多 $Cb$，$e_j+\zeta_jN$ 正交于 $T$ 且平方长 $1-\zeta_j^2\le1$，故最后项绝对值至多 $C|\widetilde\Gamma|$（取常坐标分量 $T$）。令 $\mathcal A=|B|^2-|B\zeta|^2$，则
\[
 \operatorname{div}_h(P\zeta)=-\mathcal A +m^2-m B(\zeta,\zeta)
                                  +O\big(|B||\widetilde\Gamma|\big).
\]
$\mathcal A$ 控制除绝对值最大者外的特征值平方和，其余一项可由迹及另外两项控制，因此 $|B|^2\le C(\mathcal A+m^2)$。取非负空间光滑截断的平方 $\psi^2$，在共同积块的空间球内紧支。切向分部和 Young 不等式给每个 $\tau$ 水平上
\[
 \int\psi^2 |B|^2\,d\mu_h
 \le C\int\psi^2(m^2+|\widetilde\Gamma|^2)\,d\mu_h+
 C\int|d\psi|_h^2\,d\mu_h.
\]
$C$ 取决于固定的度量界，与向终端缩小时间段无关。

### 第三步：吸收迹

沿每固定 $x$，$\partial_\tau m=-|B|^2$，$\partial_\tau\log\sqrt{\det h}=m$。所以 $m$ 单调，且在任意紧内空间片
\[
 \epsilon(a)=\sup_x\int_a^{\tau_*}|m(\tau,x)|\,d\tau\longrightarrow0\quad(a\uparrow\tau_*).
\]
这是因为 $m_+$ 受较早截面的上界控制，而 $\log\sqrt{\det h}$ 在闭积块上一致连续。对任意 $a<T'<\tau_*$ 有
\[
 \int_a^{T'}m^2\,d\tau
 \le \epsilon(a)\left(|m(a,x)|+\int_a^{T'}|B|^2\,d\tau\right).
\]
乘 $\psi^2$，利用体积一致可比，取 $a$ 足够晚将最后一项代回上式吸收。候选图紧含，图中 $\int|\widetilde\Gamma|^2\,d\mu_g$ 有限，故 $T'\uparrow\tau_*$ 给出 (D2)。

**另一个必要条件。** 不作 (D1) 时，若 $F(\overline D)$ 零测，则对每个紧内子球有 $\int b_0^{-1}\,dz=O(\delta)$。在 $\delta_k=2^{-k}$ 上由 Chebyshev 及 Borel–Cantelli 得几乎每条垂线最终满足 $b_0(\tau_*-\delta_k)\ge \delta_k^{-1+\epsilon}$，对每个有理 $\epsilon>0$ 成立。对数不等式遂给
\[
 \liminf_{k\to\infty}
 \frac{\int_{\tau_1}^{\tau_*-\delta_k}\Lambda(\tau,x(\tau))\,d\tau}
 {k\log 2}\ge1
\]
沿几乎所有垂线成立。若 $F(\overline D)$ 正测，第二、三步无须 (D1)。这一步并未排除高增长支。仅以 $\int\sup |B|<\infty$ 代替 (D1) 会丢掉其允许的对数增长，且该更强假设下另有标准曲率能量估计。


## B 的独立核查与输入收缩

[LS 第 123 页](https://arxiv.org/pdf/2604.04877#page=123) 命题 8.45 证明第 1 小点出现 $\|t^{-1/2+(q-q_-)/4}\|_{L^2_t}<\infty$ 的判断。这个孤立积分实际发散，不能照搬第 4、6 项的背景部分论证。本席缩减上列 B 输入 4，**不用该两项或 (8.53) 之后的积分估计**，以下直接导出更强的 (B1)。这也避免依赖符号混写的权指数。

记 $Z=\Omega^2$，$\sigma=(q+3)/4$，$d_0=(q_--3)/2$，$\nu=\min(d_0,\sigma)$。在 $\Gamma$ 及其未来，LS (8.46) 及 [Dafermos–Luk 附录 A 命题 A.15](https://arxiv.org/pdf/1710.01722) 经 LS (6.29) 比较给
\[
 Z\lesssim t^{-\sigma},\qquad Z\asymp e^{-\kappa(u+t)},\qquad
 \int_{u_\Gamma}^{u_f} Z\,du'\lesssim t^{-\sigma}.
\]
最后一式沿 $t,y$ 固定的线直接积指数，使用起始点的上界。令 $D(t)=\sup_{u',y}|Z\widetilde\psi_H|$，$\widetilde\psi_H$ 是 LS (6.27) 奇侧二基本形式中各差量，取和。**只对差量**用 (6.30) 与球面 Sobolev (6.33)、(6.57) 得
\[
 \int^\infty t^{q_--2}D(t)^2dt<\infty,\qquad D(t)\lesssim t^{-d_0}.
\]
背景 $\psi_H$ 及其屏角导数有界，故 $|Z\psi_H|\lesssim D(t)+t^{-\sigma}$。由 LS 命题 6.95 的高阶固定球面估计及 (6.33)，$Z(|\beta_{\rm LS}|+|D_H\beta_{\rm LS}|)\lesssim t^{-\nu}$。此处 $\beta_{\rm LS}$ 是 Weyl 分量，与 A′ 的正则联络系数不同。背景的屏导数由光滑 Kerr 内视界正则标架及有界角坐标变换给出。其余 $\psi,D_H\psi,K_{\rm Gauss}$ 有界，$|\underline\psi_H|$ 沿 $u'$ 一致可积，依 LS 8.45 第 3、7、8 项。

由 [LS (8.51)–(8.52)](https://arxiv.org/pdf/2604.04877#page=124)，在屏平行标架沿 $u'$ 积分张量 $(\det\gamma_{\mathcal{CH}^+})^{1/4}A$。体积因子在有限正则角图中一致可比。其导数模受
\[
 c Z^2 \left((|D_H\beta_{\rm LS}|+|\beta_{\rm LS}|)+|\psi_H|
       +|\psi_H|^2|\underline\psi_H|\right)
\]
控制。前两类积分用 $\int Z\,du'\lesssim t^{-\sigma}$，最后一类用 $\int|\underline\psi_H|du'\lesssim1$。遂有
\[
 |A|_\Gamma(\Pi(t,y))\le C|A(u,t,y)|+
 C\big(t^{-\nu-\sigma}+(D(t)+t^{-\sigma})^2\big).
\]
括号平方乘 $t^q$ 可积。事实上 $q-2\nu-2\sigma<-1$，$q-4\sigma=-3$，且 $q-2d_0\le q_--2$，故最后的 $D^4$ 用上述两界即够。这就是 (B1)，其 $G_1$ 甚至有独立于角的可积控制。所用前提以此段对 B 输入 4 的细化为准。


## 判据 E：利用二维交截面的 Gauss 曲率，去掉奇侧角导数要求

这条判据沿用 A′ 的度量、观察者界及末端标签传递，流的构造不同。保留 A′ 的度量一致界、移位角导数的可积控制、$B,\beta,\zeta,\tau$ 的有界性及 $\mathrm{Ric}(L,L)=0$。**无须对 $D_H C$ 及 $D_K C$ 本身给界**。改设在各紧内 $u$ 条带有 $M(v)\ge1$，$\int^{v_*}M(v)\,dv<\infty$，使
\[
 |C|+|K m|+|\mathrm{Rm}_{HHHH}|\le M(v),\qquad
 |\mathrm{Rm}_{KHHH}|+|\mathrm{Rm}_{KHKH}|\le c,\qquad m=\operatorname{tr}C.
 \tag{E1}
\]
各 $H$ 表示任意屏单位向量。则 A′ 的结论和 C 的相应应用照常成立。这里 $K m$ 只是膨胀沿正规侧方向的一个导数，假设之间未声称完全包含关系。

### 权重与交截面

仍用 A 中已局部化的 $A_0$，以免一条候选图垂线在参考条带多次进出。取 $T=-\nabla t$，$\lambda^2=-g(T,T)\asymp1$，$b=-g(T,K)$，$\bar b=-g(T,L)$，$Z_i=g(T,E_i)/b$，$q=|Z|^2$，$S_i=E_i+Z_iK$。$S_i$ 为 $(t,v)$ 交截面 $S$ 的正交标架。这次定义
\[
 \ell=1+b^{-2},\quad D_0=\ell+q,\quad
 f=\ell/D_0^2,\quad w=bf,\quad \theta_0=(1+b^2)^{-1},\quad
 J_0=b^{-1}+\theta_0\sqrt q .
\]
以下记 $G=|\widetilde\Gamma|$。代入 $2b\bar b=\lambda^2+b^2q$ 得
\[
 bD_0\asymp b+\bar b,\quad
 wD_0\le b,\quad wD_0^2=b\ell\lesssim b+\bar b,\quad
 wJ_0^2\lesssim1,\qquad (bJ_0)^2\lesssim1+\bar b .
 \tag{E2}
\]
最后两条分别用 $w/b^2\le1/(b\ell)$，$wq\theta_0^2\le b\theta_0^2$，$b^2q\theta_0^2\le 2b\bar b\theta_0^2$。由于 $b\asymp\partial_t v,\ \bar b\asymp\partial_t u$，在固定图和截断的参考条带内有
\[
 \int (b M(v)+\bar b+1+G^2)\,d\mu_g<\infty .
 \tag{E3}
\]

交截面联络记为 $\mathcal D$。屏标架在所算点正规后，
\[
 g(\nabla_{S_i}S_j,S_k)=Z_j B_{ik}-Z_k B_{ij}.
\]
把 $Z$ 视为 $S$ 上分量为 $Z_i$ 的向量场。由 A′ 中的 (A3) 变式相减，
\[
 (\mathcal D_i Z)_j=-C_{ij}+(q-\bar b/b) B_{ij}
   -Z_i\tau_j-Z_j\tau_i-\beta Z_iZ_j
   +b^{-1}g(S_j,\nabla_{S_i}T).
 \tag{E4}
\]
取 $Y=Z/\sqrt{D_0}$。按第一指标为微分方向的约定，
\[
 \mathcal D Y=
 \left(\mathcal D Z-\tfrac12 d_S\log\ell\otimes Z\right)
 D_0^{-1/2}\left(I-\frac{Z Z^\top}{D_0}\right).
\]
右乘矩阵的行列式正是 $f$。由 $|d_S\log\ell|\lesssim\theta_0(1+\sqrt q+G)$ 可得
\[
 \det\mathcal D Y=f\det(-C+\mathcal E),\quad
 |\mathcal E|\lesssim D_0+J_0G,\qquad
 |\mathcal D Y|\lesssim D_0^{-1/2}(|C|+D_0+J_0G).
 \tag{E5}
\]

### 曲率项和被积主项

$S$ 的一对归一零法向量为 $K$ 和 $L^\dagger=L+Z_iE_i+qK/2$。有 $T=b L^\dagger+\lambda^2 K/(2b)$。$K$ 的第二基本形式仍为 $B$，而 $L^\dagger$ 的第二基本形式模至多 $c(G/b+b^{-2})$，由对 $T$ 作切向微分、再取切向分量即得。Gauss 方程中第二基本形式只按两零法向量交叉配对。截面切向的环境曲率由 (E1) 和反对称性至多 $c(M+\sqrt q+q)$。所以截面 Gauss 曲率满足
\[
 b|\mathcal K_S|\lesssim b M+bD_0+G .
\]
取非负光滑截断 $\varphi\le1$ 为候选图截断和参考 $u$ 截断的乘积，等于一覆盖选定末段管，避开 $t_0$。再乘暂时紧支的 $0\le\eta(v)\le1$。由余面积恒等式
\[
 dt\,dv\,d\mu_S=(b/a)d\mu_g,
\]
在各截面以 $a\eta\varphi$ 为权积分
\[
 \operatorname{div}_S\big((\operatorname{div}_S Y)Y-\mathcal D_Y Y\big)
   =2\det\mathcal D Y-\mathcal K_S|Y|^2.
\]
每个紧支 $\eta$ 的积分均在光滑内部进行。$|d_S(a\varphi)|\lesssim1+\sqrt q$，因 $K\log a=\beta$，$d_H\log a=\tau+\zeta^\flat$，且 $S_i$ 的候选图范数一致有界。于是分部代价至多
\[
 c\int b\big(|C|+D_0+J_0G\big)\,d\mu_g<\infty
\]
且与 $\eta$ 无关。由 (E2)、(E3)、(E5) 和 $2\det C=m^2-|C|^2$，对任意固定小 $\epsilon>0$，
\[
 \int \eta\varphi w |C|^2
 \le \int \eta\varphi w m^2 + \epsilon\int \eta\varphi w|C|^2+C_\epsilon .
 \tag{E6}
\]
无标明时积分为 $d\mu_g$。行列式误差使用 $|\det(-C+\mathcal E)-\det C|\lesssim |C||\mathcal E|+|\mathcal E|^2$，其中 $w|\mathcal E|^2$ 已可积。


### 以散度估计吸收迹并传到端点

为免估计坏方向的图导数，取
\[
 V=fT-w Z_iS_i=wL+c_0 K,\qquad
 c_0=f(\bar b-b q),\qquad |c_0|\lesssim wD_0\le b,\quad V(v)=w/a .
\]
所需界为
\[
 |\operatorname{div}V|\lesssim w(|C|+D_0+J_0G).
 \tag{E7}
\]
核对如下。$|\operatorname{div}T|\lesssim G$，把 A′ 的两个对数导数公式用于未归一梯度 $T$，用 $|\nabla_TT|\lesssim G$ 及 $|T(\lambda^2)|\lesssim G$ 得
\[
 |T\log f|\lesssim b+\bar b+b|C|+G .
\]
这里可把 $D_0$ 写作 $1+(1-\lambda^2)/b^2+2\bar b/b$，其与 $1+\bar b/b$ 可比。由 $S_i\log b$、$S_i Z_j$ 的公式得
\[
 |S_i\log f|\lesssim
 \theta_0(1+\sqrt q+G)+\frac{\sqrt q}{D_0}(|C|+D_0+G/b).
\]
故对 $\operatorname{div}(bfZ_i S_i)$ 使用乘积法则及
$|\operatorname{div}(bS_i)|\lesssim b(1+\sqrt q)$ 即得 (E7)。后一个不含 $G$ 的界使用 $T=-\nabla t$ 的对称消去，不能用一般单位观察者代替。

由 (E1) 和 $Lm=-|C|^2$ 有 $|V m|\le w|C|^2+c bM$。定义 $H(v)=\int_v^{v_*}M(v')\,dv'$，则 $-V H=M w/a$。取 $\eta$ 在一个固定晚截面后先增至一，靠近 $v_*$ 再单调降至零，上升部分固定紧支。于是
\[
 \int\eta\varphi w m^2
 \le c\int\eta\varphi |m|(-V H)
 = c\int H\,\operatorname{div}(\eta\varphi |m|V).
\]
若需要可用光滑逼近或对绝对值作弱链式法则。$\eta'$ 的末端贡献非正，初端有界。$|V\varphi|\lesssim1+b$，因梯度图表达控制候选截断，$V(u)=c_0$ 控制参考截断。由 (E2)、(E3)、(E7) 得
\[
 \int\eta\varphi w m^2
 \le C+C_0 \sup_{\operatorname{supp}\eta} H\,
        \int\eta\varphi w|C|^2 .
\]
$C_0$ 不随晚截面而增长。取起始截面足够晚，合并 (E6) 吸收后穷尽即得 $\int\varphi w |C|^2<\infty$。

最后，$\operatorname{div}(\varphi |m|V)$ 由同样的估计绝对可积。将其对仅依赖 $v$ 的试函数配对得知
\[
 v\longmapsto \int_{v=\mathrm{const}}\varphi w|m|\,du\,d\mu_\gamma
\]
有界变差，故在晚段有界。这里截面积分为参考坐标切片的乘积测度，使用 $d\mu_g=a\,du\,dv\,d\mu_\gamma$ 与 $V(v)=w/a$。据 A 的正测度管速度、体积比较及 $w$ 在管上的正下界，$\int_E|m(v,z)|\,dz$ 沿几乎所有晚截面一致有界。若某固定真实生成线能量无穷，则其膨胀单调趋向 $-\infty$，沿所有趋同一端点的垂线亦如此。取一列好截面用 Fatou，即得所选管几乎每个末端的真实生成线能量有限，利用端点分布得证。这里不必对 $m$ 作任何屏角微分。


### 真空细化 E′：不要求 $K m$ 的直接界

在真空中，可把 (E1) 的 $|K m|$ 包络换成 $|d_H\beta|\le M(v)$，其余条件不变。这一变体只约束正规侧的 lapse 分量的屏导数，未对奇侧 $C$ 的任何导数加直接上界。

事实上由 $\nabla_K L=-\beta L+\tau^\sharp$、$[K,E_i]=-BE_i$（屏标架在所算点正规）以及真空曲率缩并，
\[
 K m=\operatorname{div}_H\tau+O(M),\qquad
 |D_K\tau|\lesssim1+|d_H\beta| .
\]
第一式的其他项是 $-\beta m-\operatorname{tr}(BC)+|\tau|^2$ 和 $\sum_i g(R(K,E_i)L,E_i)$，后者由屏方向的真空 Ricci 缩并只涉及全屏曲率。第二式由 $K$ 微分 $\tau_i=g(\nabla_{E_i}L,K)$，所得曲率项 $g(R(K,E_i)L,K)$ 由 $\mathrm{Ric}(K,E_i)=0$ 受 $|\mathrm{Rm}_{KHHH}|$ 控制。记 $\tau_S$ 为 $S_i$ 标架下沿用分量 $\tau_i$ 的向量，则
\[
 \operatorname{div}_H\tau=\operatorname{div}_S\tau_S
    -Z_i(D_K\tau)_i+O(\sqrt q).
\]
所需替代估计对每个只依赖 $v$ 的有界紧支 $\rho$ 为
\[
 \left|\int\rho(v)\varphi c_0 K m\,d\mu_g\right|
       \le C\|\rho\|_\infty .
\]
非散度部分由 $|c_0|(1+\sqrt q)\lesssim wD_0^{3/2}\lesssim b+1$ 即可。对 $\operatorname{div}_S\tau_S$ 在切片上分部，代价由 $\int b|d_S(a\varphi c_0/b)|d\mu_g$ 控制。由 $c_0/b=f(\lambda^2/(2b^2)-q/2)$、(A3) 的 A′ 变体和 (E7) 证明中 $d_S\log f$ 的界，
\[
 b|d_S(a\varphi c_0/b)|\lesssim
 w\left[D_0^{3/2}+\sqrt q\,|C|
 +(\theta_0 D_0+b^{-2}+\sqrt q/b)G\right].
\]
右侧可积，因为 $w\sqrt q\le b$，括在 $G$ 前的因子乘 $w$ 后一致有界。这仅使用 $\tau_S$ 有界。

为使上述分部无须微分 $\operatorname{sgn}(m)$，在吸收和末端传递两处用 $m_*-m$ 代替 $|m|$，其中 $m_*\ge1$ 是晚段 $m$ 严格上界，由 $Lm\le0$ 和共同早截面给出。$m^2\lesssim1+M(m_*-m)$。在吸收步骤取 $\rho=H\eta$。在末端传递中只需以任意 $\rho(v)$ 配对 $\operatorname{div}(\varphi(m_*-m)V)$ 得到 $C\|\rho\|_\infty$ 界，即切片函数分布导数为有限测度。两步都由刚证估计完成。


## 泛型归约 F：水平导数与净通量

本席的另一条路线把“推广到残余集”与“验证具体发展具有几何发散”分开。其优点是只需在**稠密**的一类数据上掌握几何，完全不用给其余发展选连续变化的视界坐标。下文给出论证。该归约没有证明所需稠密性。

### F1. 放宽延拓条件，在相空间上取得可数闭条件

令 $P=T^1_+M$ 为未来单位类时切丛，$\xi\in T\Sigma$ 为截面种子，$s$ 为从 $\Sigma$ 起的有符号固有时，$X$ 为测地流。$P$ 上取流保持的 Liouville 测度 $d\nu$，即 $d\mu_g$ 乘单位双曲面测度。$U$ 记切丛点上所携的单位向量，$H_Y$ 为 Levi-Civita 联络对基向量 $Y$ 的水平提升，故 $X=H_U$。水平弱微分 $d_H f$ 用 $g_U=g+2U^\flat\otimes U^\flat$ 的对偶范数。定义如下性质，均针对给定数据的全 MGHD。存在 $f\ge0$，在 $\Sigma$ 过去为零，且
\[
 \int_P(f^2+|d_H f|_U^2+|Xf|)\,d\nu<\infty,\qquad
 \int_P X f\,d\nu>0 .
 \tag{F1}
\]
$Xf$ 在这里是弱导数的可积代表。严格说 $|Xf|\le |d_H f|_U$，其全局 $L^1$ 性另列。

**任何未来弱延拓都给出 (F1)。** 使用 C 中的 Lipschitz 首出图 $t=h(z)$，柱内 $t<h(z)$ 是光滑原时空的一部分且全在 $\Sigma$ 未来。取非负光滑小图截断，支集远离柱底和侧面，在一块首出图上正。乘以斜率 $\omega=U^z/U^t$ 上的非负光滑截断，支集在 $|\omega|<c$，$c\,\mathrm{Lip}(h)<1/2$，$c$ 小到所有斜率一致类时，在零附近为一。将此乘积仅定义在柱内光滑原像侧，并在原时空的其余部分延零。这是 $P$ 上光滑函数，因为上图本身在原像外。图内速度、单位化因子、相空间测度密度均有一致界，$|d_H f|_U\lesssim1+|\widetilde\Gamma|$。故积分有限。在正则空间协动量 $p_i=g_{i\mu}U^\mu$ 下，
\[
 d\nu=dt\,dz\,dp/U^t,\qquad
 X=U^t(\partial_t+\omega\cdot\partial_z+\dot p\cdot\partial_p)
\]
其中括号内是约化 Hamilton 流。对 $t<h(z)-\epsilon$ 作散度积分，因 $X$ 保体积，唯一边界项为
\[
 \int f(h(z)-\epsilon,z,p)\big(1-\omega\cdot Dh(z)\big)\,dz\,dp .
\]
极限严格正。可用斜率替换 $p$，其 Jacobian 在小斜率上正且上下有界（空间块正定及单位类时归一化），故无须图上有联络迹。

**具有 (F1) 的数据在相对数据空间是 $F_\sigma$。** 这里使用各有限光滑演化块上的标准 Cauchy 稳定性与几何唯一性。更明确地，光滑最大类时测地线的单位提升给相空间坐标
\[
 \mathcal O_d=\{(\xi,s): -\ell_-(d,\xi)<s<\ell_+(d,\xi)\}
 \subset T\Sigma\times\mathbb R .
\]
每个最大类时测地线为不可延的因果曲线，因若有内部端点则在小光滑时间图中用 $d\log U^t/dt=-\Gamma^t_{\mu\nu}(1,\omega)^\mu(1,\omega)^\nu$ 得速度有界、固有时有限且可续。Cauchy 性给唯一横截面交点，故上述为全局相空间坐标，不要求基流无焦。测度为 $d\lambda_d(\xi)ds$，$d\lambda_d$ 是 $T^*\Sigma$ 上典范体积经 $w\mapsto h_\Sigma(w,\cdot)$ 拉回。每个紧块 $K\Subset\mathcal O_d$ 落在附近数据的 $\mathcal O_{d'}$ 中，截面测度、水平分布和水平范数在块上光滑收敛（逐有限阶）。这只需沿有限测地段作 Cauchy 稳定性再用光滑常微分方程参数依赖，紧性化为有限覆盖，不假设终身或端点连续。

取固定 $T\Sigma\times\mathbb R$ 上可数族光滑紧支 $0\le\psi\le1$，任意紧集及其开邻域可选一项在紧集等一、支于该邻域，例如取可数坐标球截断之有限个补的乘积再作补。对每个 $\psi$ 在开集 $\{\operatorname{supp}\psi\subset\mathcal O_d\}$ 内固定整数 $n$，要求存在如 (F1) 的非负 $f$，其积分上界为 $n$，且
\[
 \int\psi Xf\,d\nu\ge 1/n+\int(1-\psi)|Xf|\,d\nu .
 \tag{F2}
\]
逐个条件相对闭。事实上对收敛数据列，在极限的 $\mathcal O_d$ 内紧穷尽，用局部 $L^2$ 弱紧性及对角线提取 $f$ 和水平导数。局部光滑水平标架随数据收敛，分布检验确认弱导数身份，非负性和 $s<0$ 消失保持。局部弱下半连续性加穷尽保存总积分上界及 (F2) 右边，左边由紧支测试收敛。可度量拓扑中相对开集本身是 $F_\sigma$，故全部可数并为 $F_\sigma$。反过来 (F1) 总能用可积尾部截断选到 (F2)。因此只要不满足 (F1) 的数据稠密，未来弱延拓数据即为第一纲。这里没有对实际延拓图作弱极限，也没有声称弱极限本身仍是一张延拓图。


### F2. 放宽条件下的内禀零通量判据

设发展中有 A′ 的双零条带，取有限 $u$ 和 $v$ 宽度，假设全部 A′ 界统一成立，$M\ge1$ 控制 $|C|+|D_H C|+|D_K C|$ 且 $\int M(v)\,dv<\infty$。这里的 $D_H$ 仍为屏角微分，与相空间的 $d_H$ 有别。只需一方宿带时可在较大条带内取紧内 $u$ 宽度。再假定每条类时测地线与所用条带的交集连通或交段数有统一有限界。更弱地，只需每条线在该条带上 $\int(M(v)Xv+Xu)ds$ 一致有界。

对满足 (F1) 积分及过去消失条件的任意 $f$，沿几乎每个种子，$f$ 作为 $s$ 的函数有绝对连续代表且两端有有限极限。由 Fubini、过去消失及 $X=\partial_s$，
\[
 \int_{T\Sigma}\sup_s f(\xi,s)^2\,d\lambda_d
 \le 2\int_P |fXf|\,d\nu\le 2\|f\|_2\|d_H f\|_2 .
 \tag{F3}
\]
无限固有寿命端的极限为零。若能排除几乎所有有限寿命端的非零极限，则 $\int_P Xf\,d\nu=0$。

在 $P$ 上用 $U$ 本身作 A′ 观察者，$b=-g(U,K)$，$\bar b=-g(U,L)$，$Z_i=g(U,E_i)/b$，$q=|Z|^2$，$S_i=E_i+Z_i K$。水平微分时 $U$ 平行。取 $0<b_-<b_+<\infty$。由于 $Xv=b/a$，$Xu=\bar b$，$2b\bar b=1+b^2q$，在 $b$ 属此紧区间时由 (F3) 得
\[
 \int_{P|_{\rm 条带},\, b_-\le b\le b_+} f^2(M(v)+1+q)\,d\nu<\infty .
 \tag{F4}
\]
这里每条线的各方向增量总量由前述交段假设控制。$M$ 可先取光滑可积上包络，因为紧内截面上被控的量随 $v$ 连续，可对各紧层取连续上界再以一维光滑逼近稍加厚。若使用一般增量假设，则只需 $v$ 可测包络，后述计算均不沿 $v$ 微分，可在紧内层按 $L^1$ 逼近。

令 $\omega(b)\ge0$ 为紧支于上述开区间的光滑截断，$R(Z)=Z/\sqrt{1+q}$，考虑水平向量场
\[
 \mathcal W= \omega(b)\frac{C_{ij}}{\sqrt{M(v)}} R_j\, H_{S_i}.
\]
其水平长度至多 $c\sqrt M$，因为 $S_i$ 在 $U$ 静止空间为单位向量。水平提升关于 $d\nu$ 的散度等于平行保持 $U$ 时的基协变导数取迹。可在任意基点取正规坐标及正规正交标架确认，此时垂直联络系数消失，纤维双曲测度固定。由 A′ 的 (A3) 取 $\nabla U=0$，在截断的紧 $b$ 区间上，
\[
 \begin{split}
 |H_{S_i}\log b|+|\operatorname{div}_\nu H_{S_i}|&\lesssim1+\sqrt q,\\
 H_{S_i}Z_j&=-C_{ij}+O(1+q),\\
 |D_{S_i}C|&\le c(1+\sqrt q)M .
 \end{split}
\]
标架相关式在屏正规点使用。因 $D R$ 的最小特征值为 $(1+q)^{-3/2}$，最大特征值为 $(1+q)^{-1/2}$，故
\[
 -\operatorname{div}_\nu\mathcal W
 \ \ge\ \frac{\omega(b)|C|^2}{\sqrt{M(v)}(1+q)^{3/2}}
  -c\,\mathbf1_{\{b_-\le b\le b_+\}}\sqrt{M(v)}(1+\sqrt q).
 \tag{F5}
\]
用 $\varphi(u)\eta(v) f^2$ 测试，其中 $0\le\varphi,\eta\le1$ 为紧内截断，$\varphi$ 固定。$H_{S_i}v=0$，故无 $\eta'$。$H_{S_i}u=Z_i$，故 $\varphi'$ 只产生 (F5) 同型的误差。$d_H f$ 项由
\[
 c\|d_H f\|_2 \left(\int_{b\ {\rm 截断}} Mf^2\right)^{1/2}
\]
控制，所有误差由 (F4) 一致控制。为合法分部，先固定 $\eta$ 并加 $\rho(q/R_0^2)$，其中 $\rho=1$ 于 $[0,1]$，支于 $[0,2)$。固定紧内块上 $M$ 有界，$|H_{S_i}q|\lesssim\sqrt q(M+1+q)$，故新增项绝对值不超过 $c_\eta(1+\sqrt q)f^2\mathbf1_{q\ge R_0^2}$，令 $R_0\to\infty$ 消失。弱导数的平方链式法则可在紧块上按局部流坐标使用一维 Sobolev 链式法则，或经光滑一阶场的 Friedrichs 逼近。最后令 $\eta$ 穷尽，得到
\[
 \int_{P|_{\rm 条带}}
 \frac{\varphi(u)\,\omega(b) f^2 |C|^2}{\sqrt{M(v)}(1+q)^{3/2}}\,d\nu<\infty .
 \tag{F6}
\]

假设某种子末段在此条带进入 $v=v_*$，$u$ 趋于内点。其为单位类时测地线，A′ 对数界中加速度为零，故 $b,\bar b$ 有逐线正上下界，$q$ 有界，$dv/ds$ 正且两侧有界。对可数个 $\varphi,\omega$ 及条带使用 (F6) 后的 Fubini，知除零测度种子外，如果此末段有
\[
 \int^{v_*}\frac{|C(\gamma(v))|^2}{\sqrt{M(v)}}\,dv=\infty ,
 \tag{F7}
\]
则 $f$ 在该端的极限必为零。于是得到以下**稠密类充分条件**。

若在选定的真空数据拓扑中，稠密一类数据的每个全发展均可给出可数个上述条带，且对该发展几乎所有未来有限寿命类时种子，末段趋于某条带开放奇面并满足 (F7)，则泛型数据的全发展无未来弱延拓。有限寿命种子为零测的完整或几乎完整发展也可计入稠密类。两向分别有此稠密性即可，不必要求同一个稠密子集同时满足两向。证明为每个这种发展排除 (F1)，再用 F1 的可数闭条件及时间反向。

**关键区别。** 一般的 (A2) 发散单独并不蕴含 (F7)。这里的半次权损失是为了在相空间水平分部中只用弱紧性足以保留的总能量。几何分类和下界仅要求在稠密子类成立，未证明这样的稠密子类存在。


### F3. 与 B 的直接接合

在 B 的固定紧内 $u$ 条带取
\[
 M(V)\asymp 1+e^{\kappa t}t^{-\nu},\quad V=-e^{-\kappa t}/\kappa .
\]
(B2) 实际排除几乎每条真实生成线上的 $\int^\infty e^{-3\kappa t/2}|\chi|^2dt<\infty$。同样的分部中，首项改用 $e^{3\kappa t/4} D_t(pA)$ 一致 $L^2$，次项可用 $t^q e^{-2\kappa t}\lesssim e^{-3\kappa t/2}$。故 $\int |C|^2 M^{-1/2}dV=\infty$ 对几乎每个固定初始生成线标签成立。

这一结论传给几乎所有到达此面的单位类时测地线种子。先穷尽出一族，末段 $b,\bar b$、其倒数及 $q$ 同时有固定界，且共同的晚段 $V$ 范围固定。晚段的 $u,y$ 与其末端标签距离 $O(|V|)$。按 A 中垂线端点分布的证明改用 Liouville 测度，末端 $(u_\infty,y_\infty)$ 分布受 $du\,d\mu_h$ 控制。具体地对截断 $j\ge0$ 积
$\int d\lambda(\xi)\int\eta(V) j(u(V),y(V))\,dV$，用 $dV/ds\lesssim1$，$d\nu=d\lambda\,ds$ 及正规参考标架下的速度纤维有界，即得同样控制。真实生成线角终端映射双 Lipschitz，故几乎每个测地线末端对应一条能量发散的真实生成线。由 $D_H C,D_K C$ 界，该线上 $|C|$ 与测地线上对应值之差至多 $c |V| M(V)$。因 $\int V^2 M^{3/2}dV<\infty$，即得 (F7)。这并不提供完整出口分类。

### F4. 额外切向控制下，稠密类判据可用精确平方阈值

若条带另有
\[
 |D_K C|\le c(1+|C|),\qquad \int^{v_*}(v_*-v)M(v)^2\,dv<\infty,
 \tag{F8}
\]
且 $\int |C|^2\,dv$ 在几乎每条真实生成线上发散，则可去掉 F2 的额外下界 (F7)。以下改用受 [Li 角锥法](https://hexagonmath.org/pdf/2612.01346v1) 启发的测试，但在相空间作弱分部。

在 (F1) 加入 $\operatorname{ess\,sup}_{p\in M}\int_{P_p} f^2\,d\nu_p<\infty$。候选图构造的 $f$ 显然满足，因每纤维支集在同一紧速度锥。加入该条件后 F1 的相对闭证明不变，整数 $n$ 同时约束此上界。确切地，对有限光滑稳定的紧内基图和非负基试函数，先在有界速度范围取弱下极限，利用 $d\nu=d\mu_g\,d\nu_p$，再穷尽速度即可传递该界。

若 (F1) 成立，则存在一族正测度种子有非零终值。假定稠密类中几乎每个有限寿命种子末段有上述条带分类，取某个固定条带以及正且有限测度子族 $E$，使沿各自共同晚段 $f$ 的沿线代表有统一正下界，$u$ 在紧内区，$b,\bar b$ 及其倒数一致有界。令 $y_\infty$ 为这些线的角末端，$\nu_\infty=(y_\infty)_\#(\mathbf1_E d\lambda)$。如 F3，其为有限正测度，$\nu_\infty\le c\,d\mu_h$，且 $d_h(y(v),y_\infty)\le c(v_*-v)$。取正面积紧集 $J_0$，使对 $y\in J_0$ 及 $r\le r_0$ 一致有 $\nu_\infty(B_r(y))\ge c_0 r^2$，并且 $\nu_\infty|_{J_0}\ge c_0 d\mu_h|_{J_0}$。此由密度定理与可数穷尽选取。

固定条带中一个 $u_0$，写 $F_0(v,y)=1+|C(u_0,v,y)|$。因 $K=\partial_u$ 及 (F8)，$1+|C(u,v,y)|\asymp F_0(v,y)$。放大 $M$ 常数使 $F_0\le M$，其角 Lipschitz 常数至多 $M$。令
\[
 \psi(v,y)=\sup_{z\in J_0}\big(F_0(v,z)-C_1 M(v)d_h(y,z)\big)_+ ,
\]
$C_1$ 为充分大固定常数。则 $\psi\le F_0$，在 $J_0$ 等于 $F_0$，并有
\[
 \int_F\psi^2\,d\mu_h\le C\int_F F_0\psi\,d\nu_\infty .
\]
一种直接证明是对每个 $\ell>0$，支撑 $\psi>\ell$ 的点来自 $F_0(z)>\ell$ 的中心球 $B_{F_0(z)/(C_1 M)}(z)$。取半径缩成一半的球的互不交 Vitali 子族，使固定倍扩大后覆盖原球并集。每个半球上 $\psi>\ell/2$，且 $\nu_\infty$ 质量控制相应扩大球面积。因此 $\mu_h(\psi>\ell)\lesssim\nu_\infty(\psi>\ell/2)$，积分层蛋糕式即得。

在 F2 中以 $Q=\psi C/\sqrt{1+|C|^2}$ 代替 $C/\sqrt M$。则 $|Q|\le\psi,\ |D_HQ|\lesssim M,\ |D_K Q|\lesssim\psi$，最后一式用 $\partial_u\psi=0$。设 $I_\eta=\int\eta(v)\int F_0\psi\,d\nu_\infty\,dv$。同一水平分部的主项在 $E$ 管上控制
\[
 c\int_E\!\int\eta(v)F_0(v,y(v))\psi(v,y(v))\,dv\,d\lambda -C
 \ \ge\ c I_\eta-C .
\]
因为 $F_0\psi$ 角 Lipschitz 常数至多 $CM^2$，移至终端标签的代价由 (F8) 控制。主项在管外仍非负。误差中 $Mf^2$ 可积，其余由 Cauchy–Schwarz 及 (F4) 控制为
\[
 C+C\Big(\int\eta(v)\psi(v,y)^2 f^2\,d\nu\Big)^{1/2}
 \ \le\ C+C I_\eta^{1/2}.
\]
末步用了纤维上界、条带宽度和角锥不等式；积分限于条带。$\psi$ 只需屏方向 Lipschitz，因为测试场不微分 $v$。故 $I_\eta$ 有一致上界。穷尽得正面积的 $J_0$ 上几乎处处 $\int F_0^2\,dv<\infty$。真实生成线与末端角坐标在固定 $v$ 上相差 $O(v_*-v)$，通过 (F8) 及角导数界转回生成线即矛盾。严格说生成线末端的零测例外可由 Fubini 先选一个好 $u_0$。因此该加强后的 (F1) 不成立，足以得出同样的泛型结论。


## 有限区间判据 G：不预设视界分类

F 还可写成只需在有限光滑演化块上做验证的形式。下面给出两个版本。G1 是 (F1) 的严格对偶。G2 改用更强的必要条件，给直接由平行移动检验的充分条件。

### G1. 水平散度的有限检验

对给定发展、任一紧集 $K\subset P$，令
\[
 \mathfrak c(K)=\inf
 \left(\|X\eta-\operatorname{div}_\nu W-r\|_2^2+\|W\|_{2,U}^2\right).
\]
$\eta$ 为光滑紧支函数，$|\eta|\le1$，在 $K$ 上为一，允许在外面取负值。$W$ 为紧支光滑水平向量场，$r$ 为 $s<0$ 中紧支光滑函数。**不存在 (F1) 当且仅当每个紧集的 $\mathfrak c(K)=0$。**

若有 (F1)，取 $K$ 使其外的 $\int|Xf|$ 小于净通量四分之一，则每个 $\int\eta Xf$ 均有统一正下界，分部及 Cauchy–Schwarz 给 $\mathfrak c(K)>0$。反之若某值正，在 $L^2(P)\oplus L^2(P;\text{水平向量})$ 中将零与
$(-X\eta+\operatorname{div}_\nu W+r,W)$ 的闭凸包分离。该集合本已凸且到零距离为正。得非零对 $(f,G)$ 使所有配对均有同一严格正下界。$r$ 和 $W$ 的任意性给 $f=0$ 于过去，$G$ 是 $d_H f$ 的度量对偶。故 $\int\eta Xf\ge c>0$。在任一固定稍大紧邻域外令 $\eta$ 独立增添任意模不超过一的紧支试函数及其负，即得外面 $\int|Xf|<\infty$。穷尽得 $\int Xf>0$。若 $f$ 有符号，沿种子取绝对连续代表，因过去为零且 $Xf$ 可积，净通量为未来端值的种子积分，故 $f_+$ 的净通量至少同样大。弱链式法则给 $f_+$ 满足 (F1)。

将 $K$ 取为典范种子–固有时坐标中可数的有限个紧坐标盒之并，足以包住任意内紧集。固定 $K$ 于其共同存在的开集上，$\mathfrak c(K)<\epsilon$ 是开条件，因为一次严格检验只需紧支 $\eta,W,r$ 所在的有限演化块，水平场可用附近数据的相应水平分布投影，所有积分连续。因此若对每个这样的 $K$ 及 $\epsilon>0$，其共同存在开集的每个非空数据开子集内都能找到**一个**通过严格检验的数据，则残余数据无未来弱延拓。这里数据可依赖 $K$ 和 $\epsilon$，无须预先在稠密类上取得所有时间的分类。

### G2. 一个有限环路检验

改用 (F1) 的候选图密度，并归一为 $0\le f\le1$。该构造还满足纤维垂直导数平方可积，及每个基点的速度支集在其未来单位双曲面中的直径有统一上界 $D$，因为速度支在候选图内的固定小锥。取整数 $N$ 控制 $\int(f^2+|d_Hf|^2_U+|d_{\rm vert}f|^2+|Xf|)\,d\nu$。这些条件在 F1 的极限论证中保持。确切地，两类导数在每个内紧相空间块上控制普通 $H^1$，Rellich 给局部强 $L^2$ 及子列几乎处处收敛。可选共同光滑基图和光滑正交标架下的双曲纤维坐标，演化稳定性给坐标转换的局部光滑收敛，故强收敛在这种坐标中仍成立。对几乎每个基点及其几乎每对速度，若双曲距离 $>D$ 则 $f(p,U)f(p,U')=0$，由 Fubini 与逐点极限保持。可取代表使每个好基点的非零集合落在某个直径不超过 $D$ 的闭集（取纤维本质支集）。

**可数化持续下界。** 固定种子紧坐标盒 $B$ 和有理闭时段 $I=[a,b]\subset(0,\infty)$，$B\times I\subset\mathcal O_d$。对整数 $N,D$ 和正有理 $\epsilon$，要求存在上述密度，过去消失，且
\[
 \int_B\left(\frac1{|I|}\int_I f(\xi,s)\,ds
       -\int_a^{\ell_+(\xi)}|Xf(\xi,s)|\,ds\right)d\lambda_d(\xi)\ge\epsilon.
 \tag{G1}
\]
无需再加全球净通量下界。这在共同存在开集内相对闭，证明同 (F2)，尾项用 $B$ 内部穷尽，边界零测。每个未来弱延拓必满足某一项。由图密度的正净通量，存在正测度种子集的末端值正。对其中每个好种子，总变差尾部足够小且平均值足够大的一段有理 $I$ 存在。由可数性取共同 $I$，再对括号内可积函数用 Lebesgue 微分定理取正积分的小有理盒 $B$ 即可。

对满足该项的 $f$，记 $p(\xi)$ 为 (G1) 括号正部，则 $0\le p\le1,\ \int_Bp\ge\epsilon$，且几乎每个种子都满足 $f(\xi,s)\ge p(\xi)$ 对所有 $s\ge b$（沿线代表）。因而任意可测的后来参数集 $A\subset\{(\xi,s):\xi\in B,\ s>b\}$ 若在 $B'$ 中每个种子的时间长度至少 $\delta$，则
\[
 \delta\int_{B'}p^2 d\lambda \le \int_A f^2 d\nu .
 \tag{G2}
\]

**环路估计。** 设 $A$ 紧含于演化相空间（可测即可），有可测族 $F_\sigma:A\to P$，$0\le\sigma\le1$，满足以下条件。
- $F_0$ 为恒等，每条路径绝对连续且水平，即速度向量随基路径平行移动。$F_1$ 与 $F_0$ 有相同基点，末速度和初速度在该点的双曲距离严格大于 $D$。
- 路径全在某个内紧块，水平速度以路径上单位速度决定的正定范数计不超过 $L$，每个 $\sigma$ 有 $(F_\sigma)_\#(\mathbf1_A d\nu)\le C\,d\nu$。

则有
\[
 \int_A f^2\,d\nu\le C L^2 \int_P |d_H f|_U^2\,d\nu\le C L^2 N .
 \tag{G3}
\]
事实上由两端的测度控制和本质直径限制，$f(F_0)f(F_1)=0$ 几乎处处。对光滑逼近沿路径用微积分基本定理及 Cauchy–Schwarz，得到 $\int_A|f(F_1)-f(F_0)|^2\le C L^2\int_P|d_H f|_U^2$。严格地可先取含全部路径的稍大紧内块，在该块上用光滑逼近并取极限；端点项因推前界收敛。这个论证不用任一条指定曲线上有联络迹。

结合 (G2) 得具体矛盾检验。若把 $B$ 除去测度至多 $\epsilon/2$ 的例外后分成两类，第一类每个种子在 $b$ 后有不少于 $R$ 的寿命，第二类每个种子有一个如 (G2) 的共同参数集 $A$、时间长度下界 $\delta$，且 $A$ 上有上述环路，则
\[
 \frac{\epsilon^2}{4\lambda_d(B)}\le \frac{N}{R}+\frac{CL^2N}{\delta}.
 \tag{G4}
\]
第一类只用 $\int f^2\le N$。因此在任意非空数据开子集内，只要对该项找到一次反向严格不等式的有限演化实验，就排除了该项的内部。若对全部项做到这一点，即得泛型结论。允许多个环路集，右边最后一项作相应求和。无需环路族本身在扰动下连续，因为被排除的测试集已相对闭。

该有限检验从弱延拓的必要性质推出，和先行近 Kerr 预印本的平均 holonomy 思路有关。这里测试函数在相空间上，端点位移直接使用速度双曲距离，未用其 Kerr 波包构造；也未证明在任意渐近平坦真空开集中能实现所需实验。


## 判据 H：矩形环路给出无损平方阈值

15:09:13 北京时间恢复上下文。压缩前摘要最近记时约 15:02:30，期间无已知停机或等待。依负责人核对，上下文整理计正常工作，仍按原计划 15:21:44 满时。以下是 G2 与 A′ 的联合改进。与 F4 不同，这里不要求界定任意种子在图中的重返次数，也不用对奇侧导数给出逐点可积包络。

**命题 H。** 用 A′ 的规范，维持 $a,a^{-1},s,\gamma,\gamma^{-1},B,\beta,\tau,\zeta$ 的局部一致界，取有限角图并假设 $\partial_y\gamma$ 有界，且
\[
 \sup_{u\in J,y\in F} (1+|C|+|\partial_y s|)(u,v,y)\le M(v),\quad M\in L^1_v,\qquad
 \int_{J\times(v_0,v_*)\times F}|\not\nabla C|\,du\,dv\,d\mu_h<\infty .       \tag{H1}
\]
$J$ 为任意紧内 $u$ 段，$v_*<\infty$，$h$ 为参考屏度量，$\not\nabla$ 是 $\gamma$ 的联络。设相空间密度 $f$ 具有 G2 的界及纤维直径限制，**无需** (G1)。则在每个紧内 $u$ 段及每个紧速度范围 $0<c_0\le b,\bar b\le c_1$ 上有
\[
 \int_{v_1<v<v_*} f^2 |C|^2\,d\nu<\infty, \qquad v_1>v_0.                 \tag{H2}
\]
此结论尚未使用真空性。它是带速度截断的局部结论，不给全部速度的一致常数。

### H1. 标架及角边的坏集

只需在较小角片上证明，固定稍大角图。用 $K,L$ 及按 $\gamma$ 对坐标基 Gram–Schmidt 后的 $E_j$。沿角坐标向量 $\partial_i$ 的联络矩阵为
\[
 \mathcal N(z_i)+O(1),\quad (z_i)_j=g(C\partial_i,E_j),\qquad
 \mathcal N(z)K=0,\quad\mathcal N(z)L=z,\quad
 \mathcal N(z)E_j=z_j K .
\]
这是因为 $\nabla_{\partial_i}K$ 有界、$\nabla_{\partial_i}L$ 的奇项为 $C\partial_i$，屏内联络由 $\partial_y\gamma$ 控制。沿 $\partial_v=aL-s$ 的矩阵范数 $\lesssim M(v)$。对 $K,L$ 两列直接用 A′，屏列的屏分量用
$\partial_v\gamma=2aC-\mathcal L_s\gamma$ 和 Koszul 公式（$g_{vi}=-\gamma_{ij}s^j$）；故未假设 $\partial_v a,\partial_v s$ 受控。记 $Z=(z_1,z_2),\ Q=|Z|\asymp |C|$，则 $|\partial_y Z|\lesssim|\not\nabla C|+|C|$。

对充分大整数 $j$，按 $2^j\le Q<2^{j+1}$ 分层并选 $|z_i|\ge 2^j/\sqrt2$ 的方向，平局时按指标定。定大常数 $A$，令 $\ell=A2^{-j}$。在同一 $u,v$ 上从 $y$ 沿该方向走到 $y+\ell e_i$。若沿途 $Z$ 距起值超过 $\eta 2^j$，称起点坏，$0<\eta<1/4$。沿至第一个等号点的线段有 $2^{j-1}\le Q\le 2^{j+2}$，故
\[
 \eta 2^j \mathbf1_{\mathrm{bad}_{j,i}}(u,v,y)
 \le\int_0^\ell |\partial_i Z|(u,v,y+\rho e_i)
                  \mathbf1_{\{2^{j-1}\le Q\le 2^{j+2}\}}(u,v,y+\rho e_i)\,d\rho .
\]
积分后以 $\ell=A2^{-j}$ 求和，得到
$\sum_{j,i}4^j|\mathrm{bad}_{j,i}|\lesssim (A/\eta)\int|\partial_y Z|$，因为加宽后的层只有有界重叠。纤维截断体积一致有界，且 $0\le f\le1$，坏集对 (H2) 的贡献有限。

### H2. 好点产生确定大小的速度位移

以好点为起点，首边如上，第二边在固定角坐标走到 $v-\sigma 2^{-j}$，第三边退回起始角坐标，第四边回到起始 $v$，$\sigma\in[1,2]$。只考虑充分晚的 $v$ 和充分大的 $j$。首边平移在两端所选标架中为
\[
 \exp[-\mathcal N(\ell z_i(u,v,y))]+O_A(\eta+2^{-j}).
\]
这是线性常微分方程扰动估计，首边两系数的积分范数均为 $O_A(1)$，差的积分范数 $O_A(\eta+2^{-j})$。若 $U=\bar b K+bL+w$，则
\[
 e^{-\mathcal N(x)}U=U-bx+\big(-w\cdot x+b|x|^2/2\big)K,\quad
 -g(U,e^{-\mathcal N(x)}U)=1+b^2|x|^2/2 .
\]
因而可先取 $A$ 使 $|x|\ge A/\sqrt2$ 时位移至少 $D+1$。第二、四边的系数积分范数由晚尾的 $\int M$ 控制。第三边的系数积分范数 $\lesssim \ell M(v-\sigma2^{-j})$，对 $\sigma$ 的平均 $\lesssim A\int_{\rm tail}M$。先固定 $A$，再取 $\eta$ 小，最后取尾段短且 $j$ 足够大。对每个好点至少有长度 $1/2$ 的可测参数集合使得后三边的平移均任意接近恒等，故总位移严格大于 $D$。接受参数的全程速度在标架中留在统一紧范围，每边以 $0\le r\le1$ 线性参数化时，路径切向量在平移观察者的正定范数下均 $\lesssim_A 2^{-j}$。

### H3. 反向映射的加权重数

记四边的水平提升为 $F^k_{r,\sigma}$，隐去 $j,i$。用 $\omega(r)=\sqrt{r(1-r)}$，因 $\int_0^1\omega^{-1}<\infty$，G2 的论证给出在好起点及接受参数上积分意义下的不等式
\[
 4^j f(p,U)^2
 \ \lesssim_A\sum_{k=1}^4\int_0^1\omega(r)
           |d_H f|_U^2(F^k_{r,\sigma}(p,U))\,dr.                 \tag{H3}
\]
这里右侧正定范数在输出点取。确切地，先固定 $j,i$，再截去端点附近一段以在内紧相空间块工作。每个固定 $r,\sigma,k$ 的基映射是平移，纤维映射为双曲等距，故 $d\nu$ 的推前密度仅有一致有界的基体积比，限制定义域不增此界。两端因此可用本质直径限制，端点差平方至少为起点平方。对光滑逼近先估端点差平方的积分，再用局部 $H^1$ 收敛取极限，最后单调穷尽，得所述积分形式。这里也可对每个可测起点子集作同样估计。

左侧对接受参数积分后仍至少有一半权重。首边输出满足 $Q\asymp 2^j$，故右侧第一项对 $j$ 直接有界重叠。其余三边的输出 $v'=v-h\sigma 2^{-j}$，分别有 $h=r,1,1-r$。起点必须满足 $M(v)\gtrsim 2^j$。对给定输出点，除去零测端值，求和后的密度由下式控制
\[
 \sum_j\int_1^2\mathbf1_{\{M(v'+h\sigma 2^{-j})\ge c2^j\}}\,d\sigma
 \le \frac1h\int \sum_{2^j\le M(t)/c}2^j\,dt
 \ \lesssim\ \frac{\|M\|_1}{h}.
\]
由于 $\omega/h$ 在三种情形下均可积，右侧总和由固定常数乘 $\int |d_H f|_U^2\,d\nu$ 控制。低层或非晚尾由局部光滑及 $\int f^2<\infty$ 处理。这证明 (H2)。


### H4. 真空传递和全局含义

在 H 上加 $\mathrm{Ric}(L,L)=0$ 和 $\int|K m|\,du\,dv\,d\mu_h<\infty$。若几乎每个 $(u,y_0)$ 上真实生成线 $\int^{v_*}|C|^2\,dv=\infty$，则任何 G2 密度在到达该面（末段留在紧内 $u$，$v\uparrow v_*$）的测地线种子上几乎处处终值为零。

若否，取正测度种子子族，按 F3 穷尽，末段 $b,\bar b$ 和倒数有统一界，且 $f$ 沿每条末段有正下界。这一步速度界只用 A′ 的两个对数等式，取加速度零，$|w|^2=2b\bar b-1$ 及 $\int (b+\bar b+M b)\,ds<\infty$。由 (H2) 和 Liouville 分解，几乎每条该测地线上 $\int |C|^2\,dv<\infty$。同理，基点上的 $|Km|+|\not\nabla m|$ 时空可积，速度截断后的纤维体积有界，故几乎每条线上两者也对 $dv$ 可积。于是
\[
 \frac{d}{dv}m = a\left(-|C|^2+\frac{\bar b}b Km+\frac1b w(m)\right)
\]
沿几乎每条该线可积，末端 $m$ 有限。另一方面由 F3 的末端分布和 A′ 的真生成线角流，几乎每条该线末端对应一个真实生成线发散标签。对每个固定负阈值，真实生成线上 $m$ 在某个内截面已低于阈值，连续性给标签开邻域，$Lm=-|C|^2$ 将之维持到全部更晚截面。移动测地线的对应标签趋于该标签，故其上 $m\to-\infty$，矛盾。

因此，若在稠密类上，几乎所有有限寿命种子的末端都落在可数个 H4 面中，则由 G2 的相对闭性，所有未来弱延拓数据构成第一纲集。反向时间同理，两个稠密类可不同。实际上 H4 面的例外只需在到达种子的末端分布下为零。B 的已覆盖旋转内区满足这些输入（角导数是光滑特征结果中已有的上界），但从该开片至整个 Cauchy 数据类的稠密断言依然缺失。这里的“无损”只指光学能量指数，不宣称对数据的假设为最弱。


## 判据 I：类空切片的体积收缩与速度增长

H 针对非退化双零图。另一种可与 H4 混用的出口判据允许参考图空间度量塌缩或无界，只用 G2 密度的纤维直径。它适用于任意维数，以下仍取三维空间。

**命题 I。** 在光滑内部条带 $(t_0,t_*)\times U$ 上，$t$ 为时间函数，切片未来单位法向为 $N$，体积为 $\rho(t,x)\,dx$，$b=-g(U_{\rm geo},N)$。考虑末段留在某个紧内空间片 $V$ 并趋向 $t_*$ 的单位测地线种子。若存在一列共同晚切片 $t_j\uparrow t_*$ 和正可测密度 $\lambda_j(x)$，满足
\[
 \sup_j\int_V\lambda_j(x)\,dx<\infty,\qquad
 \frac{b(t_j)\rho(t_j,x(t_j))}{\lambda_j(x(t_j))}\longrightarrow0
 \quad\text{对几乎每个所考虑种子},                               \tag{I1}
\]
则 G2 密度在这些种子上几乎处处终值为零。可对可数不同子族分别使用不同 $V,t_j,\lambda_j$。可将趋零改成倒数的前 $n$ 项 Cesàro 平均趋于无穷。结论对准处于条件中的种子成立，其他末端不受此命题限制。

事实上，反设存在有限正测度种子集 $E$，其共同晚段沿线 $f\ge c>0$，且自某截面起每次取最后一次穿过该内图切片的交点。交点映射是单射，Liouville 通量给
\[
 d\lambda_{\rm seed}=b\rho\,dx\,d\nu_U.
\]
这可由 $d\mu_g=\alpha\rho\,dt\,dx$ 及 $dt/ds=b/\alpha$ 直接得到，$\alpha$ 是 lapse。沿各个种子局部横截面变换光滑，可数分片即可，即使同一测地线先前多次穿过内图也不需重数因子。注意 $f$ 及其直径限制只在时空几乎处处有定义。对几乎所有共同晚 $t$，用 Fubini 和直径 $D$ 双曲球体积上界 $C_D$ 有
\[
 \int_E \frac{\lambda(x(t))}{b(t)\rho(t,x(t))}\,d\lambda_{\rm seed}
       \le C_D\int_V\lambda(x)\,dx .                              \tag{I2}
\]
它对任意指定的内截面也成立：先对连续非负 $\lambda$ 用相邻好时刻、沿线连续性和 Fatou，得到该截面的测度支配，再以测度逼近传至任意 Borel $\lambda$。选 $V$ 时可略加大至共同内图，把 $\lambda$ 截断延零到较大片；若需要可先对整个片上紧支连续函数建立支配再限制到 $V$。对 (I2) 取 $\lambda_j$ 用 Fatou 或其 Cesàro 版即与 (I1) 矛盾。这里 $\lambda_j$ 是基坐标体积参考权，和测地种子测度无关。

### I1. 同步真空条带的精确耗散式

设 $g=-dt^2+h(t,x)$，$B=\tfrac12 h^{-1}\partial_t h$，$k=-\operatorname{tr}B>0$，$P=-B/k$。沿单位测地线写 $U_{\rm geo}=b(N+v)$，$v=dx/dt$，$|v|_h^2=1-b^{-2}$。由 $\partial_t k=|B|^2,\ \partial_t\log\rho=-k,\ \tfrac{d}{dt}\log b=-B(v,v)$，得到
\[
 \frac d{dt}\log\frac{b^2\rho}{k}
 =-k\left(\left|P-v\otimes v^\flat\right|^2+1-|v|^4\right)
    +v\big(\log(\rho/k)\big).                                    \tag{I3}
\]
这里 $\rho$ 指固定坐标下的体积系数。右端中的有符号空间导数不可随意删除。第一项括号展开恰为 $1+|P|^2-2P(v,v)$。若
\[
 \liminf_{t\uparrow t_*}\int_V k\rho\,dx<\infty,\qquad
 \int_{t_1}^t\left[k\left(\left|P-v\otimes v^\flat\right|^2+1-|v|^4\right)
          -v\big(\log(\rho/k)\big)\right]dt'\to+\infty             \tag{I4}
\]
对几乎每个所考虑种子成立，取第一条件有界的子列以及 $\lambda_j=\sqrt{k\rho}(t_j)$ 即得 (I1)，因为 $\int_V\sqrt{k\rho}\le |V|^{1/2}(\int_V k\rho)^{1/2}$。第一条件的一个充分条件是 $\int R(h)_+\rho\,dx\,dt<\infty$，因为真空约束给 $\partial_t(k\rho)=R(h)\rho$。第二条件只需 $\int\|\nabla\log(\rho/k)\|_{L^\infty(V,h)}dt<\infty$ 和沿几乎每条线
\[
 \int^{t_*}k\,\operatorname{dist}^2_h
       \big(P,\{z\otimes z^\flat:|z|_h=1\}\big)\,dt=\infty.
\]
事实上 $\operatorname{tr}P=1$，故最大特征值正，$1+|P|^2-2P(v,v)$ 至少等于该距离平方。无需 $P$ 有逐点极限，也不要求一直远离所有秩一投影。

**校验。** 对 $h=\sum_i(t_*-t)^{2p_i}(dx^i)^2$，$\sum p_i=\sum p_i^2=1$，有 $k\rho=1$，空间导数误差为零。只要 $\max p_i<1$，耗散至少为 $2(1-\max p_i)/(t_*-t)$，每条末段在坐标中收敛，故 I 排除这类全部出口。$(1,0,0)$ 的平坦例中，沿第一方向动量非零时 $b\rho$ 可趋非零，判据正确地不作排除。这个演算是对局部模型作检查，不把 Kasner 数据当作渐近平坦数据。若所有有限寿命种子在稠密数据类上几乎处处由 H4 和 I 的可数子族覆盖，G2 的第一纲结论仍成立。


### I2. 有限段的联合检验

对 G2 的每一项，可将 (G4) 中第二类再细分。若一块种子集 $E_i$ 在 $s>b_{\rm time}$ 时横穿一张给定光滑类空截面 $S_i$，此处 $b_{\rm time}$ 为 (G1) 时段上端，选每条线的一次穿越，则
\[
 \int_{E_i}p^2\,d\lambda_{\rm seed}
 \le C_D\int_{S_i} B_i\,d\mu_{S_i},                              \tag{I5}
\]
只要该支的法向能量 $-g(U_{\rm geo},N_i)$ 在穿越点被某个正可测函数 $B_i$ 从上控制。证明为取得通量界 (I2) 时保留因子 $p^2$，用 $p\le f$ 和 $0\le f\le1$，选择参考密度 $B_i\rho_i$。即便是事先指定的截面，也可在内紧片和紧速度区先横向流动极小时间，再对连续权取 Fatou，最后穷尽。若同一截面在多个坐标片中使用，先分解成不交可测片。只需对所选穿越支上的速度给界，其他路过该片的种子无限快也不影响 (I5)。

因此可将一个种子盒（去掉测度 $\le\epsilon/2$）分给三种实验证据，即长寿命、G2 闭环、I2 截面。以下严格不等式即排除给定的 G2 项
\[
 \frac N R+\sum_{\rm loops}\frac{C_iL_i^2 N}{\delta_i}
       + C_D\sum_{\rm slices}\int_{S_i}B_i\,d\mu_{S_i}
       <\frac{\epsilon^2}{4\lambda_d(B)} .
\]
若没有某类别就删除相应项。它只涉及给定有限光滑区域的几何和测地流。对于这一充分条件，不需要辨认任何极限边界。这里仍缺少从初始真空约束空间任意给定非空开集找到所需实验的证明。

### 余下障碍和查错记录

- 15:12–15:19 北京时间继续检查能否去掉 H 的角导数成本。尝试直接以 $\partial_v\gamma$ 对速度矩分部，转移到 $\partial_y\gamma$，但速度截断带内会出现符号不定的 $|C|^2$ 项。若不截断，$g_U$ 下 $\partial_v$ 的范数可随速度无界，G2 的纤维直径只给相对速度界。未把该尝试当作命题。H 的证明仍要求 (H1)。
- I 的 $\rho$ 为坐标体积密度，不能把 $v(\log(\rho/k))$ 当成标量不变误差为零。若改空间坐标，(I1) 中的参考密度同步变换，(I3) 中增加的沿线全导数须保留。对 $\max p_i=1$ 平坦例失效是必要检查，体积趋零本身不足以证明阻断。


## H5. 末段改进：完全去掉 H4 的 $K m$ 假设

**改进结论。** H4 的结论只需 H、$\mathrm{Ric}(L,L)=0$ 和几乎处处真实生成线平方发散。无须对 $K m$ 作任何假设。保留 H4 作为有额外切向界时的逐线证明。此处把 Raychaudhuri 方程对相空间密度作一次平衡积分，正好可利用 (H2)。

在单位类时切丛上考虑 $H_L$。取光滑非负截断
\[
 \Psi=\phi(u)\psi(b,\bar b),\qquad
 \phi\in C^\infty_c(I),\quad \psi\in C^\infty_c((0,\infty)^2).
\]
因 $Lu=0,\ \nabla_L L=0,\ \nabla_L K=\zeta$ 有界，$H_L\Psi$ 在稍大的紧内 $u$、紧速度区域有界且在其外为零。事实上 $H_L\bar b=0,\ H_L b=-g(U,\zeta)$。又 $\operatorname{div}_{\nu}H_L=\operatorname{div}_g L=m$。故
\[
 \operatorname{div}_{\nu}\!\left(m\Psi f^2 H_L\right)
  =(m^2-|C|^2)\Psi f^2 +m(H_L\Psi)f^2+2m\Psi f H_L f .             \tag{H4}
\]
右端直到终端绝对可积。首项用 $m^2\le2|C|^2$ 和 (H2)，次项也可仅用 (H1) 及纤维体积，末项用 Cauchy–Schwarz、(H2) 以及紧速度上 $|L|_U\lesssim1$。局部 $H^1$ 给出分布恒等式，只以 $v$ 的单变量试函数检验。于是
\[
 J(v)=\int m\Psi f^2\,du\,d\mu_\gamma\,d\nu_U
\]
有沿 $v$ 的绝对连续代表和有限端值，因 $H_L v=1/a$ 抵消基体积的 $a$。这是所有紧内截断上的结果，无需角边界项。

现在反设有正测度种子族，其末段 $f\ge c>0$，速度和 $u$ 落在 $\Psi=1$ 的区域，共同穿过所有充分晚的 $v$ 截面。按 H4 穷尽可得此族，记为有限测度的 $E$。Raychaudhuri 给 $m\le m_0$，$m_0>0$ 可取共同早截面的统一上界加正常数。由 $J(v)$ 的有界性和 $0\le f\le1$ 可得
\[
 \sup_{\text{几乎处处的晚 }v}\int (m_0-m)\Psi f^2\,du\,d\mu_\gamma\,d\nu_U<\infty
\]
（上式取本质上确界）。在共同末段的 $v$ 截面上种子通量为 $b\,du\,d\mu_\gamma\,d\nu_U$，其中 $b$ 在所选族一致有界。因此
\[
 \operatorname{ess\,sup}_{v\text{ 晚}}\int_E
    (m_0-m)(u_\xi(v),v,y_\xi(v))\,d\lambda_{\rm seed}(\xi)<\infty.
\]
然而如 H4 最后所证，由末端分布绝对连续和真实生成线的单调性，几乎每条这些种子上 $m\to-\infty$。对任一趋终端的好截面序列用 Fatou 即矛盾。此证明不沿移动曲线微分 $m$，也不需要导数在任何指定截面有迹。

因此本席建议最短路径用 **F1、G2、H1–H3、H5 与 I**。H4 只取其种子穷尽和末端分布部分。在 H1 的假设中 $\not\nabla C$ 现在只参与角边坏集估计。


### H5 的截面版本

上段还可完全不使用测地线端点映射。对固定 $R>0$，早截面上的真实生成线标签满足 $m_0-m(v)\le R$ 的集合测度趋零，直接由逐线发散及有界收敛。A′ 的角流雅可比一致有界，故晚截面上同一不等式的基测度也趋零。事实上此处只需正向面积上界，这由 $\partial_v\log d\mu_{\gamma,\mathrm{流拉回}}=a m$ 的上界即得。以刚证出的带权积分界 $C_\Psi$ 得
\[
 \limsup_{v\uparrow v_*}^{\rm ess}\int\Psi f^2\,du\,d\mu_\gamma\,d\nu_U
 \le C_\Psi/R .
\]
令 $R\to\infty$，可知每个紧速度片上的截面质量本身趋零。正测度的持续种子管由 $b$ 的通量公式给出相反的一致正下界。该版本仅使用内截面映射，既不选择终端截面上的 $f$ 代表，也不需要终端标签连续。核查 H5 时可采用这一版本。


## 收卷

D 席 /root/d，2026-12-26 北京时间准备 14:21:18–14:21:44（26 秒），有效主攻 14:21:44–15:21:44（60 分钟，余 0）。上下文压缩依负责人核对计正常工作，无另知停机、等待或安全中止。配置回显限制见开头。仅本题一次标准轮。结论仍为部分推进，未证也未否定全猜想，不启动其他轮或终审。
