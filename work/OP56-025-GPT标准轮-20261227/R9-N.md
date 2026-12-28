# R9-N　有中心裸端的出射视界与光滑初值

2026-12-27 UTC 11:07:55 接续，新增 N 席，按派单 Max Fast，实际标识未另核。只做第九轮余段，预计至 11:33:34。范围依 [R1 题面](R1-全局审视.md)，沿用全阶加权光滑真空约束空间 \(X\)。目标是原题否定。下述条件性结果不主张已经找到非贫乏数据族。

## 1　先分开奇点形成和出射视界

读 [R1-B](R1-B.md) 后选择从出射一侧审查否定机制。[Shlapentokh-Rothman 内部文 Remark 1.2](https://arxiv.org/pdf/2204.09891#page=6) 明确其构造在入射锥的横向只有有限正则性。[Rodnianski–Shlapentokh-Rothman 外部文 Remark 1.2](https://arxiv.org/pdf/1912.08478#page=5)（下称 RSR）讨论了出射视界的 Hölder 连续性。对本题还要在同一非退化图中检验联络局部平方可积。本节至 §3 给出一条直接由 RSR 第 9 节的低阶量可检验的充分条件。它也适用于大振幅、不具相似性且内侧光滑的真空发展。不需在出口处控制完整曲率或原坐标中坏方向的 lapse 导数。

取双零带 \(u_*\le u<0,\ v\in J,\ x\in S^2\)，\(J\Subset(0,\infty)\) 为有内点的闭区间。度量写成
\[
 g=-4A\,du\,dv+q_{AB}(dx^A-b^A dv)(dx^B-b^B dv),
 \qquad A=\Omega^2>0 .
\]
两项微分间用对称乘积，故 \(g_{uv}=-2A\)。令
\[
 L=A^{-1}\partial_u,\qquad D=\partial_v+b,\qquad
 k=\Omega^{-1}\underline\chi,\quad h=\Omega\chi,\quad
 n=\underline\eta,\quad e=\eta,\quad \lambda=D\log A .
\]
这里 \(g(L,D)=-2\)，\(k,h\) 分别为 \(L,D\) 的零第二基本形式。依 RSR §2 记号，\(2e=(\nabla_L D)^\top,\ 2n=(\nabla_D L)^\top\) 取降指标，\(\lambda=-4\Omega\omega\)。有
\[
 d_x\log A=e+n,\quad
 \partial_u q=2Ak,\quad
 \partial_u b=2A(e-n)^\sharp,\quad
 \partial_v q=2h-\mathcal L_bq . \tag{1}
\]
Sobolev 范数在固定光滑球面计算，等价地用固定有限图卡。

**命题 N1。** 假设内侧光滑、真空，且整个带上
\[
 \sup_{u,v}\big(\|q\|_{H^3}+\|q^{-1}\|_\infty+
                   \|h\|_{H^2}+\|n\|_{H^2}\big)<\infty .
 \tag{2}
\]
记 \(N=1+\|k\|_{H^2}+\|e\|_{H^2}+\|\lambda\|_{H^2}\)，设
\[
 \sup_{v\in J}\int_{u_*}^0 \|A(u,v)\|_\infty N(u,v)^2\,du<\infty .\tag{3}
\]
则每个内角片及 \(v\) 内段的末端都允许连续非退化、联络局部平方可积的度量延拓。在光滑内侧使用光滑坐标，末端为 \(C^1\) 类光图。

若此带已开嵌入整体双曲的 \(M\)，且 \(u\uparrow0\) 的内段上无序列在 \(M\) 中积聚，则上述延拓可粘到整个 \(M\)。特别地，若各层在一条无未来端点的类时曲线 \(c\) 上越来越晚的点的因果未来，亦即有趋向其参数上端的 \(t(u)\) 使这层包含于 \(J^+(c(t(u)))\)，就满足该条件。此处只需一块出射带，无须给奇点本身或全部视界加点。

### 1.1　控制 \(v\) 方向导数

常数可依赖 (2)、(3) 及底面 \(u=u_*\) 上的光滑数据。以下省略球面上的范数下标，用 \(a=\|A\|_\infty\)。由 (1)，\(H^2(S^2)\hookrightarrow L^\infty\)，
\[
 \|b\|_\infty+\|\partial_x b\|_2\lesssim1,\qquad
 \|\partial_v q\|_2\lesssim1,\qquad
 \|\partial_v\log A\|_\infty+\|\partial_x\partial_v\log A\|_2\lesssim N .\tag{4}
\]
事实上 \(\|\partial_u b\|_\infty\lesssim aN,\ \|\partial_x\partial_u b\|_2\lesssim aN^2\)，再用 \(\partial_v\log A=\lambda-b\cdot(e+n)\)。若有定界的 \(H^3\) 度量和逆的 \(L^\infty\) 界，协变和固定球面坐标的至多二阶张量导数可等价使用。

令 \(\mathcal A=\Omega^2\alpha,\ B=\Omega\beta\)，均指两个或一个 \(D\) 的 Weyl 分量，另记通常的 \(\rho,\sigma\)。Gauss、法丛曲率和出射 Codazzi 给
\[
 \|(\rho,\sigma,B)\|_{H^1}\lesssim N .\tag{5}
\]
例如 \(\rho\) 的项是 \(K_q,h k\)，\(\sigma\) 用 \(\mathrm{curl}\,n,h k\)，\(B\) 的项是 \(\not\nabla h,(e,n)h\)。由 RSR (2.13) 以及 \(e+n=d_x\log A\)，
\[
 \|\partial_v e\|_2+\|\partial_v n\|_2\lesssim N .\tag{6}
\]
将投影导数换为分量导数时出现 \(b\cdot\partial_x e,\ (\partial_x b)e,\ he\) 等，(4) 正足够。由 (1) 再有 \(\|\partial_v\partial_u b\|_2\lesssim aN^2\)，从而 \(\|\partial_v b\|_2\lesssim1\)。

为控制 \(\partial_v^2 A\)，只需补出一个好方向曲率。RSR (2.22) 对 \(\mathcal A\) 的权正好抵消 \(\underline\omega\)。以下星号表示由 \(q\) 作有限次缩并及数值线性组合。
\[
 \not\nabla_L\mathcal A
 = k*\mathcal A+\not\nabla B+(e,n)*B+h*(\rho,\sigma)
 \tag{7}
\]
其中 \(\not\nabla B\) 也按相应对称无迹线性组合理解。由 (5)，换到固定角分量后
\[
 \|\partial_u\mathcal A\|_2\lesssim
   a(N\|\mathcal A\|_2+N^2).
\]
由 (3) 和 Gronwall，\(\sup_{u,v}\|\mathcal A\|_2<\infty\)。RSR (2.27) 的 \(D\rho\) 只含 \(\not\nabla B,(e,n)*B,h\rho,k*\mathcal A\)，故
\[
 \|\partial_v \rho\|_2\lesssim N^2.
\]
这里用 (5) 移去 \(b\cdot\partial_x\rho\)，没有使用两个 \(L\) 的坏曲率。

最后由 RSR (2.18) 得
\[
 \partial_u\lambda=A\,(-2\rho-2|n|^2+4e\cdot n).\tag{8}
\]
关键是括号内没有 \(|e|^2\)。由 (2)、(4)–(6) 及 \(\partial_v\rho\) 的界，对 (8) 求导得 \(\|\partial_v\partial_u\lambda\|_2\lesssim aN^2\)，故 \(\|\partial_v\lambda\|_2\lesssim1\)。于是再微分 \(\partial_v\log A=\lambda-b\cdot(e+n)\) 可得
\[
 \|\partial_v^2\log A\|_2\lesssim N,\qquad
 \|\partial_i\partial_j A\|_2\lesssim aN^2
 \quad(i,j\in\{v,x^1,x^2\}).\tag{9}
\]

### 1.2　仿射坐标与延拓

取
\[
 U(u,v,x)=\int_{u_*}^u A(s,v,x)\,ds,\qquad P_i=\partial_i U
\]
其中求导固定旧 \(u\)。从底部积分保证 \(U\) 在原来光滑的内侧依然光滑。由 (9)，\(\|\partial_iP_j\|_2\lesssim1\)。另一方面，(1)、(4) 给
\[
 F=(q,b,P_i),\qquad |\partial_uF|\lesssim A N .
\]
特别是 \(P_i\) 一致有界。因 \(U\) 随 \(u\) 单增有界，关于 \((v,x)\) 等度 Lipschitz，故一致收敛于 \(U_0(v,x)\)。由 Cauchy–Schwarz，
\[
 \int_u^0 A(s,v,x)N(s,v)\,ds
 \lesssim |U_0(v,x)-U(u,v,x)|^{1/2}.
\]
所以 \(F\) 亦一致收敛，有连续迹，且 \(U_0\in C^1,\ P_i|_0=\partial_i U_0\)。在新坐标下
\[
 g=-4\,dU\,dv+4 P_i\,dy^i\,dv+
              q_{AB}(dx^A-b^A dv)(dx^B-b^B dv),\qquad y=(v,x).
 \tag{10}
\]
行列式 \(-4\det q\) 远离零。图上沿切向第一、二项相消，因而图为类光。又
\[
 \partial_UF=A^{-1}\partial_uF,\qquad
 \partial_i|_U F=\partial_i|_u F-P_i\partial_U F .
\]
在 \(dU\,dv\,dx=A\,du\,dv\,dx\) 下，前式由 (3) 为 \(L^2\)，后式第一项由 (4)、(6) 之后的 \(b\) 估计和 (9) 积分所得的 \(P_i\) 导数界为 \(L^2\)。由 \(F\) 有界，(10) 的分量均属 \(C^0\cap W^{1,2}\)。

在小盒中将分量按 \(U\mapsto2U_0(v,x)-U\) 偶反射。此处只反射系数函数，外侧无场方程要求。图 Lipschitz，分量有相同连续迹，拼接为连续非退化的 \(W^{1,2}\) 度量。取跨图盒并沿图下开放部分用原光滑坐标粘到 \(M\)。若粘合后不 Hausdorff，必有该开放部分的一列点在盒内趋向图上点，同时在 \(M\) 中有极限，正是被排除的内积聚。在中心曲线条件下，若有这种极限，取极限的严格未来点 \(p\)，曲线尾部便囚于 \(J^+(c(t_0))\cap J^-(p)\) 这一紧因果钻石，违反强因果性。证毕。

## 2　与 RSR 外部解逐项对接

[RSR §9 定理 9.1、定义 9.2–9.4 和引理 9.3](https://arxiv.org/pdf/1912.08478#page=94) 适用于其 Region III。取固定 \(0<v_1<v_2<\infty\)，取 \(u_*<0\) 足够靠近零使整条末带在该区。使用该节移到 \(e_4\) 方向的 shift，不能换回第 10 节的原始角坐标再照抄式 (1)。按该文定义 2.1，signature 是 \(e_3\) 个数减 \(e_4\) 个数。第 9 节权为 \(\Omega^{-s}\)，故好量是 \(h=\Omega\chi,\ n=\underline\eta,\ \lambda=-4\Omega\omega\)，只可能有 \((-u)^{-p}\) 损失的是 \(e=\eta,\ k=\Omega^{-1}\underline\chi\)。度量估计和 Sobolev 等价给 (2)，且在固定带有
\[
 N\lesssim_J 1+(-u)^{-p},\qquad
 \|A\|_\infty\lesssim_J (-u)^{-C\epsilon^{1-\delta}} .
\]
因 \(2p+C\epsilon^{1-\delta}<1\)，(3) 成立。故该模型出射侧确有 (10) 的连续、非退化、\(W^{1,2}\) 延拓。此处推导只涉及有限阶导数，RSR 的内侧在离开 \(v=0\) 的带上取足够高的有限阶即足够。对题设内侧光滑的真空发展则坐标过渡完全光滑。没有由这一局部延拓逆推任何穿过 \(v=0\) 的光滑初值或它们的稳定性。

若只读外部定理 1 的定性 Hölder 描述，单凭连续性模不能推出平方可积。上面具体用到的是第 9 节的结构方程和带权估计。本文不作这条推论的首创性断言。

## 3　只用入射总膨胀，不问该方向的角向集中

可以把 (3) 中最敏感的 \(k\) 改成单个有符号的平均膨胀条件。一个障碍是 Bianchi 中的 \(k*\mathcal A\)。其角分量可能各只有 \(L^2\) 界。下面利用 \(\partial_v^2 U\) 中的两重积分和真正的仿射剩余长度处理这一缺口。

**定理 N2。** 上述真空带中，写 \(\mathcal B=H^1(S^2)\cap L^\infty(S^2)\)，\(d\mu_*\) 是任一固定光滑正密度。把 (2)、(3) 换成
\[
 \begin{split}
 &\sup_{u,v}\big(\|q\|_{H^2}+\|q^{-1}\|_\infty+
                   \|h\|_{H^2}+\|n\|_{\mathcal B}\big)<\infty,\\
 &N_0=1+\|e\|_{\mathcal B}+\|\lambda\|_{\mathcal B},\qquad
 \sup_v\int_{u_*}^0 a N_0^2\,du<\infty,\quad a=\|A\|_\infty, \tag{11}\\
 &\inf_{u,v}\int_{S^2}\operatorname{tr}_q k(u,v,x)\,d\mu_*(x)>-\infty .
 \tag{12}
 \end{split}
\]
则 N1 结论成立。整个证明没有用 \(k\) 的任何角向导数，甚至不要求单条射线的总剪切平方有统一界。且在 (11) 下，若要求在同一个 (10) 型仿射图的**整个固定 \(v\) 带**有平方可积联络，则必要的相应条件是 (12) 的 \(v\) 积分版。这不排除更奇异的改图。

### 3.1　两种互补的聚焦界

固定 \(v,x\)，以 \(s=U\) 作仿射参数，\(\ell=U_0(v,x)\)。写 \(H=\operatorname{tr}k\)，则
\[
 \partial_s H=-|k|_q^2,\qquad
 H=\partial_s\log\sqrt{\det q}.
\]
故 (12) 等价于
\[
 \sup_v\int_{S^2}\int_0^\ell |k|_q^2\,ds\,d\mu_*<\infty .\tag{13}
\]
此外仅由 (11) 和底面资料，对每个 \(v,x\) 一致有
\[
 \int_0^\ell(\ell-s)|k|_q^2\,ds\le C .\tag{14}
\]
事实上到任意 \(S<\ell\)，用权 \(S-s\) 积分后左边等于 \(S H(0)-\log(\sqrt{\det q(S)}/\sqrt{\det q(0)})\)。后者一致有界，取单调极限。(13) 中对 \(v\) 再积分的必要性也随即成立，因为 \(\partial_U q=2k\)，\(dU=ds\)，而 \(q,q^{-1}\) 一致有界。

由 (11)，(4) 对 \(N_0\) 仍成立。Gauss 和法丛曲率给 \(|\rho|+|\sigma|\lesssim R+|k|\)，其中 \(R\) 为某个非负函数，\(\sup_{u,v}\|R\|_2<\infty\)，可取常数加 \(|K_q|+|\mathrm{curl}\,n|\)。尤其原坐标中不保证 \(\|\rho\|_2\) 逐 \(u\) 一致有界。出射 Codazzi 改写为
\[
 B=-\operatorname{div}h+d\operatorname{tr}h
       +\widehat h\cdot n-\tfrac12(\operatorname{tr}h)n .
\]
这里 \(d\log\Omega-\zeta=n\) 正好消去 \(e\)。从而 \(\sup_{u,v}\|B\|_{H^1}<\infty\)。用到二维 \(H^2\hookrightarrow L^\infty\cap W^{1,4}\)，包括对 \(q^{-1}\) 的同样界。这给 (6) 的 \(N_0\) 版以及 \(\|\partial_v b\|_2\lesssim1\)，推导同上。

### 3.2　先按生成元做估计，再对角变量积分

(7) 中实际的 \(\mathcal A\) 齐次项只有 \(-(\operatorname{tr} k)\mathcal A/2\)（用投影协变导数）。随 \(L\) 平行搬运屏幕标架，齐次传播因子为两个截面的面积密度比的平方根，故由 (11) 一致有界。于是逐线
\[
 \sup_{0\le s<\ell}|\mathcal A(s,v,x)|_q
 \le C\left(1+\int_0^\ell (R_1+|k|)\,ds\right),
 \qquad \|R_1(u,v)\|_2\lesssim N_0(u,v),
 \tag{15}
\]
其中 \(R_1\) 收进 \(\not\nabla B,(e,n)*B,hR\) 的模。对 \(R_1\) 用 Minkowski 及 (11)，对 \(k\) 用 \(\ell\le C\) 和 (13)，得到
\[
 \sup_v\left\|\,\sup_{s<\ell}|\mathcal A|_q\,\right\|_{L^2_x}<\infty .
 \tag{16}
\]
注意这一步不用 \(\int \|A\|_\infty\|k\|_2^2du\)。

只沿 \(D\) 微分 (8)。用 \([\partial_u,D]=(\partial_u b)\cdot d_x\)，\(DA=A\lambda\)，以及
\[
 |D\rho|\lesssim|\not\nabla B|+(|e|+|n|)|B|+
                     |h|\,|\rho|+|k|\,|\mathcal A|
\]
可得
\[
 |\partial_u(D\lambda)|
 \lesssim A\left(R_2+N_0|k|+|k|\,|\mathcal A|\right),
 \qquad \|R_2(u,v)\|_2\lesssim N_0(u,v)^2 .\tag{17}
\]
例如 \(D(e\cdot n)\) 由 (4)、(6)、\(\|Dq\|_2\lesssim1\) 控制，交换项用 \(|\partial_u b|\lesssim AN_0\) 和 \(\|d_x\lambda\|_2\lesssim N_0\)。这里不用 \(\partial_x\rho\)，若直接估 \(\partial_v\rho\) 就会丢掉这点。

对 (17) 积两次，先估 \(D\lambda\)，再估 \(\int_0^\ell|D\lambda|\,ds\)。\(R_2\) 项在 \(L^2_x\) 中由 (11) 控制，\(N_0|k|\) 项用 \(\int_0^\ell N_0^2 ds\le C\) 和 (13)。最后一项的双重积分逐点至多
\[
 \sup_{s<\ell}|\mathcal A|\int_0^\ell(\ell-s)|k|\,ds
 \le C\sup_{s<\ell}|\mathcal A| ,
\]
其中用了 (14)。再由 (16) 得
\[
 \sup_v\left\|\int_0^\ell|D\lambda|\,ds\right\|_{L^2_x}<\infty .\tag{18}
\]
由 \(\partial_v^2\log A=D\lambda-b\cdot d_x\lambda-
(\partial_v b)\cdot(e+n)-b\cdot\partial_v(e+n)\)，(18) 足以给
\[
 \sup_{u,v}\|\partial_v^2 U\|_2\lesssim1 .
\]
其余 \(P_i\) 的切向导数直接由 (4)、(11) 积分，仍得一致 \(L^2_x\) 界。

### 3.3　连续性与粘合

如 §1.2，\(U\to U_0\) 一致，\(P_i,b\) 连续到图上。对 \(q\) 先用
\[
 \|q(u',v)-q(u,v)\|_2^2
 \lesssim \sup_x (U_0-U(u,v,x))\,
            \int_{S^2}\int_0^\ell |k|^2ds\,d\mu_* ,
 \qquad u'>u.
\]
由 (13) 对 \(v\) 一致趋零，再用 \(H^2\) 一致界插值至 \(H^{3/2}\hookrightarrow C^0\)。这样即使 \(k\) 沿个别生成元没有一致平方积分，也取得所需的连续迹。\(\partial_Uq\) 的平方积分用 (13)，其余导数和粘合完全同 §1.2。这就证明了 N2。

## 4　紧填充使 (12) 自动成立

**定理 N3。** 在 (11) 下，若各截面有定向紧连通类空填充，\(D\) 为相对填充的未来外向零法向，且
\[
 \tau=\operatorname{tr}_q h\ge c>0,
 \tag{19}
\]
则 (12) 自动成立。可以放宽为全截面 \(\tau\ge0\)，在固定小角片上 \(\tau\ge c>0\)，这时结论取该角片的任意内片。(11) 的各个角范数在后一情形也只需控制稍大于目标的开片。仍须另有 §1 的不积聚条件才推及整个 \(M\)。

**证明。** 将 [R1-B §7 引理 B4a](R1-B.md) 作时间反演，使用未来内向 \(L'=-D\)、未来外向 \(U'=-L\)。有
\[
 \bar\theta'=-\tau,\qquad \theta'=-H,\qquad
 \zeta'_A=g(\nabla_A L,D)/2=n_A.
\]
最后等式亦由 \(L=\Omega^{-1}e_3,\ D=\Omega e_4,\ n=d_x\log\Omega-\zeta\) 得到。故任意支于正片的负分量旋量满足
\[
 \int -H|\phi|^2\,d\mu_q\le
 4\int_{\operatorname{supp}\phi}
 \tau^{-1}\left|(\mathcal D_q+\alpha(n)/2)\phi\right|^2\,d\mu_q .
 \tag{20}
\]
为核对有零集时的应用，B4a 的齐次边值问题及伴随问题都给体内平行、正片上的完整边值为零，故核和余核仍为零。非齐次问题只在 \(\phi\) 支集上完成平方，其余部分未配方项为非正。若 \(\tau\) 在其余角片为负，这一应用失效，不能仅凭测试函数有小支集绕开。

取正片内一固定截断乘 \(q\) 正交标架下常模长旋量。因角片可取单连通，正交标架可由固定标架及 \(q^{-1/2}\) 构造，旋联络只需 \(q\) 的一阶导数。故 (20) 右端由 (11)、(19) 一致控制。又 \(H_+(u,v,x)\le H_+(u_*,v,x)\) 由仿射 Raychaudhuri，故在任意较小角片 \(\int H_-d\mu_*\) 一致有界。N2 的论证在固定角片原样成立，并不依赖全角积分分部。若 (19) 遍处成立，有限覆盖即给 (12)。

若因填充不可定向须取定向二重覆盖，两个边界分量均同样满足非负条件时，在第二分量给齐次边值即可。若外向零线无焦点且未来仿射完整，Raychaudhuri 自身就使 \(\tau\ge0\)。这里不假定一般裸端都能观察到完整的出射无穷远。

### 4.1　无需指定均匀正角片的版本

**推论 N3′。** 假设全截面满足 (11)，各截面有上述填充，各层 \(\tau\ge0\)。若某一内段 \(v_1<v_2\) 满足
\[
 \liminf_{u\uparrow 0}\big[\operatorname{Area}(S_{u,v_2})
       -\operatorname{Area}(S_{u,v_1})\big]>0 ,
\]
则必能找到一个固定的末端开片满足 N3 的正下界。此处不预设 \(q,h\) 在图上有迹。

证明。令 \(w=d\mu_q/d\mu_*\)。沿 \(L\) 的混合聚焦方程给
\[
 \partial_u(w\tau)=Aw\big(-2K_q+2\operatorname{div}e+2|e|^2\big).
\]
由 (11) 和 (4)，不涉及 \(k\) 的那部分 §1.2 的论证已保证 \(U\to U_0\) 一致。记 \(\epsilon(u)=\sup_{v,x}(U_0-U(u,v,x))\)。对任意 \(u'>u\)，舍去非负项后按 \(A\,du\,d\mu_*\) 使用 Cauchy–Schwarz 得
\[
 \sup_v\int[(w\tau)(u,v,x)-(w\tau)(u',v,x)]_+\,d\mu_*
 \lesssim \epsilon(u)^{1/2}
 \sup_v\left(\int_u^0 a (1+\|e\|_{H^1}^2)\,du\right)^{1/2}\longrightarrow0.
\]
两层函数关于角变量有一致 Hölder 模，故上式也迫使正部的逐点上确界一致趋零。另一方面 \(\partial_v\operatorname{Area}(S_{u,v})=\int\tau d\mu_q\)，面积差假设使每个充分晚的固定 \(u\) 都有一个内点 \(w\tau\ge c_0>0\)，其中 \(c_0\) 与 \(u\) 无关。只取其中一层使后续可能的点值下降不足 \(c_0/4\)。由该层的光滑性先取开片 \(w\tau>c_0/2\)，以后全片仍有 \(w\tau>c_0/4\)，而 \(w\) 一致有界。证毕。

## 5　从缩放端向外传播，取消紧填充

为允许没有整体旋量前提的实际光锥，以下给出另一条充分条件。由混合聚焦和出射 Raychaudhuri，
\[
 D H+(\tau+\lambda)H=-2K_q+2\operatorname{div}n+2|n|^2,\qquad
 D\tau=\lambda\tau-|h|^2 .\tag{21}
\]
只需要它们在扇形 \(v_0(u)\le v\le v_2,\ u<0,\ v_0(u)\downarrow0\) 上成立，\(v_0\) 光滑严格递减。式 (11) 只要求在固定末带 \(v_1\le v\le v_2\)，不强加于缩放端。令
\[
 m(u,v)=-\int_{S^2}\tau H\,d\mu_q.
\]
由 \((\partial_v+\mathcal L_b)d\mu_q=\tau d\mu_q\) 得与 \(\lambda\) 无关的恒等式
\[
 \partial_v m=\int |h|^2 H\,d\mu_q+
   2\int\big(\tau K_q+d\tau\cdot n-\tau|n|^2\big)\,d\mu_q .\tag{22}
\]

**命题 N4。** 若缩放端有
\[
 \tau\ge c/v,\quad |h|\le C/v,\quad
 \int\left(|K_q|+|d\log\tau|^2\right)d\mu_q\le C,\quad
 \int H_+\,d\mu_q\le C v,\quad \sup_u m(u,v_0(u))<\infty ,
 \tag{23}
\]
则 (12) 在任一固定末带成立。若 \(H\le0\)，可去掉对 \(H_+\) 的条件；若每截面 \(\tau\) 为常数，可用 Gauss–Bonnet 去掉 (23) 中的角积分条件。一般情况下，由 \(\operatorname{Area}\le Cv^2\) 及斜边 \(v=v_0(u)\) 上的 \(H_+\le C/v\) 即可推出 (23) 的 \(H_+\) 条件，因为 \(H\) 沿固定 \(v,x\) 向未来非增。固定末带缩小后斜边覆盖所用 \(v\) 区间即可。

证明。用 \(|h|^2\ge \tau^2/2\) 和
\(d\tau\cdot n-\tau|n|^2\le |d\tau|^2/(4\tau)\) 得
\[
 \partial_v m\le-\frac{c}{2v}m+\frac{C'}{v}.
\]
乘 \(v^{c/2}\) 积分得 \(m\le C''\)，进而 \(\int H_-\,d\mu_q\lesssim v\)。在固定末带用 (11) 比较密度即得 (12)。特别此处不要求从斜边到末带有任何 lapse 相对变化或总蓝移先验界。

### 5.1　允许局部变号的另一套充分条件

若只有
\[
 \lambda\ge -a_0/v,\quad 0\le a_0<1,\quad
 \int(\lambda+a_0/v)H_+\,d\mu_q\le C,\qquad
 -\int_{S_{u,v_0(u)}} H\,d\mu_q\le Cv_0(u),
 \tag{24}
\]
则同样得到 (12)。事实上 \(P=-\int H\,d\mu_q\) 满足
\[
 \partial_vP=8\pi-2\int |n|^2d\mu_q+\int\lambda H\,d\mu_q
 \le C'+a_0 P/v.
\]
故 \(P\le C''v\)。在固定末带的 \(H_+\) 由底面控制，再比较密度即可。这种版本完全不要出射膨胀的符号，但 \(a_0=1\) 时这一比较会只给出 \(v\log(v/v_0)\) 的损失。

## 6　改从仿射类光横截族出发，免设 lapse 控制

这是一套与 N2 互补的假设。要求仿射截面上的角向正则性，允许第二条零方向不为测地、没有第二个光学函数。因改切会将 \(k\) 带入 \(q\) 的角导数，不能从 N2 的原始角导数直接宣称本节更强。

在固定柱 \(0\le s<S<\infty,\ v\in J,\ x\in S^2\) 上有光滑真空度量
\[
 g=-4ds\,dv+4f\,dv^2+q_{AB}(dx^A-b^A dv)(dx^B-b^B dv).
 \tag{25}
\]
取 \(L=\partial_s,\ D=\partial_v+b+f\partial_s\) 都向未来。\(L\) 是仿射零测地场。\(k,h\) 仍为相应零第二基本形式，\(H=\operatorname{tr}k,\ \tau=\operatorname{tr}h,\ 2n=(\nabla_D L)^\top\)。以下的 \(C^i_x\) 只涉及固定 \(s,v\) 时的角导数。

**定理 N5。** 设
\[
 \sup_{s,v}\big(\|q\|_{C^3_x}+\|q^{-1}\|_\infty+
                 \|h\|_{C^2_x}+\|n\|_{C^2_x}\big)<\infty .
 \tag{26}
\]
则以下各项成立。

1. \(f,b\) 连续到 \(s=S\)，其一阶偏导在每个内段上平方可积。明确地有
\[
 |f|+|d_xf|+|b|+|d_x b|+|\partial_sb|\lesssim1,\qquad
 |\partial_s f|+|\partial_v f|+|\partial_v b|
 \lesssim 1+\sqrt{\log(S/(S-s))}.
 \tag{27}
\]
2. 加上 (12)（改 \(u\) 为 \(s\)），则整个 (25) 在 \(s=S\) 有连续非退化且联络局部平方可积的延拓。若各截面有定向紧填充、\(D\) 外向且 \(\tau\ge0\)，在一片有固定正下界，则不需 (12)，结论在该片上成立。粘合至整体 \(M\) 的条件与 N1 相同。
3. 若 \(f(S,v,x)=0\)，填充与全截面 \(\tau\ge0\) 如第 2 项，则仅需某内段两端截面面积差的下极限为正，便能保证至少存在一个这样的开片。

这些命题不假设 \(\partial_s h,\partial_s n,\partial_v n,\partial_v h\) 有任何控制。关键是 \(D\) 的角加速度会在 Bianchi 中带入坏方向的曲率，必须按符号积分。

### 6.1　基本微分式

置 \(\lambda=f_s,\ \xi=(\nabla_DD)^\top\)。由 Koszul 公式或直接用 \([L,\partial_A]=0,\ g(L,D)=-2\) 得
\[
 \begin{gathered}
 \nabla_L D=-2n^\sharp,\quad
 \nabla_D L=-\lambda L+2n^\sharp,\quad
 \nabla_DD=\lambda D+\xi,\quad \xi=-2(d_x f)^\sharp,\quad
 [L,D]=\lambda L-4n^\sharp,\\
 b_s=-4n^\sharp,\qquad q_s=2k,\qquad
 \partial_v q=2h-\mathcal L_bq-2fk.
 \tag{28}
 \end{gathered}
\]
在固定角向量 \(X_A=\partial_A\) 上，\(\nabla_A L=k_A{}^B X_B-n_A L,\ \nabla_A D=h_A{}^B X_B+n_A D\)。Gauss、法丛曲率、Codazzi 仍给
\[
 |\rho|+|\sigma|\lesssim1+|k|,\qquad |B|+|\not\nabla B|\lesssim1.
\]
其中 \(B\) 指 \(D\) 侧的 \(\beta\)，\(\mathcal A\) 指 \(D\) 侧的 \(\alpha\)，均不再加权。以下计算只需 \(\rho,\sigma\) 的大小和它们是 \(K_q,\operatorname{curl}n\) 加 \(h k\) 线性组合这一事实。

由 \(\nabla_LD,\nabla_D L,\nabla_DD\) 的交换，和 \(L\) 方向的混合聚焦式，
\[
 \partial_s\lambda=-2\rho-6|n|^2,\qquad
 \partial_s\tau+H\tau=-2K_q-2\operatorname{div}n+2|n|^2,\qquad
 |\partial_s h|\lesssim1+|k| .
 \tag{29}
\]
第一式也可直接按 (8) 的曲率号核对。\(R(L,D)D\) 与 \(L\) 配对时 \(\nabla_L\xi\) 没有贡献。末式用 \(R(L,X_A)D\) 角向对称部分，该曲率只含 \(\rho\)，其余项来自 \(\not\nabla n,n^2,kh\)。所以它不含 \(\partial_s n\)。

### 6.2　第一次积分和角导

由 (26) 及聚焦，(14) 取 \(\ell=S\) 成立。记 \(p(s)=1+\sqrt{\log(S/(S-s))}\)，则逐线
\[
 \int_0^s |k|\,dt\lesssim p(s),\qquad
 \int_0^S (S-s)|k|^2 ds\lesssim1 .
 \tag{30}
\]
因 \(p\) 的任意有限次幂均可积，(28)、(29) 已给 \(b\) 至二阶角导有界，\(|\lambda|\lesssim p,\ |f|\lesssim1\)。还有
\[
 |d_x\lambda|\lesssim p,\qquad |d_x f|\lesssim1 .
 \tag{31}
\]
证明时不可直接假设有 \(d_x k\) 的界。写 \(\rho=-K_q+C(q,h):\partial_s q\)。对任意一阶角导 \(\partial_i\)，有
\[
 \partial_i(C:\partial_s q)
 =\partial_s(C:\partial_i q)
   +(\partial_i C):\partial_s q-(\partial_s C):\partial_i q.
\]
由 (26)、(29)，后两项至多 \(C'(1+|k|)\)，全导数项的原函数一致有界。又 \(\partial_i K_q\) 一致有界，故由 (29) 积分得 (31)。

对 \(R(L,D)D\) 作角投影，(28) 给
\[
 (R(L,D)D)^\top=\not\nabla_L\xi+2\not\nabla_D n^\sharp+4h^\sharp(n^\sharp)
\]
（此式取交换为 \(\nabla_L\nabla_D-\nabla_D\nabla_L-\nabla_{[L,D]}\)）。左边是 \(B\) 型。由 (31) 和 \(\xi=-2(d_xf)^\sharp\)，得
\[
 |D(n^A)|\lesssim p+|k|. \tag{32}
\]
投影导数换分量导数只需 \(h,\partial_x b\)。用
\(\partial_v(n^A)=D(n^A)-b\cdot d_x n^A-f\partial_s(n^A)\)
微分 \(b_s=-4n^\sharp\) 后积分；末项按 \(s\) 分部，只留下 \(fn^A\) 端值及 \(\lambda n^A\) 的积分。故 \(|\partial_v b|\lesssim p\)。

### 6.3　第二次积分和非测地误差

由于推导 (7) 只用到 \(\nabla_L,\nabla_A\) 的标架系数，且 \(\nabla_D\) 最高阶项由 Weyl 无迹性消失，这里不需要 \(\nabla_DD\)；见亦 [R1-B 式 (13)](R1-B.md)。由面积比有界、(26)、(30) 如 (15) 得
\[
 |\mathcal A(s,v,x)|\lesssim p(s).
\]
在 \(D\rho\) 式中应保留 \(D\) 的非测地误差。为明确其类型，在 \(\nabla^\mu R_{\mu D L D}=0\) 展开，沿 \(L\) 微分的项含两个反对称位置的 \(D\) 而消失，沿 \(D\) 的项产生 \(D\rho\)；将其中一个被微分的 \(D\) 替为 \(\xi\)，仅产生 \(R(L,X_A,L,D)\) 型。将 \(D\) 换作 \(\lambda D\) 的项与 \(L\mapsto-\lambda L\) 的项抵消。角向项为 \(\not\nabla B\) 和标架乘曲率，\(k\) 至多乘 \(\mathcal A\)，其余可由 \(B,\rho,\sigma\) 控制。因此
\[
 D\rho=E+C^A R(L,X_A,L,D),\qquad
 |E|\lesssim p(1+|k|),\qquad C^A=c_1\xi^A ,
 \tag{33}
\]
其中 \(c_1\) 为固定符号及归一化决定的常数。这里角向展开还可能有 \(h\) 乘零权曲率，已收入 \(E\)。直接由 \([L,X_A]=0,\nabla_LL=0\) 及 (28)，
\[
 g(R(L,X_A)L,D)=2(\partial_s n_A+k_A{}^B n_B).
\]
故 (33) 的额外项可写成 \(\partial_s Z+O(p+|k|)\)，其中 \(Z\) 是 \(\xi^A n_A\) 的常数倍，\(|Z|\lesssim1\)。分部余项由 (31) 及 \(q_s=2k\) 控制。这一步保留符号，不能估 \(\int|\partial_s n|\,ds\)。

由 (29)、(32)、(33) 及 \([L,D]\) 可知
\[
 \partial_s(D\lambda)=\partial_s Z_1+E_1,\qquad
 |Z_1|\lesssim1,\qquad |E_1|\lesssim p(1+|k|).
\]
于是
\[
 \int_0^S |D\lambda|\,ds
 \lesssim1+\int_0^S(S-s)p(s)(1+|k|)\,ds\lesssim1
\]
由 (30)。最后积分 \(\partial_v\lambda=D\lambda-b\cdot d_x\lambda-f\partial_s\lambda\)，其中 \(\int f\partial_s\lambda=[f\lambda]-\int\lambda^2\)，即得 \(|\partial_v f|\lesssim p(s)\)。这完成 (27)。底面资料均在固定紧内段上光滑。

### 6.4　迹和出口

由 \(|f_s|\lesssim p,\ |b_s|\lesssim1\) 得连续迹。若有 (12)，则 (13) 和 N2 §3.3 给 \(q\) 连续迹，且 \(q_s=2k,\ \partial_v q=2h-\mathcal L_bq-2fk\) 均平方可积。行列式仍为 \(-4\det q\)，偶反射系数即可。有紧填充时由 (20) 复用 N3，因 (28) 给相同的法丛联络 \(n\)。

最后假设 \(f(S)=0\)。由 (29)，\(w\tau\) 对 \(s\) 的导数一致有界，故有连续极限。又
\[
 \partial_v\operatorname{Area}(S_{s,v})
       =\int(\tau-fH)\,d\mu_q.
\]
由 \(H_+\) 一致有界且 \(\int H ds=\log(w/w(0))\)，逐线 \(\int_0^S |H|ds\) 一致有界。由 (27)，\(|f(s)|\lesssim(S-s)p(s)\)，而 \(\int^S ds/((S-s)p(s))=\infty\)。故可取 \(s_j\uparrow S\) 使指定 \(v\) 内段上 \(\iint |fH|\,d\mu_q\,dv\to0\)。两端面积差的正下限迫使 \(w\tau\) 的极限在某内点严格正，整片有正下界，应用第 2 项。证毕。

## 7　只控制仿射截面的内蕴度量

下面消去 (26) 中对 \(h,n\) 的全部先验界。代价是较多的 \(q\) 的角导数。为强调量词，下面的 \(C^{10}_x\) 在保持同一组仿射生成元标号的固定图上测量，不能逐 \(s\) 任意改变角坐标。本节不使用纵导数、曲率、lapse 或出射光学系数的大小假设。

**定理 N6。** 设在 (25) 的仿射柱上
\[
 \sup_{s,v}(\|q\|_{C^{10}_x}+\|q^{-1}\|_\infty)<\infty .\tag{34}
\]
则 \(f,b\) 在 \(s=S\) 有连续迹。若每个球面有定向紧填充，\(D\) 是未来外向零法向，且 \(\tau\ge0\)，以下任一条件均推出一块开片有连续非退化、联络局部平方可积的延拓。

* 在一列 \(s_j\uparrow S\) 上 \(\sup_{v,x}\tau(s_j,v,x)\) 的下极限为正。
* \(f(S)=0\)，且某一 \(v\) 内段两端截面的面积差下极限为正。

若不要求填充和符号而直接给出 (12)，则在整带有相同结论。粘合至 \(M\) 仍按 N1。只在本地有角导数界时，第一项可在同一角片内使用，但旋量的符号假设仍需全截面。

### 7.1　用剪切路径长度作参数

固定 \(v\)。由 (34)，(14)、(30) 与
\[
 z(s)=s+\int_0^s\|k(t,v)\|_{L^2_x}\,dt\le C p(s) \tag{35}
\]
均成立。(35) 是先在 (14) 中作角积分，再对 \(s\) 用 Cauchy–Schwarz。以 \(z\) 为参时 \(q\) 为 \(L^2_x\) 值的一致 Lipschitz 函数。插值给
\[
 \|q(z_1)-q(z_2)\|_{C^4_x}\le C|z_1-z_2|^\alpha,\qquad
 \alpha=6/11>1/2. \tag{36}
\]
例如用尺度 \(\delta\) 的高阶近似恒等核，右端先取 \(C(\delta^{-5}\|q(z_1)-q(z_2)\|_2+\delta^6)\) 再优化。局部角片可用固定有界光滑域的延拓算子，或在稍大的球内估计。此处 \(v\) 只是参数，常数对全内段一致。

仿射零约束（[R1-B §8 的一般式](R1-B.md)，取 \(\zeta=-n,\ \kappa=0\)）给
\[
 \partial_s(wn)=w(\operatorname{div} k-d_x H),\qquad
 w=d\mu_q/d\mu_* .\tag{37}
\]
由 \(2k=\partial_s q\) 可将右端写为 \(\mathcal F(q)[\partial_s q]\)，其中 \(\mathcal F\) 对 \(q\) 为从有界一致正定的 \(C^4\) 子集到 \(\mathcal L(C^4,C^3)\) 的 Lipschitz 映射。换到 \(z\) 后
\[
 wn(z_2)-wn(z_1)=\int_{z_1}^{z_2}\mathcal F(q)\,dq .
\]
在每个长度不超过 1 的 \(z\) 区间上，此积分在 \(C^3\) 中一致有界。确实，左端点 Riemann 和作二进细分时相邻两级的差至多 \(C2^{j(1-2\alpha)}|z_2-z_1|^{2\alpha}\)。在任意 \(s<S\) 的截断上均为普通光滑积分，无须先引入极限粗路径。分段相加后得
\[
 \|n(s,v)\|_{C^3_x}\lesssim p(s). \tag{38}
\]
另外有一条**逐点**估计，后续不能只用 (38) 替代。把 (37) 写成
\[
 \partial_s(wn)=C_1(q,x):\partial_s\partial_x q+
                    C_2(q,\partial_xq,x):\partial_sq .
\]
首项按 \(s\) 分部，因 \(C_1\) 不含 \(\partial_x q\)，得到
\[
 |n(s,v,x)|\le C\left(1+\int_0^s|k(t,v,x)|\,dt\right). \tag{39}
\]

### 7.2　找到真正的正片

由 (29)、(38)，
\[
 |\partial_s(w\tau)|\lesssim p^2
\]
一致可积，故 \(w\tau\) 具有连续迹，\(|\tau|\lesssim1\)。用混合光学方程的无迹部分，
\[
 \not\nabla_L\widehat h+\tfrac12 H\widehat h
   =-\tfrac12\tau\widehat k+
               2(-\not\nabla_{(\cdot} n_{\cdot)}+n\otimes n)^{TF}.
\]
面积密度比有界，(30)、(38) 给 \(|h|\lesssim p\)。于是 (29) 给
\[
 |\lambda|\lesssim1+\int_0^s(p^2+p|k|)\,dt\lesssim p(s)^2 .
\]
这里 \(\int_0^s p|k|\,dt\le C(\int_0^s p(t)^2/(S-t)\,dt)^{1/2}\lesssim p(s)^2\)。(28) 因此给 \(f,b\) 连续迹。

若有第一项，\(w\tau\) 的连续迹在某内点为正，且在一片固定开集内有正下界。即使极大点趋向 \(J\) 的端点，也可由连续性取到内点。若有第二项，\(|f|\lesssim(S-s)p(s)^2\)。注意
\[
 \int^S \frac{ds}{(S-s)p(s)^2}=\infty
\]
仍在临界对数内。和 §6.4 相同，利用 \(\int_0^S |H| ds\lesssim1\) 可取截面序列使 \(\iint|fH|\,d\mu_q\,dv\to0\)，于是面积差迫使 \(w\tau\) 的迹在一片上严格为正。至此还没有使用未加权的 \(|k|^2\) 积分。

### 7.3　同一角截断吸收法丛项

在已找到的正片中取固定角截断 \(\psi\)，支集紧含于正片内，在较小片恒为 1。缩小 \(J\) 为固定内段。将 (20) 用于模长 \(\psi\) 的旋量，右边的角联络项只用 (34)，其余只需 \(n\) 的加权 \(L^2\)。记
\[
 F_\psi(s,v)=\int\psi(x)^2\int_0^s |k(t,v,x)|^2dt\,d\mu_* .
\]
由 \(H_s=-|k|^2\)、\(H_+\) 一致有界和密度双侧界有
\[
 F_\psi(s,v)\le C_\psi+C_0\int\psi^2|n(s,v,x)|^2d\mu_* .
\]
对任意固定的晚截面 \(s_0<S\)，由 (39) 及 Cauchy–Schwarz，
\[
 F_\psi(s,v)\le C_{\psi,s_0}+C_1(S-s_0)F_\psi(s,v),\qquad s_0\le s<S.
\]
\(C_1\) 与 \(s_0\) 无关。固定 \(s_0\) 使第二项吸收，即得正片内部的 (13)。截断导数项只进入 \(C_\psi\)，法丛项始终用同一个 \(\psi^2\)，没有在更大未知角片上重新要求能量有限。

### 7.4　回到 N5

在正片内部取固定光滑角域。由 (13)，以该角域代替球面定义 (35)，现有 \(\sup_v z(S)<\infty\)。在此域上重复 (36)–(38)，得到 \(\|n\|_{C^3_x}\) 一致有界。接着将 \(L\) 方向的混合光学方程在角坐标中展开，有
\[
 dh=\mathcal G(q,h)[dq]+P\,ds,\qquad
 \sup_{s,v}\|P\|_{C^2_x}<\infty .\tag{40}
\]
这里 \(d\) 表示沿参数的微分。\(\mathcal G\) 对 \(h\) 线性，系数是 \(q,q^{-1}\) 的代数函数，因而对 \(q\) 在有界一致正定集合上有一致 Lipschitz 界。含 \(k\) 的项只来自 \(Hh,\tau k\) 和标架变分，故均可这样写。\(P\) 只需 \(K_q,\not\nabla n,n^2\) 及 \(q\) 的代数运算。等价地可逐一合并 (29) 的迹式、§7.2 的无迹式与 \(dq=2k\,ds\) 得到 (40)。

为核对 (40) 给的一致界，在长度 \(\delta\le1\) 的 \(z\) 区间 \(I\) 上令 \(M=\sup_I\|h\|_{C^2_x},\ B=[h]_{C^\alpha_z C^2_x(I)}\)。由 (36) 及前述二进和估计，
\[
 B\le C\big(M+\delta^\alpha(M+B)+\delta^{1-\alpha}\big),\qquad
 M\le \|h(\min I)\|_{C^2_x}+\delta^\alpha B .
\]
先在任意真截断上使用，取固定小 \(\delta\) 吸收 \(B\) 项，有限次迭代即得 \(\sup\|h\|_{C^2_x}<\infty\)。所以 (26) 在该局部柱上已获证明。N5 的局部推导和已经得到的 (13) 给出所需的延拓。若开头就给 (12)，可从 (13) 直接在全球作本小节。证毕。

## 8　两项加强

### 8.1　N6 只需五阶加任意正 Hölder 余量

(34) 中的 \(C^{10}_x\) 可换为 \(C^{5,\beta}_x,\ 0<\beta<1\)，因而 \(C^6_x\) 足够。令 \(m=5+\beta\)。对任意 \(0\le j\le4\)，(36) 的证明给
\[
 \|\partial_x^j q(z_1)-\partial_x^j q(z_2)\|_\infty
       \le C|z_1-z_2|^{\alpha_j},\qquad
 \alpha_j=\frac{m-j}{m+1}
\]
（长度至多 1）。此时 \(\alpha_4\) 不一定大于 \(1/2\)。不过将 (37) 逐分量求至多三次角导，按 (39) 前的表达式展开，每项都为
\[
 \int F_j(q,\partial_xq,\ldots,\partial_x^{4-j}q,x)
                         \,d(\partial_x^j q),\qquad 0\le j\le4.
\]
这里 \(F_j\) 为在有界一致正定取值域上光滑有界的系数。理由是每项的**总角导数数目**至多 4，超过零阶的导数都按 Leibniz 分配。固定 \(x\) 用二进和时，两个因子的 Hölder 指数之和至少
\[
 \alpha_j+\alpha_{4-j}=(2m-4)/(m+1)>1.
\]
因此仍得 (38)。在 (40) 的论证中只需 \(q\) 路径取值于 \(C^2_x\)，可用 \(\alpha_2>1/2\)，而 \(P\) 的空间界只需四阶 \(q\)。这即证明加强。临界 \(C^5_x\) 不能由这次求和直接取得。

### 8.2　出射笔束的正部估计，无需紧填充和整球符号

回到 §5 的双零规，令 \(v\) 沿 \(D\) 增加。只在一束没有交叉的出射零线内计算，假设所用段 \(\tau>0\)。沿 \(D\) 搬运标签，令
\[
 R^2=d\mu_q/d\mu_{\rm ref},\quad DR=\tfrac12\tau R,\qquad
 m_{\rm ray}=-\tau H,\qquad F=K_q-\operatorname{div}n-|n|^2 ,
\]
其中 \(d\mu_{\rm ref}\) 是在标签上的固定正密度，可按出发点或中心观测方向归一。由 (21) 有精确逐线公式
\[
 \boxed{\quad D(R^3m_{\rm ray})
        +\frac{|\widehat h|^2}{\tau}R^3m_{\rm ray}
        =4R^2 F\,DR .\quad} \tag{41}
\]
确实 \(Dm_{\rm ray}=-(\tau+|h|^2/\tau)m_{\rm ray}+2\tau F\)，且 \(|h|^2=\tau^2/2+|\widehat h|^2\)。因而对于每条射线上的目标截面都有
\[
 H_-\le
 \frac{(R_{\rm in}^3 m_{\rm ray,in})_+
              +4\int_{R_{\rm in}}^{R} r^2 F_+(r)\,dr}
      {\tau R^3}. \tag{42}
\]
可由正则中心出发，若该处 \(R\to0,\ \tau H=O(R^{-2})\)，则第一项为零。亦可从任意已有控制的斜截口起算。改变各线参考密度时分子分母按同一倍数缩放。

若 (11) 在真正目标片上成立，且 (42) 右端在该片关于原目标角标号的积分对 \(u,v\) 一致有界，就由 N2 局部版得到弱延拓。举例说，在统一归一化的各线 \(F_+\le C/R^2\)，目标片 \(\tau\) 和 \(R\) 有正下界，入口第一项一致受控，就足够。不要求途中 \(\tau\) 有统一正下界，不要求 \(H\) 有符号，亦不要求目标以外的其它射线都满足任何不等式。从整球积分改为逐线时须留意 \(d\mu_{\rm ref}\) 与目标角密度的换元，(42) 本身没有这项损失。

(41) 也解释了直接估蓝移不一定是有效切口。出射非仿射率可以与另一个因子中的同一项完全抵消。只有 \(R^2F_+\) 的真实输入、目标处的膨胀和截面大小进入 (42)。这些条件目前没有从全体光滑真空初值导出。

## 9　真 MGHD 中顶端自动类光

**命题 N7。** 设 (25) 的柱是光滑真空 MGHD 中的开嵌入柱，内段 \(s\uparrow S\) 无内积聚，且 (34) 或 §8.1 的五阶加 Hölder 版本成立。则
\[
 f(S,v,x)=0 \quad(v\in\operatorname{int}J).
\]
此命题不需要紧填充、膨胀符号、面积增长或延拓图。排除类空端使用本组 [R1-B 定理 B1](R1-B.md) 的局部穿越结论。若暂不引用该内部命题，下面直接得到类空分支的全部一阶量有界和 B1 的全部几何条件。因而在真实无积聚柱上，N6 第二项可去掉 \(f(S)=0\) 这条假设。

**证明。** 由 §7.1–7.2，\(f,b\) 的迹已存在且连续。若某点 \(f(S)<0\)，在其附近可取两个固定类时向量
\[
 \partial_v+b_* \pm c\partial_s,\qquad b_*=b(S,v_*,x_*),\quad c>0
\]
指向未来。这里 \(b_*\) 在固定角坐标中取常分量。由 (25) 及 \(q\) 一致有界，小 \(c\) 和小盒给严格类时余量。故一列 \(s_j\uparrow S,\ v=v_*,x=x_*\) 均夹在固定两内点的时序钻石内。具体取固定小 \(\delta>0\)，两端点为 \((S-c\delta,v_*\pm\delta,x_*\pm \delta b_*)\)。与中间第 \(j\) 点相连的两条直线的 \(s\) 斜率为 \(\pm c+o(1)\)。这与整体双曲性和无内积聚矛盾。

若某点 \(f(S)>0\)，取固定更小的晚盒使 \(f\ge c>0\)。此时 \(D\) 横切末端，\(Ds=f\)，按 \(s\) 回溯的 \((v,x)\) 速度由 \(b,f\) 的界一致控制。每个更小盒中的点都可沿 \(D\) 回溯到固定 \(s_0<S\)，中间不离原盒。未用 (12) 时已有
\[
 |h|+|n|+|\partial_x n|\lesssim p(s),\qquad
 |\lambda|\lesssim p(s)^2,\qquad
 p(s)=1+\sqrt{\log(S/(S-s))}.
\]
反向混合方程给
\[
 |\not\nabla_D k|\lesssim
       1+|\not\nabla n|+|n|^2+(|h|+|\lambda|)|k|
 \lesssim p(s)^2(1+|k|). \tag{43}
\]
直接展开时，\(\nabla_D L=-\lambda L+2n^\sharp\)，可微分 \(\nabla_A L=k_A{}^B X_B-n_A L\)。交换子 \([D,X_A]\) 的 \(L\) 分量乘 \(\nabla_L L=0\)，\(d_x\lambda\) 乘 \(L\) 的角投影也为零。曲率项为 \(R(D,X_A)L\) 的角分量，由 Gauss 与法丛式控制。这给 (43)，无须假设 \(D\) 测地。因 \(p^2\) 可积，Gronwall 使 \(k\) 在小盒内有界。

于是 (13) 局部成立，可用 §7.4 恢复 (26)。在 §6 的证明中以 \(\int |k|ds\lesssim1\) 代替 (30) 的对数界，得 (27) 右边可全换为常数。由 (28) 所有一阶度量分量均有界，度量与逆一致有界。且 \(g^{-1}(ds,ds)=-f\le-c\)，\(s\) 是一致时间函数，其类空切片法向 \(N\) 及 lapse 满足
\[
 b_0^{-1}\le \mathrm{lapse}\le b_0,\qquad
 (S-s)|\nabla N|_{g_N}\longrightarrow0.
\]

为应用 B1，须排除从截底绕回的全局曲线。取一条在小盒中央趋于 \(s=S\) 的类时短线 \(\gamma\)，例如取趋于该点的固定斜率线，速度落在一致类时锥内。它无未来端点。盒内按 \(s\) 计所有因果速度一致有限。底面 \(s=s_1\) 充分晚时，\(\gamma\) 的过去曲线在该高度前均留在中央小盘之内。反过来，从此盘稍厚的闭盘向未来的因果曲线也没有时间离开盒的空间侧壁，不能穿过底面返回，且由无积聚条件不能穿过顶面后在 \(M\) 继续。因此这块稍厚的紧类空盘对整个 \(M\) 无因果自联系。可按 [Bernal–Sánchez 的类空面延拓定理](https://arxiv.org/abs/gr-qc/0512095) 将其放入全局光滑类空 Cauchy 面。此面所截的 \(I^-(\gamma)\) 上方部分完全在所取盒中，逐个 \(s\le s_2<S\) 的截断闭包紧。以 \(t=s-S\) 应用 B1 即矛盾。证毕。

## 10　若所有末端面积差消失

**命题 N8。** 假设 (34) 或 §8.1 的弱化、\(f(S)=0,\ \tau\ge0\)。若对每个 \(v\) 内段，末端两截面的面积差都趋于零，则在任意较小内段
\[
 |h|\lesssim(S-s)p(s)^2,\qquad
 \lambda\text{ 连续到 }s=S,\qquad |f|\lesssim S-s .\tag{44}
\]
若只假定每个内段的面积差下极限不为正，结论亦成立，下文说明原因。这里无需假设有紧填充。

**末端膨胀的迹。** 先给出 \(f\) 的角导估计。在 §7.4 中暂不使用 (13)，只在 \(z\le Cp(s)\) 截断，\(\|n\|_{C^3_x}\lesssim p(s)\) 给 (40) 中的 \(P\) 在此段 \(C^2_x\) 范数至多 \(Cp(s)^2\)。固定长度小块的吸收系数只依赖 \(q\) 的统一界，迭代 \(O(p(s))\) 块后得
\[
 \|h(s,v)\|_{C^2_x}\lesssim e^{C p(s)}.
\]
按 (31) 前的分部公式，用 (29) 的未取界版本
\(|\partial_s h|\lesssim p^2+p|k|\)，得到
\(\|\partial_x\lambda\|_\infty\lesssim e^{Cp(s)}\)（可增大 \(C\)）。因上界可积，\(f\) 的角导连续到末端且其迹为零，所以
\[
 |\xi|=2|d_x f|_q\lesssim(S-s)e^{C' p(s)} .\tag{45}
\]
此处用 \(\int_s^S e^{Cp(t)}dt\lesssim(S-s)e^{Cp(s)}\)，由对数变量换元可见。

由 §7.2，\(w\tau\) 有连续非负迹。因 \(\int |H|ds\lesssim1\)，\(w(s,v,x)\) 逐点有极限，且一致有界，故任两个端截面面积各自都有极限。其差极限按 §7.2 的序列消去 \(fH\) 后正是 \(w\tau\) 的迹在该段上的积分。由下极限不正知此积分为零，每个内段均有此结论，故迹恒为零。

**全部出射光学量。** 从 \(|\partial_s(w\tau)|\lesssim p^2\) 得 \(|\tau|\lesssim (S-s)p^2\)。§7.2 的无迹混合式在沿 \(L\) 的平行屏幕标架中给
\[
 |\partial_s(\sqrt w\,\widehat h)|\lesssim
           p^2+(S-s)p^2|k|.
\]
右端从 \(s\) 至 \(S\) 的积分一致为 \(O((S-s)p(s)^2)\)，由 (30) 对第二项使用 Cauchy–Schwarz。故标量 \(\sqrt w\,|\widehat h|\) 有连续迹。

非测地出射 Raychaudhuri 在 (28) 的约定下为
\[
 D\tau=\lambda\tau-|h|^2+\operatorname{div}\xi-2n\cdot\xi .
\]
例如将 \([D,X_A]=-(\partial_A b)^B X_B-(\partial_A f)L\) 代入 \(D h_{AB}\)，两项 \(2(\partial_A f)n_B+2n_A(\partial_B f)\) 取迹即为 \(-2n\cdot\xi\)。乘面积密度后得
\[
 \partial_v(w\tau)+\operatorname{div}_{\mu_*}(b w\tau)+
 f\partial_s(w\tau)
 =w\left(\tau^2+\lambda\tau-|h|^2+\operatorname{div}\xi-2n\cdot\xi\right).
\]
在固定的 \((v,x)\) 内片以紧支光滑函数检验，角散度按其各自密度分部。由 (38)、(45) 及 \(|f|+|\tau|\lesssim(S-s)p^2\)，除了 \(w|h|^2\) 外所有项均趋零。故 \(\sqrt w\,|\widehat h|\) 的连续迹恒为零，其上述积分余量即给 (44) 的第一项。再由 \(|\partial_s\lambda|\lesssim p^2+(S-s)p^2 |k|\) 得其余两项。

**角度量的极限行为。** \(b_s=-4n^\sharp\) 及 (38) 给 \(b\) 有角向 \(C^2\) 收敛的极限 \(b_0\)。对任意 \(s_j\uparrow S\)，由
\[
 \int_0^S\|(fk)(s)\|^2_{L^2_{v,x}}\frac{ds}{S-s}<\infty
\]
在 \(S-s'_j\in[(S-s_j)/2,S-s_j]\) 可取 \(s'_j\) 使 \(\|(fk)(s'_j)\|_{L^2_{v,x}}\to0\)。又由 (14) 在同一时间区间上的尾积分，\(\|q(s_j)-q(s'_j)\|_{L^2_{v,x}}\to0\)。由 (28)，\(q(s'_j)\) 关于 \(v\) 的一阶导数在 \(L^2_{v,x}\) 中有界，角导亦有界。取紧子列后 \(q(s_j)\) 在 \(L^2_{v,x}\) 中收敛，每个极限 \(q_0\) 均满足
\[
 \partial_v q_0+\mathcal L_{b_0}q_0=0.
\]
因此所有末端极限都沿同一生成元流保持截面度量。没有断言极限在不同序列之间唯一，也没有从 (44) 得到 \(k\) 的未加权平方积分。

## 11　对真中心机制的合并结论

**推论 N9。** 假设一个光滑真空 MGHD 中有如下出射末带，允许只在 \(s\) 足够接近 \(S\) 时存在。\(0<v<v_*\)，每个紧内段有一个共同的仿射柱 (25)，不同内段在重叠处使用同一套 \(s,v,x\) 或一致的截面。各内段满足下列条件。

1. 趋向 \(s=S\) 的点列在 \(M\) 内无积聚。例如所有这些截面在同一条无端点中心线的越来越晚的点的因果未来。
2. 固定入射生成元标签，\(q\) 的角向 \(C^{5,\beta}\) 范数和逆的上确界一致有界。常数可依赖 \(v\) 内段，\(\beta>0\)。
3. 截面可紧填充如 N6，出射 \(\tau\ge0\)。
4. 往中心截面的末端面积可任意小，即
\[
 \liminf_{v\downarrow0}\limsup_{s\uparrow S}
                   \operatorname{Area}(S_{s,v})=0 .
\]

则此 MGHD 有原题门槛的真延拓。不要求奇点本身可穿越。证明为 N7 确定类光性，§10 的面积极限论证给每个截面都有末端面积。它在每个固定 \(v>0\) 为正，而在一列 \(v_j\downarrow0\) 趋零。因此必有一内段面积差严格为正，应用 N6 及 §8.1。若直接知道类光条件 \(f(S)=0\)，则不用 N7 或 B1。这里的中心面积条件是几何假设，单有一条中心线不能推出它。\(D\) 在仿射规未必测地，不能把另一套双零规的膨胀符号自动照搬。

### 11.1　可供下一轮利用的覆盖范围

* §1–2 的直接应用将 RSR 外部模型的出射侧推到所需的联络正则性。它没有解决其入射侧的非光滑初值问题。§3–5 与 §8.2 可在原双零规中检验其它光滑候选，尤其允许角向集中的入射曲率。
* §6–11 的第二条路线只问一组仿射截面的内蕴度量控制、外向膨胀和填充，不要求事先知道整个发展有延拓。其首要限制是固定仿射末柱的构造以及在同一标签上的角导数控制。用任意角依赖的终长改切，可能把未控的 \(k\) 混入角导，不能将此步当作普通换元。
* [R8-L §§2–5](R8-L.md) 的真实扰动要求光滑至零终端。§10 的极限无膨胀性质只在每个子列极限上成立，不能直接套用该泛型结论。还需能在不引入横向正则性的条件下控制扰动的终长和同样的角向几何。即使在光滑可穿越终端作了局部扰动，若其过去锥一直被保护，也不能由此得到原 \(X\) 的开集。

本轮没有证明在全阶加权光滑无对称真空初值空间 \(X\) 中有非贫乏数据产生这样的中心。没有改变初值拓扑或降低正则性。N7 的类空排除依赖内部稿 B1，N3、N6 及 N9 的旋量步骤依赖内部稿 B4a；未独立重审 B1 的全部局部化证明。N2 和 §8.2 的无填充版本不依赖这两项。本文不主张相关充分条件的独立优先权。

### 11.2　末段一个可直接检验的模

N9 所得正片上还有统一的近临界连续性模。取 \(m=5+\beta\)。由 (13)、(28) 和加强后的 (26)，\(\partial_s q\) 在固定 \(v\) 时的 \(L^2_{s,x}\) 一致有界，故
\[
 \sup_v\|q(s,v)-q(s',v)\|_{C_x^0}
 \lesssim |s-s'|^{m/(2m+2)} .
\]
这里使用 §8.1 的零阶插值。因 \(f(S)=0\)，(27) 给 \(|f|\lesssim(S-s)p(s)\)。将 \(\partial_v q=2h-\mathcal L_bq-2fk\) 在 \([s,s+(S-s)/2]\) 平均，(13) 给平均量关于 \(v\) 在 \(L^2_x\) 上一致 Lipschitz，且平均量到末端截面的 \(L^2_x\) 误差为 \(O(\sqrt{S-s})\)。因此末端 \(q_0\) 本身关于 \(v\) 在 \(L^2_x\) 上 Lipschitz，舍去 \(fk\) 的越来越小的平均误差后满足
\[
 \partial_v q_0+\mathcal L_{b_0}q_0=2h_0
\]
于分布意义。\(h_0\) 的存在由 (40) 在总长度有限的 \(z\) 参数上取得，\(b_0\) 的存在由 (28)。这与 N8 的零右端极限可对照。仍不需声称 \(k\) 在末端有逐点迹。


本席 R9 从 11:07:55 UTC 接续至 11:33:27 UTC，自然经过 25 分 32 秒。正常工具和读数间隔全计，无另扣的实际中断。停在 §11.2，候负责人下一次派单。
