# 孪生素数问题中的近平衡半素数上界

> [项目首页](../../README.md) · [研究总纲](../../RESEARCH.md)　依赖指定版本预印本。§5 的候选下界仅为目标，后续检验见[深筛与分裂](deep_split.md)。

2026 年 12 月 12 日 · [精确常数复算](../../checks/check_switch_band.py) · [前次路线评估](../archive/route_reassessment.md)

## 结论与证据范围

本笔记给出一条**依赖外部定理的解析推导**。关键输入是 Runbo Li 于 2026 年 12 月 5 日修订的[预印本 v2 定理 1.3，式（11）至（15）](https://arxiv.org/html/2611.29075v2#S1.SS3)。这里使用该定理的陈述，未独立验证其整篇证明。本笔记未经同行复核或 Lean 验收，不主张首创性。精确有理数程序核验的是指数余量与积分不等式。

令 $C_2=\prod_{\ell>2,\ \ell\ {\rm prime}}(1-1/(\ell-1)^2)$，$M(X)=2C_2X/\log^2 X$。以 $T_{a,b}(X)$ 表示满足

$$
X/2<rq\le X,\quad X^a\le r\le X^b,\quad r<q,\quad r,q,rq-2\ \text{均为素数}
$$

的有序数对数量。取 $2/5\le a<b\le1/2$。下面推出

$$
\limsup_{X\to\infty}\frac{T_{a,b}(X)}{M(X)/2}
\le\int_a^b \frac{2\,dt}{t(1-t)\Theta(t)},\qquad
\Theta(t)=\min\left\{\frac{1+3t}{4},\frac{32+68t}{107}\right\}.
\tag{1}
$$

| 较小因子指数 | 平台目标 | 固定水平 0.57 所得上界 | 式（1）所得上界 |
|---|---:|---:|---:|
| [0.47 至 0.49](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-blue-balanced-switch-upper) | 0.284 | 0.281190 | 0.265324 |
| [0.45 至 0.47](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-blue-balanced-switch-lower) | 0.284 | 0.282549 | 0.272338 |
| [0.45 至 0.49](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-balanced-switch-band-0568) | 0.568 | 0.563739 | 0.537662 |

各列都用 $M(X)/2$ 归一化，上界向上取整。下半带按闭区间估计，覆盖题面半开区间。此前的 $0.320556$ 对应上半带只用平方根水平的计算。平台[原研究笔记 §3.3–3.5](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/research/checkpoint/弱结果拆分1.md#L439-L507)已讨论过水平 $1-t$ 和整带系数 $0.606536$。这里的变化是直接对两素数乘积使用新的 Type-II 估计。

## 1. 先检验固定水平

在一个矩形内令 $n=r\sim N$，$m=q\sim M_1$，$NM_1\asymp X$。符号 $\sim$ 在变量范围内指 $(N,2N]$ 这类二进区间。令 $\alpha_n,\beta_m$ 为矩形两边的素数指示，允许在二进区间内再截取任意子区间。记

$$
\Delta(d)=\sum_{n,m}\alpha_n\beta_m
\left(\mathbf1_{nm\equiv2\bmod d}
-\frac{\mathbf1_{(nm,d)=1}}{\varphi(d)}\right).
$$

对 $d=uv$，其中 $u\sim Q,v\sim R$，Li v2 定理 1.3 给出任意除数有界的两组系数下、固定移位为 $+2$ 的估计

$$
\sum_{u\sim Q,\ v\sim R,\ (uv,2)=1}\lambda_u\nu_v\Delta(uv)
\ll_A X(\log X)^{-A}.
\tag{2}
$$

使用 $\vartheta=7/32$ 时要满足

$$
QX^\epsilon\le N\le X^{1/2+\epsilon/100},\qquad
N^{1/2}Q^{1/2}R^4\le X^{1-\epsilon},\qquad
N^{23/32}Q^{1/2}R^{107/32}\le X^{1-\epsilon}.
\tag{3}
$$

这里 $\alpha$ 的支撑全是大于 $X^{1/(\log\log X)^3}$ 的素数。定理式（12）的 Siegel–Walfisz 条件可逐端点取差。小模数用素数的 Siegel–Walfisz 定理，大模数用区间内同余类的平凡上界和 $\varphi(k)\gg\sqrt k$。附加互素条件只删去整除辅助整数的素数，数量至多为其约数个数。所有矩形系数均为 1 有界。这里没有使用该预印本的单素数分布定理，也没有把一般模数的绝对值放到求和内部。

固定水平 $D=X^{0.57}$，对两段共用分解上限

$$
Q_*=X^{0.449},\qquad R_*=X^{0.121}.
$$

凡 $Q\le Q_*, R\le R_*$ 均按最大值检验。$X^{0.45}\ll N\ll X^{0.49}$ 时，式（3）下限及后两条上限的指数余量依次为

$$
0.45-0.449=0.001,\qquad
1-(0.49+0.449)/2-4(0.121)=0.0465,
$$
$$
1-\frac{23(0.49)+16(0.449)+107(0.121)}{32}
=0.01871875.
$$

因此 $\epsilon=10^{-4}$ 足够小，常数倍的区间放宽不影响结论。**仅需这一组参数就能达到表中三个目标。**

## 2. 从可分解筛权到式（2）

取 $z=X^{1/4}$，$P(z)$ 为小于 $z$ 的奇素数之积。用 $g(\ell)=1/(\ell-1)$，故在 $d\mid P(z)$ 上 $g(d)=1/\varphi(d)$。被筛集合为每对 $(n,m)$ 对应的 $nm-2$，按数对计重。若要求集合元素相异，可对重复值加不同的 $P(z)$ 的倍数，所有筛除条件均不变。由于 $n,m>z$，这些模数上的真实除数余项就是 $\Delta(d)$。

使用 [Iwaniec 带可分解余项的一维线性筛，见 Lichtman 定理 2.10](https://arxiv.org/pdf/2109.02851#page=8)。取筛水平 $D=X^\theta$，$s=\log D/\log z=4\theta$。对固定小参数 $\eta>0$，上筛主项为

$$
|\mathcal B|\,V(z)\big(F(s)+O(\eta)\big),\qquad
V(z)=\prod_{2<\ell<z,\ \ell\ {\rm prime}}\left(1-\frac1{\ell-1}\right).
$$

$\mathcal B$ 是矩形中所有素数对。余项是有界个数（可依赖 $\eta$）的 $\sum_{d\mid P(z)}\lambda(d)\Delta(d)$ 之和。每个 $\lambda$ 在任意 $D=Q_*R_*$ 下可写为 $\lambda_1*\lambda_2$，两因子分别支撑于 $[1,Q_*]$、$[1,R_*]$，模至多 1。下面专门处理两个不能直接略去的限制。

**平方自由限制。** 在卷积中 $uv\mid P(z)$ 等价于 $u\mid P(z), v\mid P(z),(u,v)=1$。前两项单独乘到两侧系数上，第三项用 $\sum_{k\mid u,\ k\mid v}\mu(k)$。对 $k\le(\log X)^B$，两侧分别乘上 $k$ 整除指示，保持 $u,v$ 原尺度，在各个 $u,v>1$ 的二进块使用（2）。共有 $O((\log X)^{B+2})$ 个求和，预先增加（2）中的 $A$ 即可。

对更大的 $k$，不需要任何分布定理。因每个乘积至多有两种有序素数分解且 $uv\le D<X$，有 $|\Delta(uv)|\ll X/\varphi(uv)\ll X\log X/(uv)$。全部尾项至多

$$
\ll X(\log X)^3\sum_{k>(\log X)^B}\frac1{k^2}
\ll X(\log X)^{3-B}.
$$

因此可得到任意固定负对数幂节省。这个论证也避免了将平方自由乘积限制误当成两个单独的平方自由限制。

**模数因子 1。** 论文的二进块从 $(1,2]$ 开始。若 $u=1$ 或 $v=1$，剩下的模数不超过 $Y=\max(Q_*,R_*)$，在本文每种用法中，$Y\le X^{1/2-\sigma}$ 且 $Y<\min(n,m)$，其中 $\sigma>0$ 固定。于是

$$
\sum_{d\le Y,\ d\ {\rm odd}}|\Delta(d)|\ll_A X(\log X)^{-A}.
\tag{4}
$$

证明如下。按特征正交展开，消去主特征。因区间素数均大于 $Y$，诱导特征可直接换成本原特征。对导子 $f>1$ 汇总模数倍数，用 $\sum_{d\le Y,f\mid d}1/\varphi(d)\ll(\log X)^2/\varphi(f)$。导子 $f\le(\log X)^J$ 时由 Siegel–Walfisz 给任意对数节省。对其余 $f\sim F$，写 $A(\chi),B(\chi)$ 为两素数区间的特征和。Cauchy 和[乘法大筛](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)给出

$$
\sum_{f\sim F}\frac1{\varphi(f)}\sum_{\chi\bmod f}^{*}|A(\chi)B(\chi)|
\ll \frac{\sqrt{NM_1(N+F^2)(M_1+F^2)}}F
\ll X/F+\sqrt{X(N+M_1)}+F\sqrt X.
$$

后两项均有固定幂次节省，第一项取 $J$ 足够大，再支付导子汇总与二进块的对数损失。$d=1$ 的余项为零。这证明（4）。

## 3. 主项、矩形和可变水平

由 Mertens 乘积，$V(z)\sim 2e^{-\gamma}C_2/\log z$。本笔记使用的 $2\le s\le3$，故 $F(s)=2e^\gamma/s$。先固定 $\eta$ 再令 $X\to\infty$，最后令 $\eta\downarrow0$，矩形上筛的主项乘数为

$$
\frac{4C_2}{\theta\log X}.
$$

为精确覆盖双曲边界，将 $r$ 按固定公比 $1<\rho<2$ 分成 $(Y,\rho Y]$，最外侧箱子可向外取整。令 $q$ 落在 $(X/(2\rho Y),X/Y]$，必要时切成两个二进子区间。放宽 $r<q$ 只增加上界。总共 $O_\rho(\log X)$ 个矩形，故余项仍可忽略。写 $t=\log Y/\log X$。由素数定理，每个完整外包箱的素数对数量为

$$
(1+o(1))\frac{(\rho-1)(1-1/(2\rho))X}{t(1-t)\log^2 X}.
$$

求和转成积分时乘 $\log X/\log\rho$。因 $(\rho-1)(1-1/(2\rho))/\log\rho\to1/2$，固定水平时的最终系数为

$$
\frac{2}{\theta}\int_a^b\frac{dt}{t(1-t)}
=\frac{2}{\theta}\log\frac{b(1-a)}{a(1-b)}.
$$

要优化水平，写 $Q_*=X^{t-h}$、$R_*=X^{\theta-t+h}$。当 $h\downarrow0$ 时，（3）的后两式分别要求 $4\theta-3t\le1$ 与 $107\theta-68t\le32$。严格使用时取固定小 $h>0$，令 $\theta=\Theta(t)-2h$。则两个左侧指数分别至多为 $1-4.5h$ 和 $1-123h/32$，并有 $Q_*X^{h/2}\le N$。两模数因子上限都比 $N$ 小固定幂次，$N\ll\sqrt X$ 也满足（3）。

为免依赖筛定理对变参数的一致性，先将 $[a,b]$ 分成有限小段，每段使用该段 $\Theta$ 的最小值减 $2h$ 作为固定水平，矩形边界处的常数倍放宽由 $h$ 吸收。依次取大尺度极限、筛误差参数趋零、$\rho\downarrow1$、分段宽度趋零及 $h\downarrow0$，得到（1）。

## 4. 合回陈氏计数

再接受 [Li II 期刊版定理 1.3，式（5）至（7）](https://imar.ro/journals/Mathematical_Reports/Pdfs/2026/1_2/3.pdf#page=3) 给出的普通陈氏下界 $\pi_{1,2}(x)\ge1.2759M(x)$。该文的 $C_2$ 等于本笔记的 $2C_2$。

令 $A_\beta(x)$ 计数素数 $p\le x$，满足 $p+2=rq$，$q$ 为素数，$r$ 为 1 或素数且 $r\le q^\beta$。从普通陈氏计数中扣去 $r\le q$ 且 $r>q^\beta$ 的半素数即可，平方项总数 $O(\sqrt x)$。在 $X/2<rq\le X$ 时，坏项满足 $r>(X/2)^{\beta/(1+\beta)}$，可用（1）从 $\beta/(1+\beta)-\delta$ 起算，再让 $\delta\downarrow0$。

从 $x+2$ 起向下二分，先在 $X\ge\sqrt x$ 的窗口用一致的渐近上界，其余至多 $O(\sqrt x)$ 项。归一化因子 $M(X)/(2M(x))$ 对第 $j$ 个窗口趋于 $2^{-j-1}$，并在上述范围内被常数倍 $2^{-j}$ 支配，故总因子趋于 1。因此在表中参数下

$$
\liminf_{x\to\infty}\frac{A_\beta(x)}{M(x)}
\ge 1.2759-\int_{\beta/(1+\beta)}^{1/2}
\frac{2\,dt}{t(1-t)\Theta(t)}.
$$

| $\beta$ | 坏项系数上界 | 充分大时可保留的下界 |
|---:|---:|---:|
| 0.700 | 1.213207 | $0.062M(x)$ |
| 0.695 | 1.238892 | $0.036M(x)$ |
| 0.690 | 1.264824 | $0.011M(x)$ |
| 0.688 | 1.275266 | $0.0006M(x)$ |

程序以有理数分别累加递减被积函数的左右端点和，每项向外取整。运行 `python checks/check_switch_band.py` 可复算全部表格和严格阈值，程序不依赖第三方包。

## 5. 放回四格模型，检验完全分裂标记

取 $I=(X/2,X]$，筛点 $z_*=X^{0.45}$。在 $p+2\in I$、$p$ 为素数、$p+2$ 无不超过 $z_*$ 的素因子时，第二端只可能为素数、半素数或素数平方。令这批首端为素数的候选数为 $P_1(X)$，其真孪生数为 $T(X)$。平方项至多 $O(\sqrt X)$。式（1）在 $[0.45,0.50]$ 上直接给出

$$
T(X)\ge P_1(X)-(0.668050+o(1))\,M(X)/2.
$$

因此，若能在无界尺度独立证明 $P_1(X)\ge0.669M(X)/2$，即可保留正间隙。这里的 $0.669$ 是充分条件，**没有得到这个下界**。第 4 节的 $0.688$ 结果不能代入。若所有那些见证都为半素数，则较小因子都满足 $r\le(rq)^{86/211}\le X^{0.407583}$，恰好被当前筛点全部排除。普通陈氏候选下界与这个深筛后的边际具有不同支撑。

另取奇素数 $\ell\le(\log X)^B$，$B$ 固定。若只统计上述半素数中 $r,q$ 都模 $\ell$ 余 1 的情形，放宽为只要求 $q\equiv1\bmod\ell$ 就给出一个保守上界。此时保持短侧 $\alpha_r$ 不变，把长侧 $\beta_q$ 限于该进程。式（2）允许任意这样的长侧系数，式（4）的小导子消去仍来自短侧。由 Siegel–Walfisz，矩形中的长侧素数数量多出 $1/(\ell-1)$ 因子，任意负对数幂的余项可以支付这个损失。因此该分裂子集的上界为

$$
\frac{0.668050+o(1)}{\ell-1}\,M(X)/2.
$$

不能直接在短侧再乘相同指示并期待第二次节省。取式（12）中测试模数为 $\ell$ 和余类 1，这个受限的短侧序列不满足定理要求的 Siegel–Walfisz 条件。若要恢复第二个分裂因子，必须另证带短侧限制的分布估计，或使用本地审计 §18 的两线性式上筛并重新比较常数。

**边界。** 本推导只使用筛权加权后保留符号的误差和，未证明平台的全模数或额外模数逐项绝对值估计。式（2）使用固定移位 2，不能直接换成随尺度增长的哥德巴赫目标。以上计数均允许 $r>1$，未证明其中有任何一项必须取 $r=1$，因而也未给出本项目式（1.3）的正间隙。
