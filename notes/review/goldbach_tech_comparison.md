# Goldbach Research 与本项目的固定配对研究

> [项目首页](../../README.md) · [研究总纲](../../RESEARCH.md)　网站及 Lean 仓库的定点记录。涉及证明状态时请区分条件定理与未满足的假设。

2026 年 12 月 12 日核对。平台的[强哥德巴赫终点](https://www.goldbach.tech/?lemma=L-goldbach-binary-pointwise-positivity)和[孪生素数终点 TP-0054](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-endpoint)均显示未解决。本文按网站公开题面和[仓库快照](https://github.com/CGandGameEngineLearner/goldbach-proofs/tree/7cb2f2f20b188a10e9509d2fe6951dec0b65d221)核对关键定理与推导，没有在本机重新编译 Lean 依赖。第 4 节是本次对照得到的数学推导，尚未形式化。

## 1. 两个容易误读的条件定理

**孪生素数。** [RatiosConditionalEndpoint 文件开头](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/TwinPrimes/RatiosConditionalEndpoint.lean#L3-L29)已说明题面有误。令 $0<\omega\le 1/2$，取 $u=v=0$、$a=b=\omega/8$。利用题设的零点条件，比值积分的被积函数恒为 1，积分和第一主项均为 $Q$。第二主项含有在极点处取值的 $1/\zeta(1)^2$。按倒数的解析延拓应取零，题面直接对 Mathlib 在该点指定的有限非零值取倒数。于是多出一个非零项，按源码给出的下界，假设迫使

$$
\kappa Q^{1-3\omega/8}\le C Q^{1-\omega/2},\qquad\kappa>0.
$$

两边相除即 $\kappa Q^{\omega/8}\le C$，与 $Q$ 任意大矛盾。证明在这里结束，没有用到孪生对的存在性。

**哥德巴赫。** [RatiosConditionalPointwise 的最后两条定理](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/Goldbach/RatiosConditionalPointwise.lean#L803-L841)先证明该版本的比值假设推出 False，再由矛盾推出条件结论。这里用的是模 $2^{n+2}$ 的归一化主项与模 4 主项之差。零偏移处差为零，穿孔极限的模却可随模数任意大，与比值假设强制的一致界冲突。

两项核验的价值在于找到了形式化题面的问题。不能由此否定所有比值猜想。例如 [Lee 路线的 Lean 声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/TwinPrimes/LeeRatiosFixedShiftCorrelation.lean#L7-L28)已把逆 ζ 函数在 1 处单独定义为零，仍以一致比值估计 $H(\theta,\nu)$ 为前提。[Lee 原文](https://arxiv.org/abs/2610.32672)也明确写出了该条件。不能把这个前提从结论中删去。

## 2. 孪生素数的长除数界与式（1.3）

取 $W_X=(X,51X/50)$、$D=\lfloor X^{1/3}\rfloor$，用 $C_2$ 表示[本项目主报告](../core/twin_prime_research.md)的孪生素数常数。平台把下式右边按 $d\le D$ 和 $d>D$ 切成 $S_X$ 和 $L_X$。

$$
S_X+L_X=\frac1X\sum_{\substack{p\in W_X\\p\ {\rm prime}}}
\log p\sum_{d\mid p+2}-\mu(d)\log d
=\frac1X\sum_{\substack{p\in W_X\\p\ {\rm prime}}}\log p\,\Lambda(p+2).
$$

| 任务 | 核对结果 |
|---|---|
| [TP-0035](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/TwinPrimes/UnconditionalShort.lean#L10957) | 已证 $S_X\to 2C_2/50$。 |
| [TP-0038](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-long-margin) | 未证。要求存在固定 $\kappa>0$，在无界尺度上 $L_X>-2C_2/50+\kappa$。 |
| [TP-0039](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/TwinPrimes/DivisorBridge.lean#L3-L5) | 已证三个前提合起来足以推出无穷多对。前提包括 TP-0038。 |

把右边限于 $p+2$ 也为素数，记所得归一化和为 $T_W(X)$。高次素数幂只贡献 $O(X^{-1/2}\log^3 X)$。因此 **TP-0038 等价于 $\limsup_{X\to\infty} T_W(X)>0$**。这要求在无界窗口中保住固定比例的预测量级。仅知道存在无穷多对，不能直接得到这个下界。

还可把精度与本地归约对齐。把短段按 $p\equiv-2\bmod d$ 重排，只需奇数 $d$。由主报告 §3.1 的 Bombieri–Vinogradov 平均和 §3.2 的 $A_1$ 估计，对任意固定 $A>0$，

$$
S_X=-\frac1{50}\sum_{\substack{d\le D\\d\ {\rm odd}}}
  \frac{\mu(d)\log d}{\varphi(d)}+O_A((\log X)^{-A})
=\frac{2C_2}{50}+O_A((\log X)^{-A}).
$$

这里 $D=X^{1/3}+O(1)$ 在平均定理的范围内，额外的 $\log d$ 用多取一个对数幂吸收，开端点的取整误差亦在预算内。因而若把 TP-0038 的常数换成 $(\log X)^{-A}$，再用精度 $A+1$ 的短段估计，仍足够得到无穷多孪生对。这是本地式（1.3）在该窗的对应版本。

反过来，把 $(Y/2,Y]$ 用固定个数的这类窗口覆盖，例如每次将左端放大 $1.01$ 并向下取整，从 $\lfloor Y/2\rfloor-3$ 开始，直至覆盖所有可能的较小素数。由非负性，若本地式（1.3）成立，至少一窗取得同阶下界。窄窗也可装进以 $2X$ 为右端的二分区间，常数损失可通过略增对数指数吸收。**两边的对数级充分条件可以互转，但长除数和与本地 $\mathcal B_\tau$ 的系数和素数端不同。** 这些换算均未提供独立的正下界。

有限核对按全部平方自由除数枚举。$X=100000$ 时 $D=46$，短段约 $0.03485454$，长段约 $-0.01360743$，合计约 $0.02124711$，与 16 对真孪生的归一化对数权相符。$X=78$ 时窗内只有 $79$，而 $79+2=3^4$，正质量全来自高次幂。

## 3. 哥德巴赫的主弧截断与固定相位

令 $w(p)=\log p$，非素数权为零，$F_N(\alpha)=\sum_{k\le N}w(k)e(k\alpha)$，其中 $e(t)=\exp(2\pi i t)$。由正交性，

$$
R(N)=\sum_{p=0}^N w(p)w(N-p)
=\Re\int_0^1 F_N(\alpha)^2 e(-N\alpha)\,d\alpha.
$$

[形式目标](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/research/strong-goldbach.lean)证明 $R(N)>0$ 对所有偶数 $N\ge4$ 成立与强哥德巴赫等价。对分母 $q\le Q$、半宽 $Q/(qN)$ 的主弧，记积分实部为 $M_Q(N)$。需分清三件事。

1. 取 $Q=\lfloor\log_2(N+2)\rfloor^2$，[ArcMajorFloor](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/Goldbach/ArcMajorFloor.lean#L5553)给充分大偶数的 $M_Q(N)\ge cN$。
2. 同一截断下的[完整奇异级数渐近式](https://www.goldbach.tech/?lemma=L-goldbach-major-arc-asymptotic)已被平台标记为反驳通过。[更一般的主弧比较](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/Goldbach/RedTeamACirclePrimorialCutoffGap.lean#L2785)取 $N=\prod_{p\le y}p$、$Q_0=\lfloor\log_2(N+2)\rfloor^B$、$Q_1=\lfloor N^{1/14}\rfloor$。每个固定整数 $B\ge2$ 都有 $c_B>0$，当 $y$ 充分大时，$M_{Q_1}(N)-M_{Q_0}(N)\ge c_B N\mathfrak S(N)$。这只反驳特定截断的全主项近似，仍允许第一条正下界。
3. 若[次弧单侧估计](https://www.goldbach.tech/?lemma=L-goldbach-arc-minor-saving)对所有充分大偶数成立，取 $\varepsilon=c/2$ 即可推出 $R(N)\ge cN/2$。此输入仍缺，且要证明全体偶数还需覆盖阈值以下的范围。[B22 的逆元归约](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/Goldbach/Type2FixedTargetReciprocalError.lean#L2562)将特定双线性块写成 $V-W+O(N^{125/128})$，其中 $V-W$ 仍待控制。幂次节省只属于替换误差。

与[路线审计 §28–29](../core/parity_route_audit.md#28-固定配对的傅里叶检验)合看，今后的圆法检验应同时注明目标 $N$、主弧的实际截断和次弧积分的符号。仅控制其他偶数或单点指数和无法补上这一步。

### 首页公布的 Corrádi–Kátai 结果在何处起作用

[平台首页 12 月 8 日的公告](https://www.goldbach.tech/?lang=zh#stage-news-title)报告了全整数上的 $\sum_{1\le n<N}\lambda(n)\lambda(N-n)=o(N)$，并注明所用的 Dirichlet GRH 形式化仍在数学复核中。即使完整接受该结果，它控制的是所有整数的符号相关。素数和三个素因子的乘积都取 $\lambda=-1$。对固定 $N$，仅取第一端为素数的全部项，其绝对值总和至多 $\pi(N)=o(N)$。因此即使这些项完全同号，也不会单独违反这个误差尺度。下一节直接检查保留首端素性后更有针对性的估计。

## 4. 新检验：同一个素数子集能否通过两组阻尼测试

### 题面与结论

从平台的[差二阻尼定理](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/TwinPrimes/LiouvilleShiftTwoMoments.lean#L34214)和[反射阻尼定理](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/lean/Conjectures/Goldbach/LiouvilleReflectedMoments.lean#L35331)读取如下两条输入。两份实现均调用项目中的 New.grh。这里把两条估计作为前提，不对该依赖作新的判断。

在 $(l,u]\subseteq(0,X]$ 中对素数 $p$ 求和，要求 $p\equiv r\bmod q$，$d^2\mid v$，其中 $1\le q,d\le\log(X+2)$。差二取 $v=p+2$，反射取 $v=X-p$ 并要求 $p<X$、$X$ 为偶数。设 $m=v/d^2$，测试函数任选

$$
(-t)^{\Omega(m)},\qquad \mu(m)t^{\Omega(m)},\qquad 0\le t\le1.
$$

记 $H_T(X)=\pi(X)/\log\log(X+16)$，$H_G(X)=\#\{p<X\}/\log\log(X+16)$。差二题面给一致 $o(H_T)$，反射题面给所有充分大偶数的一致绝对值上界 $H_G$，后者的常数为 1。

**条件命题。** 假设上述两条估计对全部素数成立，则存在一个与 $X$ 无关的集合 $A\subset\mathbb P$，满足

* $\#(A\cap[1,X])\sim\pi(X)$。
* 对每个 $p\in A$，$p+2$ 为合数。另有无界偶数列 $N_j$，对每个 $p\in A$ 且 $p<N_j$，$N_j-p$ 都不是素数。
* 在两组求和中仅将首端 $p$ 限于 $A$，其余算术函数和参数不动，仍分别满足原来的 $o(H_T)$ 和 $\le H_G$，包括反射估计中的常数 1。

### 第一步，删掉配对

令 $N_1=64$。选 $N_{j+1}=2^m>N_j^2$，要求对每个奇素数 $p\le N_j$，

$$
m\equiv6\pmod{\varphi(|64-p|)}.
$$

取 $m$ 为 6 加上各模数最小公倍数的充分大倍数即可。因 $63,65$ 都是合数，$|64-p|$ 是大于 1 的奇数。欧拉定理给 $2^m\equiv64\equiv p\bmod |64-p|$，且 $2^m-p>|64-p|$。对 $p=2$ 则用偶性。因此第 $j+1$ 个目标没有任何 $p\le N_j$ 的素数表示。取 64 这个起点正是为了避开模数 1。有限核对中，第一轮 17 个奇素数的模数最小公倍数为 $137348640$。

删去所有使 $p+2$ 为素数的 $p$，并对每个 $N_j$ 删去所有使 $N_j-p$ 为素数的 $p$，记删去的集合为 $D$。有

$$
\#(D\cap[1,x])\ll x/(\log x)^2.
$$

理由如下。对于固定的 $N_j$ 和任意 $x\ge 3$，在 $n\le x$ 上筛 $n$ 和 $N_j-n$，每个奇素数 $\ell$ 都恰好禁去两个不同余类 $0,N_j\bmod\ell$，因 $N_j$ 是二的幂。对 $n,n+2$ 同理。用[二维上界筛](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，筛至 $z=x^\delta$，其中 $\delta>0$ 为充分小的固定常数。平方自由奇模数 $d$ 的计数误差为 $O(2^{\omega(d)})$，取水平 $x^{1/2}$ 时总余项 $O(x^{1/2}\log x)$，主项上界 $\ll x\prod_{2<\ell\le z}(1-2/\ell)\ll x/\log^2 x$。这里乘积取遍素数，任一端为不超过 $z$ 的小素数只需另加 $O(z)$。常数不依赖 $N_j$。若 $N_{k-1}<x\le N_k$，从 $N_{k+1}$ 开始没有新删点，当前目标用 $x$ 的界，之前目标用各自 $N_i$ 的界。因 $N_{i+1}>N_i^2$，总和仍同阶。

### 第二步，保留反射估计的精确常数

直接删点只保证反射上界为 $(1+o(1))H_G$。为留出余量，取非降函数

$$
b(x)=1-\frac{1}{\sqrt{\log(x+3)}}.
$$

先给每个素数权 $b(p)$。原估计适用于任意子区间，把非降权写成非负的尾区间指示函数组合，系数和至多 $b(X)$。因此反射测试的绝对值至多 $b(X)H_G(X)$。再去掉 $D$ 的权，每项模至多 1，一致扰动为 $O(X/\log^2 X)$。由素数定理，

$$
\frac{X}{\log^2 X}=o\big((1-b(X))H_G(X)\big).
$$

差二测试也保持 $o(H_T)$。这一步只用绝对有界和区间一致性。

最后对每个 $p\notin D$ 独立以概率 $b(p)$ 保留，得到同一个随机子集 $A$。对固定整数 $X$，给 $t$ 取间距 $X^{-3}$ 的网格。端点、模数、余类、平方因子参数、两种符号及网格点总共只有多项式个选择。每个和均为独立有界变量之和。由 Hoeffding 不等式及并集界，取足够大的绝对常数 $K$，相对期望的偏差超过 $K\sqrt{X\log X}$ 的概率对全部测试合计为 $O(X^{-2})$，可一并加入素数计数测试。每项关于 $t$ 的 Lipschitz 常数至多 $\Omega(m)\le\log_2(X+2)$，从网格扩至全区间的附加误差为 $O(X^{-2}\log X)$。概率和收敛，故存在同一次抽样，使所有充分大 $X$ 同时满足这些界。该偏差也小于上式预留的余量。又因 $b(p)\to1$ 且删点有零相对密度，计数测试给出 $A$ 的相对密度为 1。证毕。

### 适用边界和下一步

这项检验改变了求和的首端。它没有证明真实素数存在漏点，也没有回答网站要求固定全部素数的[差二红队题](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-liouville-red1-finite-twins)和[反射红队题](https://www.goldbach.tech/?lemma=L-goldbach-liouville-red2-missed-target)。它说明即使要求同一个真素数子集、精确使用另一端的算术函数并同时满足两组阻尼界，仍可能看不到指定配对。该子集也没有承诺保留本项目所有高精度素数分布输入。

下一步可对照平台的[阻尼提取引理](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/7cb2f2f20b188a10e9509d2fe6951dec0b65d221/research/checkpoint/LiouvillePrimeExtraction.lean#L21-L27)与[本地审计 §1、§14](../core/parity_route_audit.md)。在只含素数和半素数的同一候选集上，若两层质量分别为 $P_1,P_2$，则阻尼和恰为 $-tP_1+t^2P_2$。任何新输入都应具体说明，如何在这批候选上独立地把该和压到 $t^2P_2$ 以下，或者直接给出长除数正间隙。全样本的绝对误差界还缺少这种区分能力。
