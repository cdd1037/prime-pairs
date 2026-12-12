# 研究总纲 · 固定差 2 的正余量

[项目首页与全部稿件](README.md) · [逐条判定](notes/review/route_limits.md) · [复算说明](checks/README.md)　2026 年 12 月 12 日

**阶段判断。** 保留真实素数上的有符号长项作为主问题。相位分解用来检查新估计能否识别奇偶偏差，半素数上界用来衡量扣减法需要的下界。哥德巴赫单列为固定和的对照。现有结果没有给出无穷多对孪生素数，也没有覆盖每个偶数的哥德巴赫表示。

本稿整合 12 月 5 日和 12 月 12 日的项目材料。下文的“推导”指原稿给出了论证，仍待独立复核。涉及外部预印本、额外假设或网站状态时，按原稿指定的版本和前提理解。没有重新编译外部 Lean 工程。

## 1. 什么结果足以结束主问题

令 $I=(X/2,X]$，$L=\log X$，$C_2=\prod_{p>2}(1-1/(p-1)^2)$。令 $\Lambda_{\mathbb P}(m)$ 在素数处取 $\log m$，其余处为零。所有求和都固定差 2。用 $k$ 表示较大端，记
$$
\mathcal T(X)=\sum_{k\in I}\Lambda_{\mathbb P}(k-2)\Lambda_{\mathbb P}(k).
$$

固定 $0<\tau_0<1/4$，记 $R=X^{\tau_0}$、$\alpha_R(r)=\sum_{a\mid r,\ a>R}\mu(a)$。[基础报告式（1.1）至（1.3）](notes/core/twin_prime_research.md#1-研究结论与证据等级)用经典分布估计得到，对任意固定 $A_0>0$，
$$
\mathcal T(X)=C_2X+\mathcal B_{\tau_0}(X)+O_{\tau_0,A_0}(XL^{-A_0}),
\quad
\mathcal B_{\tau_0}(X)=
\sum_{\substack{r,p>R,\ p\ {\rm prime}\\rp+2\in I}}
\alpha_R(r)\log p\,\Lambda_{\mathbb P}(rp+2).
$$

**尚缺的充分条件**是独立找到固定 $a>0$ 及无界尺度序列，使
$$
\boxed{\mathcal B_{\tau_0}(X)\ge -C_2X+X/L^a.}
$$
取 $A_0>a$，误差最终小于余量的一半，故每个这样的充分大窗口都有孪生对。这个条件比只要求无穷多对更强。从 $\mathcal T\ge0$ 移项只能得到允许零对的边界。

**必须保留展开方向。** 上式在 $k-2=rp$ 这一端使用真实的卷积恒等式，另一端 $rp+2$ 仍要求为素数。后面的相位稿则固定 $k-2$ 为素数，分解 $k$。[交换方向的反例](notes/review/route_limits.md#把反例代入主报告的-vaughan-分解)能让长项抵消整个主项，但其首端替代权不能满足原方向的逐点卷积恒等式。两式中的 $r,p$ 不可直接互换。

### 精度对照

| 计数对象 | 记号和量级 | 用途 |
|---|---|---|
| 真孪生对数目 | 参照量 $B_{\rm count}=C_2X/L^2$ | 深筛扣减的分母 |
| 只给 $k-2$ 加对数权的真孪生计数 | 参照量 $C_2P$，$P=X/L$ | 相位投影的一次项 |
| 两端都加对数权的真孪生计数 | 参照量 $C_2X$ | 上面的 Vaughan 归约 |
| 只给 $k-2$ 加对数权，$k$ 平方自由且过粗筛 | 总量 $W\sim e^{-\gamma}C_2PU$，$U=(\log L)^3$ | 完整奇偶符号的初步检验 |

前三行是归一化参照，项目没有证明所列渐近式。第四行有[筛法推导](notes/phases/hughes_window.md#3-一阶真实代价与平方节点的修正)。基础报告里的截断 $U=X^{\tau_0}$ 在此改记为 $R$，避免与第四行混淆。

## 2. 最近的相位研究推进了什么

定义 $R_t(k)$ 为 $k$ 无不超过 $t$ 的素因子时的指示函数。取 $w=e^{\sqrt L/2}$、$y=X^{1/U}$、$B=\log U$、$V=128B$、$z=X^{1/V}$。当 $X$ 充分大时 $w<y<z$。写
$$
A(k)=\Lambda_{\mathbb P}(k-2),\quad
M(k)=R_w(k-2)\prod_{p\le w}(1-1/p)^{-1},\quad
\langle g\rangle_F=\sum_{k\in I} F(k)\mu^2(k)R_y(k)g(k).
$$
将 $k$ 的不同素因子按 $(y,z]$ 和 $(z,\infty)$ 分成两组，个数为 $a,b$。写 $\sigma=(-1)^a$，$\tau=(-1)^b$，则 $\sigma\tau=\mu(k)$。令
$$
E(\theta)=\langle e^{i\theta(a+b)}\rangle_A-\langle e^{i\theta(a+b)}\rangle_M.
$$

### 从终点倒推

**孪生层。** 取 $H=2\lceil 3B/2\rceil$，$\zeta_h=e^{2\pi ih/H}$。按[有界相位判据 §5](notes/phases/hughes_window.md)和[高层尾界 §3](notes/phases/phase_split.md)，单端对数权的孪生质量为
$$
A_1=C_2P+\frac1H\sum_{h=1}^{H-1}
\operatorname{Re}\!\big(\overline{\zeta_h}E(2\pi h/H)\big)+o(P).
$$
这里 $a+b=1$ 正好选出 $k$ 为素数。若沿无界尺度能独立证明所有非零网格点满足 $|E|\le(C_2-\varepsilon)P$，其中 $\varepsilon>0$ 固定，便得正下界。直接给带权平均下界近乎重述目标。

**单个奇偶点。** [相位分解 §5](notes/phases/phase_split.md)给出
$$
E(\pi)=\langle1\rangle_A\,\operatorname{Cov}_A(\sigma,\tau)+o(P).
$$
协方差使用归一化的真实权。证明其趋零只达到 $o(W)$，尚未达到 $o(P)$，也没有覆盖其他相位。即使大多数相位已在 $W$ 尺度上抵消，仍可能在 $\pi$ 附近集中偏差。

**目前实际可控的部分。** 中间段素因子集合的任意模长不超过 1 的函数可作联合分布比较。进一步令 $D=X^{1/2-o(1)}$ 采用[大约数稿 §1](notes/phases/large_divisor_phase.md)的具体截断，定义
$$
H_D=\sum_{q\mid k,\ q>D,\ q\ {\rm prime}}\frac{\log q}{L},
\qquad J_D=\sum_{q\mid k,\ q>D,\ q\ {\rm prime}}1.
$$
利用平方自由支撑上的 $\sum_{q\mid k}\log q=\log k$（只计素因子），推得 $\langle\sigma H_D\rangle_A=o(P)$。去掉对数权后，现有推导只给 $|\langle\sigma J_D\rangle_A|\le(1/4+o(1))W$。若把 $D$ 换成严格的 $\sqrt X$，前一条有符号估计在该稿只保留 $o(W)$ 精度。

### 为何暂不继续逐层攻关

令 $n$ 为 $k$ 中所有大于 $z$ 的素因子之积。将 $d\mid n$ 且 $d>D$ 的项按 $j=\omega(d)$ 分层，令
$$
T_j(F)=\left\langle\sigma
\sum_{\substack{d\mid n,\ d>D\\\omega(d)=j}}
\frac{(-2)^j\log d}{2\log n}\right\rangle_F .
$$
$n=1$ 时内和取零。这里数的是所选约数的素因子，$T_2$ 也包含 $k$ 有三个以上素因子的情形。由[大约数稿式（2）](notes/phases/large_divisor_phase.md)，
$$
\langle\sigma\tau\rangle_A
=2\langle\sigma J_D\rangle_A+\sum_{j\ge3}T_j(A)+o(P).
$$
替代权 $A^\sharp=M(1+\mu R_y)$ 只在完整符号为正的位置留下粗筛质量。对 $K_*=\lfloor0.03\log V\rfloor$，该稿第 5 节推导出
$$
\sum_{1\le j\le K_*}|T_j(A^\sharp)|=o(W),
\qquad \sum_{j>K_*}T_j(A^\sharp)=(1+o(1))W .
$$
这解释了低层为什么可能给出误导性的好结果。$0.03$ 只是该推导给出的可用常数。模型允许 $k-2$ 为合数，不能排除保留真实素性的多层估计。

## 3. 反例各自排除了什么

| 构造 | 能保留什么 | 不能据此声称什么 |
|---|---|---|
| [真素数子集](notes/review/goldbach_tech_comparison.md#4-新检验同一个素数子集能否通过两组阻尼测试) | 在原稿阻尼估计前提下，同一相对密度为 1 的素数子集可避开差 2 和一列反射目标 | 不能把子集换回全体素数，也没有保留本项目全部高精度分布输入 |
| [两段配平及联合抽样](notes/models/joint_obstruction.md) | 每个窗口、每个指定偶数可重选集合，联合保留列明精度的整除、频率、乘法函数等测试 | 允许首端合数。和 $N$ 的禁配只在集合内部成立。抽样后总差仅近似为零 |
| [多段模型](notes/models/growing_moments.md) | 在受限筛点及有界分段权下，可同时配平 $j\le\lfloor\log\log X\rfloor$ 的 $d_j$ 测试 | 这里 $j$ 是约数函数阶数。该模型的上限不适用于任意权 |
| [偏置模型 $A^\sharp$](notes/phases/large_divisor_phase.md) | 可通过相位均方和一批大约数层的抵消检验，却留下 $W$ 级偏差 | 它没有通过两段模型的完整 Möbius 总差测试。不能把两个模型的性质相加 |

联合抽样稿需与[内部补证](notes/models/joint_obstruction_review.md)合读。优先复核其中的全频率截断、乘法函数族的一致性，以及大约数稿 §5 的最大素因子边界误差。这些都是内部研究结论，未主张首创性。

## 4. 其他路线如何处置

| 路线 | 阶段决定 | 再考虑的条件 |
|---|---|---|
| [近平衡半素数](notes/sieve/switch_band.md) | 保留依赖 Li 预印本 v2 的 $0.668050+o(1)$ 上界 | 同一 $X^{0.45}$ 深筛窗口独立给出至少 $0.669 B_{\rm count}$ 个候选。普通陈氏下界的因子范围不同 |
| [逐因子模 11 分裂](notes/sieve/deep_split.md) | 保留不依赖上述预印本的 $0.008918698+o(1)$ 上界系数 | 真正逐因子余 1 的候选达到 $0.009 B_{\rm count}$。仅乘积余 1 会混入互逆余类 |
| [素数行](notes/sieve/prime_rows.md)与[乘法函数比较](notes/phases/hughes_window.md) | 保留 Hughes v1 下的浅筛推论。对 $X^{0.45}<q\le X^{0.49}$，筛点达到 $X^{0.275}$ 后非零项全正 | 要有覆盖粗筛支撑的标记及匹配精度，或改用仍有正负项的区间 |
| 核、谱、均方、四格、固定行和 | 暂停原有推法。原审计中的代数矛盾、信息不足和估计未得分别处理 | 明确给出半素数背景或已知替代权无法满足的新约束，逐项见[路线判定表](notes/review/route_limits.md#逐条判定) |

### 固定和的对照

按[网站核对稿](notes/review/goldbach_tech_comparison.md)记录，两个终点当时均未解决。两条特定比值假设的条件证明用到了前提矛盾。它们不能提供猜想所需的无条件输入。

孪生侧的窄窗短段已有主项，长段仍缺正余量。TP-0038 要求固定比例余量，其他题目的门槛有别。哥德巴赫侧需对**每个目标偶数**控制带 $e(-N\alpha)$ 的次弧积分负贡献，并覆盖有限例外范围。特定短截断的完整主项近似失效，与同截断下仍有正的主弧下界相容。差 2 的估计不能直接换成随尺度改变的目标 $N$。

## 5. 重启时只检查一个问题

**新估计究竟在哪一步利用了真实素性，使允许首端合数的模型无法照做？**

最直接的检查点在[大约数稿 §5.1](notes/phases/large_divisor_phase.md#51-模型的带符号生成函数)。写 $k=rq$，$q$ 为最大素因子。模型只需对素数 $q$ 预筛 $rq-2$。真实权要求两者同时为素数。若能在不同 $r$ 间保留符号、同时控制多层，并给出所用窗口及误差，才值得继续评估它对第 1 节或第 2 节判据的贡献。逐个 $r$ 假定双素数渐近会直接引入尚未证明的输入。

在出现这种新估计之前，项目停在本阶段。保留全部推导、修正记录和[有限核验](checks/README.md)，不再把更换记号、追加同类低阶测试或扩大有限样本单列为进展。
