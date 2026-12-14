# 研究总纲 · 固定差与指定和

[项目首页](README.md) · [全部稿件](notes/README.md) · [暂停路线](notes/archive/README.md) · [校验与样本](checks/README.md)

**两项猜想均未证明。** 当前缺口是在指定的差或和上，同时控制两个位置的真实素性。下文的归约和渐近估计属于项目内部推导，仍待独立复核。

## 先看需要证明的估计

[统一归约第 1 节](notes/core/unified_pairs.md#1-两个问题共用同一列系数)在 $I=(X/2,X]$ 内对配对两端的整数都作 Vaughan 分解。令 $b$ 为该稿的长项，区间外补零，$L=\log X$。下表给出该归约下各自的一条**充分条件**，其中 $a>0$ 固定，$2C_2=\mathfrak S(2)$。

| 目标 | 长项 | 尚缺的独立下界 |
|---|---|---|
| 差 2，沿无界尺度 | $C_b(2)=\sum_n b(n)b(n+2)$ | $C_b(2)\ge -C_2X+X/L^a$ |
| 每个充分大的偶数 $N$，取 $X=2N/3$ | $G_b(N)=\sum_n b(n)b(N-n)$ | $G_b(N)\ge -\mathfrak S(N)N/3+X/L^a$ |

差侧的估计须直接覆盖差 2。和侧的中央窗口只提供充分条件，窗口为空不能推出该偶数无解。即使覆盖了每个充分大的偶数，还要核实有限范围。对所有目标的平方和相等也不能推出表中任一逐目标估计。

单端分解可对照[原长稿式（1.1）至（1.3）](notes/archive/twin_prime_research.md#11-最重要的成果)。它保留 $\Lambda_{\mathbb P}(rp+2)$。两种分解的余项定义不同，不能直接互换。

## 如何判断一条路线是否值得重开

| 检查 | 失败的例子 | 需要补上的信息 |
|---|---|---|
| 估计是否真正针对指定目标 | [平均误差](notes/archive/correlations/reflection_errors.md)可能漏掉固定差，[删点子集](notes/core/repeated_coefficients.md#4-用真实素数的删点子集检验)能清空指定和 | 精确差或指定和上、删点后无法继续使用的约束 |
| 反例是否满足新论证的全部假设 | [联合反例](notes/models/joint_obstruction.md)允许首端合数，[系数数组](notes/core/signed_window_correlation.md#5-短整除估计还允许多大的相关)未必来自整数 | 写清哪端是真素数，哪些数可以被替换，哪些误差和支撑条件同时成立 |
| 代回同一窗口后是否留下正余量 | [联合估计](notes/archive/signs/twin_joint_balance.md#2-给剩余损失换位上筛)中真配对项相消 | 不依赖未知真配对数的估计，并列明误差小于所需余量的理由 |

**停止条件。** 若估计只能通过完整行总数减去未知目标得到，或新论证仍允许满足全部输入的零配对模型，就停止该推法。若某项关键估计尚未得到，保留为未证条件。两者的区别见[历史路线逐条判定](notes/archive/route_limits.md#逐条判定)。

筛法仍可用于估计误收、控制余项或构造对照。已有反例限制的是指定统计量可以推出的结论。筛点更深、分层更多或把随 $X$ 增长的界换成依赖另一参数的界，都需要另查是否增加了联合素性信息。

## 从目标缺失能推出什么

在跨窗口的稿件中，$p=aq-2$ 或 $p=N-aq$，$p,q$ 为素数。$a=1$ 对应原目标，$a>1$ 用于检验目标缺失会把偏差转移到哪里。各稿的权和行距不同，以下常数只在各自定义下使用。

| 稿件 | 若所选行的目标全缺 | 未证的充分上界 | 现有局限 |
|---|---|---|---|
| [共用系数](notes/core/repeated_coefficients.md) | $WP\ge1/2$ | $WP\le1/4$ | 正偏差能在多行重复 |
| [带符号相关](notes/core/signed_window_correlation.md) | $\mathcal C\ge11/32-o(1)$ | $\mathcal C\le1/3+o(1)$ | 消去短整除项后，大系数上仍有相关 |
| [两端试除到各自的 0.499 次幂](notes/core/rough_window_transfer.md#5-对相隔窗口的影响) | $T_*>1.011$ | $T_*\le1+o(1)$ | 式（6）把它写成目标缺额加误收，不能用未知的配对数给出独立上界 |

[同一整数共用标记](notes/models/shared_integer_labels.md)在允许合数入选时，仍能让目标清零且相关和达到 $(\log\log X)^2$ 量级。对 $a>X^{0.22}$ 保留真实素数 $q$，但在 $aq$ 通过预筛的位置换掉了原来的素数 $p$。[试除到立方根](notes/core/rough_window_transfer.md)表明，对 $X^{0.55}<a\le X^{0.75}$ 的预筛系数，所有通过的合数只能承担原配对权重的 $\log 2+o(1)$。这排除了整批替换，尚未证明原目标有解。

### 差 2 的尾部能量

研究分支的差 2 稿件用于检验旧方法的边界。下表只讨论差 2。尾部能量 $E_T$ 是把各行归一化偏差先按系数取平均，再平方并以 $1/a$ 为权求和。

| [窗口与条件](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/local_parity.md#1-哪些窗口可以使用) | 目标全缺时的必要下限 | 推导适用范围 |
|---|---|---|
| 前段行，$X^{0.23}<a\le X^{0.75}$ | $E_T\ge 2/51-o(1)$ | 使用经典平均分布估计，须重新取行平均 |
| 原行数，系数上限扩大到 $X^{61/80}$ | $E_T\ge 2/141-o(1)$ | 不能删掉增加的系数 |
| 原行数，原上限 $X^{0.75}$ | $E_T\ge 2/51-o(1)$ | [另假设预印本估计](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/local_parity.md#6-原行和原上限的条件性延伸)，单列为条件性结果 |

[局部奇偶数组](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/local_parity.md#2-局部数组通过什么检验)把偏差截在 $X^{0.23}$，仍通过 $X^{0.22}$ 的短除数检验。[交换因子](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/factor_swap.md#2-交换因子能排除哪种偏差)排除截在 $X^{0.26}$ 的数组，但[稀疏标记](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/factor_swap.md#4-交换后仍能保留的稀疏偏差)可以通过换位检验。后一个模型允许 $p$ 为合数。

[前段行的独立上界](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/factor_swap.md#3-独立估计全部尾部能量)为 $E_T\le(5.55269+o(1))LP_Y$，其中 $P_Y$ 是该稿的预筛乘积，$LP_Y$ 随 $X$ 增长。[只留 $P^-(a)>X^{1/K}$ 的系数](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/factor_swap.md#5-将必要下限传到固定幂次预筛后的系数)后，先令 $X$ 增大再令 $K$ 增大，目标全缺时的两层下极限至少为 $2/51$。独立上界 $O(K)$ 仍不足。**暂停沿用相同输入压低这些常数。**

## 两端的因子分解能提供什么

### 1. 用两个整数说明缺少的信息

取 $x=N=1000002$，两题原筛窗口均取 $\varepsilon=1/100$。下表的四个首端都是素数。

| 第二端 $m$ | $p=m-2$ | $p=N-m$ | 第二端分解 | 12 个筛项的逐点贡献 |
|---|---:|---:|---|---|
| $502261$ | $502259$ | $497741$ | 素数 | $(1,1,0,\ldots,0)$ |
| $505303$ | $505301$ | $494699$ | $101\cdot5003$ | $(1,1,0,\ldots,0)$ |

因子 101 在两题中都落在 $[x^{1/3},x^t)$，其中 $t$ 分别为 $3/7-\varepsilon$ 和 $9/19-\varepsilon$。[原筛项](notes/sieve/li_liu_cutoff.md)与[孪生侧重算](notes/sieve/refit.md)均无法逐点区分两行。[整数核验](checks/check_joint_weights.py)只检查这个例子，不给出半素数频率。

### 2. 为什么要看完整的整数窗口

[统一归约](notes/core/unified_pairs.md)在 $I=(X/2,X]$ 的两端作 Vaughan 分解 $\Lambda=S+b$。若最小素因子大于 $X^\tau$，$0<\tau<1/4$，短项 $S(m)=\log m$。长项 $b$ 在素数上为零，在两个不同素数的乘积上为 $-\log m$。若先把首端限为素数，长项乘积就恒为零。

在完整窗口展开，令区间外 $b=0$，两题分别需估计 $\sum_n b(n)b(n+2)$ 与 $\sum_n b(n)b(N-n)$，和侧取 $X=2N/3$。它们在所有目标上的平方和相等，[平均误差界](notes/archive/correlations/reflection_errors.md)仍可能漏掉指定目标。

### 3. 怎样检验新的合数估计

[四部分分解](notes/core/mixed_terms.md)在 $\tau=1/9$ 时，舍去两端均无小因子的部分，剩余主系数至多为 $-7.1374+o(1)$。[合数配对](notes/core/composite_pairs.md)说明，提高筛点时删去的合数贡献和扣减量的变化恰好抵消。以下两条检验分别使用各稿的单位。$T$ 只计该稿窗口的真配对，$V$ 和 $W$ 的归一化不能跨稿使用。

- **半素数配对。** 筛到 $X^{1/3}$ 后，令 $f,B$ 分别为素数和过筛半素数的对数权，$Z=f+B$。同窗归一化后 $[f,f]=[B,B]+[f,Z]-[Z,B]$。若三项依次有独立下界 $c,a$ 和上界 $b$，正余量要求 $c+a>b$。目前 $a=0$，$b=4\log2$。即使[乘积直线](notes/core/product_lines.md)上的偏差总和可忽略，$c=(\log2)^2$ 仍不够。详见[四格比较](notes/core/composite_pairs.md#8-当前筛法究竟能推出多大的净差额)。
- **非负合数权。** [平方权公式](notes/core/composite_weight_floor.md#2-平方权达到常数-8)给出 $C=8V+T+o(V)$，这里 $V=H\mathfrak S(t)/\log^2X$，$T$ 为素数对数。在稿中规定的除数范围和非负条件下，换权不能把 8 降低一个固定量。仍缺独立的 $C\ge(8+\eta)V$，其中 $\eta>0$ 固定。

## 二次型能把候选限制到哪一步

在 $(X/3,2X/3)$ 内取素数 $p$ 和 $n=p\pm2$ 或 $n=N-p$，和侧取 $X=N$。固定 $i=3$ 或 $5$，要求 $n\equiv i\bmod8$。记 $R_i(n)$ 为 $n=x^2+(i-1)y^2$ 的正奇数坐标解数。

[两组半维筛](notes/core/split_norms.md)把 $n$ 限制到至多五个互异分裂素数的乘积，且最小素因子至少为 $X^{1/50}$。推导给出五类合计至少 $0.21V$，其中 $V=H\mathfrak S(t)/(4\log^2X)$，$H$ 为窗口交长，$t=2$ 或 $N$。和侧允许 $p$ 的模 8 类随 $N$ 改变。

| $n$ 的素因子个数 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $R_i(n)$ | 1 | 2 | 4 | 8 | 16 |
| 是否为素数 | 是 | 否 | 否 | 否 | 否 |

**缺口在第一列。** 需要能单独限制其余四类贡献的联合估计。[普通整数对照](notes/core/split_norms.md#4-为什么调两个筛点仍然留不下素数下界)说明，用同一换位上界扣除全部合数，任意允许的两个筛点都给出负的主系数。暂停单独调整筛点。

[逐位置取奇偶](notes/core/quadratic_pair_parity.md#2-逐个位置计数时的误收)另给一条充分条件。此处两端分别限于模 8 的 3 和 5，和侧只覆盖 $8\mid N$。按平方除数反演到 $d\le D$，排除公平方因子后，候选数 $C_D^*$ 与真配对数 $T$ 满足
$$
 0\le C_D^*-T\ll \frac{t}{\varphi(t)}\frac{X}{D\log^2 X}+X^{2/3}.
$$
取 $D=\lfloor X^{1/4}\rfloor$，若在无界尺度上独立证明差 2 的 $C_D^*\gg X^{3/4}$，即可推出孪生素数无穷多。上面的五类合计不能代入此式。[固定有限组卷积只读奇偶](notes/core/quadratic_pair_parity.md#4-先卷积再读奇偶会漏掉多少)又会在几乎所有 8 的倍数上同时读出零。

## 两条暂停路线留下的数值门槛

**差 2 的真因子和。** 在 $X/2<m\le X-2$、$n=m+2$ 上，令 $V=(X/2-2)\mathfrak S(2)/\log^2 X$。[真因子和](notes/archive/signs/twin_proper_divisors.md#4-新门槛与两笔偏差)的归一化平均若至少为 $-0.365-o(1)$，则归一化孪生对数的平均至少为 $0.0035-o(1)$。合并两行后能给出的下界系数从约 $-11.56$ 提高到 $-7.588$。放松差 2 的[对照模型](notes/archive/signs/twin_joint_balance.md#3-对照中可以抵消多少)即使抵消约 93.56% 的半素数超额，素数配对权重仍可为零。

**欧拉函数。** 令 $p$ 为素数，$q=p+2$ 或 $q=N-p$，$X/3<q\le2X/3$，和侧 $X=N$。若 $\gcd(q-1,\varphi(q))$ 至少有两个不同的素因子大于 $\log X$，称这个位置双重命中。[合数误收推导](notes/archive/totient/totient_multiple.md#1-结论与门槛)给出合数双重命中数为
$$
 \left(\frac{A^2}{6}+o(1)\right)\frac X{\log^3 X}.
$$
差侧可取 $A=1$，和侧的 [系数 $A=A_1(N)$](notes/archive/totient/totient_hits.md#1-可以独立计算哪一类)随 $N-1$ 的分解变化。若总数超过这个主项固定正比例的 $X/\log^3 X$，便能留下真配对。差侧需在无界尺度上做到，和侧需覆盖每个充分大的偶数并另核实有限范围。现有下界全部可由合数解释。
