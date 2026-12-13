# 欧拉函数的多次命中有多少来自合数

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [单次命中与所用筛界](totient_hits.md) · [有限核对](../../../checks/check_unified_pairs.py)

**研究推导，待独立复核。** 在精确差 2 和每个充分大的指定偶数和上，对任意固定次数都能给出多次命中的下界。但下文得到的下界全部由合数提供。这里把误收算到主项，给出真正需要超过的数值。

## 1. 结论与门槛

沿用[前稿第 1 节](totient_hits.md#1-可以独立计算哪一类)。$X/3<q\le2X/3$，只取 $p$ 为素数的位置。差侧 $p=q-2,\ t=2$，和侧 $p=N-q,\ t=X=N$。令 $H=X/3,\ L=\log X,\ l=\log L$。固定 $c>0$ 和整数 $k\ge2$，写
$$
 K_c(q)=\#\{d>cL:\ d\text{ 素},\ d\mid(q-1,\varphi(q))\},\quad
 A=A_c(t)=Ll\sum_{\substack{d>cL\\d\text{ 素},\ d\nmid t-1}}\frac1{(d-1)^2}.
$$
令 $M_{\ge k}$ 计 $K_c(q)\ge k$ 的位置，$C_{\ge k}$ 只计其中 $q$ 为合数的部分，$T$ 计窗口内全部真素数对。下文推出
$$
 \boxed{C_{\ge k}=\left(\frac{A^k}{k!}+o(1)\right)\frac H{L^{k+1}}.} \tag{1}
$$
误差对和侧的偶数一致，参数 $k,c$ 必须固定。由前稿 $1/(c+1)-o(1)\le A\le1/c+o(1)$，差侧 $A=1/c+o(1)$。把式（1）另用于 $k+1$，可知只计恰好 $k$ 次的合数也有相同主项。

**可用的单侧界。** 逐点有 $T\ge M_{\ge k}-C_{\ge k}$，故
$$
 T\ge M_{\ge k}-\left(\frac{A^k}{k!}+o(1)\right)\frac H{L^{k+1}}. \tag{2}
$$
以差 2、$c=1$ 为例，合数双重命中已有约 $X/(6L^3)$ 个，三重命中有约 $X/(18L^4)$ 个。只要沿无界尺度独立证明 $M_{\ge2}\ge(1/6+\eta)X/L^3$，$\eta>0$ 固定，就足以推出孪生素数无穷多。和侧在 $c=1$ 时对应的双重命中系数为 $A_1(N)^2/6$，需对每个充分大的偶数超过它固定正量。

式（2）不需上估漏掉的真配对。前稿给出的漏计误差是 $o(H/L^2)$，不能据此把式（2）改成同精度的等式。单独证明 $M_{\ge k}$ 无界或达到某个未指定常数倍的 $X/L^{k+1}$，仍容许 $T=0$。

## 2. 小素因子贡献的主项

以下 $d,r$ 表示素数。称 $(d,r)$ 是一个见证，若
$$
 d>cL,\qquad q\equiv1\bmod d,\qquad r\mid q,\qquad r\equiv1\bmod d.
$$
由欧拉函数乘积式，命中 $d$ 等价于存在这样的 $r$。计合数时 $r<q$。取 $B=k+3,\ a=1/(10k)$。含有 $d>L^B$ 的合数位置至多 $O(XL^{1-B})=o(H/L^{k+1})$，因为 $q=(1+id)(1+jd)$，$i,j\ge1$，见[前稿第 2 节](totient_hits.md#2-合数命中的主要来源)。以下只取 $cL<d\le L^B$。

**先按分配方式计数。** 取 $k$ 个不同的 $d$，各选一个 $r\le X^a$，要求这些 $r$ 互异。记每个位置的分配数为 $Z(q)$，同一组见证不计排列。每种分配要求 $q$ 在所有 $d$ 下余 1，在所有 $r$ 下余 0。两组素数必须不相交。由中国剩余定理，$p$ 对模数 $\prod dr$ 落在一个余类，既约条件为每个 $d\nmid t-1,\ r\nmid t$。非既约时因所有这些素数均小于 $p$，没有贡献。

模数至多 $X^{1/10}L^{Bk}<X^{1/5}$，每个模数最多有 $(2k)!$ 种分配。由 [Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，$\sum_q Z(q)$ 等于 $(1+O(1/L))H/L$ 乘所有合法分配的权重和，另加 $o(H/L^{k+1})$。一条边的权重为 $1/((d-1)(r-1))$，每种分配取各边权重之积。

令 $b_d$ 为固定 $d$ 的单边权重和，要求 $r\le X^a$ 和以上既约条件。由前稿式（4）、（5）的同一证明，
$$
 \sum_d b_d=(A+o(1))/L,\qquad b_d\ll l/d^2.
$$
此处把 $1/10$ 改成固定 $a$，把模数的对数幂改成任意固定幂。具体地，先在 $r\ge\exp(L^\epsilon)$ 用 Siegel–Walfisz，再在较小范围用 Brun–Titchmarsh，最后令 $\epsilon\downarrow0$。删去 $r\mid t$ 的双和损失仍为 $O_c(1/(Ll))$。以下还用到对平方自由 $m\le L^{2Bk}$ 的界
$$
 \sum_{\substack{r\le X\\ r\equiv1\bmod m}}\frac1{r-1}\ll_{k,c}\frac l{\varphi(m)}\ll_{k,c}\frac l m, \tag{3}
$$
其中 $m$ 只含至多 $2k$ 个范围内的 $d$。这是前稿式（5）后的 [Brun–Titchmarsh 上界](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=3)。

所有合法分配的权重和至多 $(\sum b_d)^k/k!$。为给出反向界，先限制 $r>L^{2B}$，避免 $r$ 与任何 $d$ 重合。对每个 $d$，删去的小段由 Brun–Titchmarsh 分部求和至多损失 $O_B((1+\log l)/d^2)$，合计 $o(1/L)$。独立取 $k$ 条边时，重复 $d$ 的任意两条边总权重至多 $\sum b_d^2\ll l/L^3$。重复 $r$ 的两条边总权重至多
$$
 \sum_{r>L^{2B}}\left(\frac1{r-1}\sum_{cL<d\le L^B}\frac1{d-1}\right)^2
 \ll_B l^2 L^{-2B}.
$$
两种损失均为 $o(1/L^2)$，其余 $k-2$ 条边各付 $O(1/L)$。除去排列即得
$$
 \sum_q Z(q)=\left(\frac{A^k}{k!}+o(1)\right)\frac H{L^{k+1}}. \tag{4}
$$

**从分配数回到位置数。** 用二分图记录左边不同的 $d$、右边不同的 $r$，每条边要求 $d\mid r-1$。考虑一组分配或两组的并，允许共享 $r$，记顶点数为 $u,v$，不同边数为 $b$。图无孤立点。模数由所有顶点相乘，至多 $X^{2ka}L^{2Bk}$。对 $p$ 用 Brun–Titchmarsh，再按右顶点用式（3），一个固定图形的计数至多
$$
 \ll_{k,c}\frac XL\, l^v\prod_{i=1}^u\sum_{d>cL}d^{-1-\deg(i)}
 \ll_{k,c}\frac XL\,\frac{l^{v-u}}{L^b}. \tag{5}
$$
最后一步用素数定理分部求和。两种不同分配的并有 $b\ge k+1$，图形数有界，所以 $\sum_q\binom{Z(q)}2=o(H/L^{k+1})$，足以扣除重数。若 $k$ 个不同 $d$ 共用少于 $k$ 个 $r$，则 $b=u=k,\ v<k$，也只贡献低阶项。故所有可由小素因子解释的合数位置已满足式（1）。

## 3. 有大素因子的分配

只需上估至少一个所选 $r>X^a$ 的分配。把 $k$ 个不同 $d$ 按所选见证素数分成 $v$ 组。每组的 $d$ 之积记为 $m_i$，对应的素数为 $r_i$，取 $r_1$ 最大。令
$$
 M=\prod_{i=1}^v m_i,\quad R=\prod_{i=2}^v r_i,\quad
 q=r_1Rh,\quad r_i\equiv1\bmod m_i,\quad q\equiv1\bmod M .
$$
空积为 1。合数条件给出 $Rh>1$，**不要求** $h>1$。固定分组，$\sum_{d_1,\ldots,d_k}M^{-2}\ll_{k,c}(Ll)^{-k}$，只需对有限个分组求和。以下取 $\delta=l^{-3}$。

**余因子 $h\ge X^\delta$。** 固定所有 $d$ 和 $r_i$，对 $p$ 在模 $Mr_1R$ 的余类用 Brun–Titchmarsh。由于 $\log M=O_k(l)$，得到上界
$$
 \ll_k \frac X{Mr_1R\log(X/(r_1R))}.
$$
固定 $R$，按 $2^{-j-1}<\log(X/(r_1R))/L\le2^{-j}$ 分段，共 $O(\log l)$ 段。在每段 $r_1>X^a$，对 $r_1\equiv1\bmod m_1$ 用 Brun–Titchmarsh 分部求和，$\sum1/r_1\ll_k(2^{-j}+1/L)/m_1$，与前稿中段相同。其余 $r_i$ 用式（3）。合计
$$
 \ll_{k,c}\frac XL\,(\log l)\,l^{v-1}(Ll)^{-k}
 =o(H/L^{k+1}).
$$

**余因子 $h<X^\delta$。** 固定 $h,R$ 及各 $d$。必须有
$$
 Rh\equiv1\bmod m_1,\qquad r_1\equiv(Rh)^{-1}\bmod M. \tag{6}
$$
后式将 $r_1$ 限在一个余类。对 $r_1$ 和 $p=r_1Rh-2$ 或 $N-r_1Rh$ 两个一次式用[前稿式（6）](totient_hits.md#3-重复计数和较大素因子)，得
$$
 \ll_{k,c}\frac{Xl^2}{L^2MRh}. \tag{7}
$$
这里取整个 $q$ 窗口作上界。有解时变量区间长 $\asymp X/(MRh)\gg X^a/M\ge X^{a/2}$，两个素数均大于 $X^a$。前稿的 [Selberg 上筛证明](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=1)把截断 $Z$ 换为 $X^{a/10}$，筛点取 $X^{a/100}$ 即可。坏素数只来自 $2MRht$，乘积损失 $\ll_k l^2$。

还需用式（6）的第一条，不能把 $h$ 当作任意小整数。分三种情形估计式（7）的总和。

1. **$h\ge m_1$。** 在固定余类中 $\sum 1/h\ll\delta L/m_1$。其余 $r_i$ 用式（3），总数
$$
 \ll_{k,c}\frac{Xl^2}{L^2}\delta L\,l^{v-1}(Ll)^{-k}
 \ll_{k,c}\frac X{L^{k+1}}\delta l=o(H/L^{k+1}).
$$
2. **$h<m_1$，某个 $r_j>L^{2Bk}$，$j\ge2$。** 固定 $h$ 和除 $r_1,r_j$ 外的各素因子。由 $Rh\equiv1\bmod m_1$ 和 $r_j\equiv1\bmod m_j$，$r_j$ 限于模 $m_1m_j$ 的一条既约类。因起点超过模数的平方，Brun–Titchmarsh 给 $\sum1/r_j\ll_k l/(m_1m_j)$。对 $h$ 付 $O_k(l)$，其余 $r_i$ 仍用式（3）。总数 $\ll_{k,c}(Xl^2/L^2)l^v(Ll)^{-k}=o(H/L^{k+1})$。
3. **$h<m_1$，其余 $r_i$ 全部不超过 $L^{2Bk}$。** 先固定 $h\le L^{Bk}$ 和第 2 至第 $v$ 组。此时 $0<Rh-1\le L^{O_k(1)}$，故 $Rh-1$ 只有 $O_{k,c}(1)$ 个超过 $cL$ 的不同素因子。设第一组有 $u$ 个 $d$，由 $m_1\mid Rh-1$，第一组所有选择的 $\sum1/m_1\ll_{k,c} L^{-u}$。再对 $h$ 付 $O_k(l)$，其余组用式（3）。总数
$$
 \ll_{k,c}\frac{Xl^2}{L^2}\,l^v L^{-u}(Ll)^{-(k-u)}
 =o(H/L^{k+1}).
$$

这就证明了式（1）。第 3 种情形精确指出了合数条件的用途。若 $q$ 是素数，唯一可能为 $v=1,\ r_1=q,\ Rh=1$。此时 $Rh-1=0$，不能限制第一组的选择。把这一项预先按素数对的预期密度计算会循环论证。

## 4. 校验与止损

[有限校验](../../../checks/check_unified_pairs.py)为覆盖小样本中的重合，暂取 $d>2$，枚举 $q-1$ 与 $\varphi(q)$ 的公素因子，再由 $q$ 的素因子独立枚举见证。下表每一行都只算一个合数位置。

| 目标 | $p$ | $q$ | $k$ | 全部分配 | 要求 $r$ 互异 |
|---|---:|---:|---:|---:|---:|
| 差 2 | 17159 | $131^2$ | 2 | 1 | 0 |
| 差 2 | 17939 | 17941 | 2 | 1 | 1 |
| 差 2 | 19559 | $31\cdot631$ | 2 | 4 | 2 |
| 和 50000 | 24799 | $11\cdot29\cdot79$ | 3 | 1 | 1 |

样本检验分配方式，不能检验主项或渐近误差。**暂停继续增加固定命中次数。** 任意固定 $k$ 都已有无穷多个合数对应的位置，真配对必须靠超过式（1）的独立下界来识别。本稿的常数依赖 $k$，没有讨论 $k$ 随 $X$ 增长的情形。
