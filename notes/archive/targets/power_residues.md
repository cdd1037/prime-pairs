# 用幂剩余检验固定目标的素数对

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [统一归约](../../core/unified_pairs.md) · [此前的平方根误差](../route_reassessment.md#1-哪些停法仍然合理)　2026 年 12 月 13 日

**本轮结果。** 对含高次素数幂的冯·曼戈尔特相关和，构造一组小模数上的扣减项。扣完只要严格为正，就有真实素数对，无须先超过平方根量级的误差。代价是可能误删真配对。第 2 节估计这种损失，第 3 节说明尚缺哪条独立估计。以下推导待独立复核。

取 $I=(X/3,2X/3)$，$L=\log X$，$m=\sigma n+t$，差 2 取 $(\sigma,t)=(1,2)$，指定和取 $(-1,X)$，后者 $X$ 为偶数。所有和均要求 $n,m\in I$，按有序对计。写
$$
 B=\sum_n\Lambda(n)\Lambda(m),\qquad
 P=\sum_{n,m\ \mathrm{均为素数}}\log n\log m.
$$
$B$ 可含 $p^j$ 与 $q^k$ 的配对，其中至少一个指数大于 1。直接计数只给 $0\le B-P\ll\sqrt X L^2$，因为不超过 $X$ 的高次素数幂至多 $\sqrt X+O(X^{1/3}L)$ 个。下文保留完整的 $\Lambda$，只在剩余类上改变权重。

## 1. 不要求总量先超过平方根

令 $K=\lfloor\log_2 X\rfloor$。对每个素数 $\ell\le K$，取最小的 $h$ 个满足 $q\equiv1\bmod 6\ell$ 的素数，集合记作 $\mathcal Q_\ell$，乘积为 $M_\ell$。定义
$$
 A_\ell(v)=\mathbf1\!\left\{\forall q\in\mathcal Q_\ell,\quad
 q\mid v\ \text{或}\ v^{(q-1)/\ell}\equiv1\bmod q\right\},
 \qquad E_\ell(n)=\max(A_\ell(n),A_\ell(m)).
$$
$E_\ell$ 只依赖 $n\bmod M_\ell$ 和给定目标。保留 $q\mid v$ 这一分支，以覆盖底数刚好等于测试素数的情形。记
$$
 B_\ell=\sum_n\Lambda(n)\Lambda(m)E_\ell(n),\qquad
 W(n)=1-\sum_{\ell\le K}E_\ell(n),\qquad
 \boxed{F=B-\sum_{\ell\le K}B_\ell\le P.} \tag{1}
$$
这里及下文 $\ell$ 只遍历素数。若一端是 $p^j$，$j\ge2$，取任意素因子 $\ell\mid j$。费马小定理给出 $A_\ell(p^j)=1$，故 $W(n)\le0$。真配对上 $W(n)\le1$，逐项即得式（1）。一个位置可命中多个指数，所以 $F$ 可能为负。只要 $F>0$，便至少有一对真素数。

**每一项的模数。** 由 [Linnik 定理](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)，取 $2^b\in[h,2h)$，模 $6\ell\cdot 2^b$ 的 $1+6\ell j$（$0\le j<h$）是不同的既约类，各有一枚素数 $\ll(\ell h)^C$。故
$$
 \log M_\ell\ll h\log(2\ell h).
$$
固定 $h$ 时，只需 $\pi(K)$ 个周期项，各自模数至多 $L^{O_h(1)}$。这不表示 $W$ 的共同周期也这么小。

**共同周期的限制。** 固定目标，若一个周期为 $M$ 的权要求在所有整数 $\ell$ 次幂上非正（每个素数 $\ell\le K$），且在某个模 $M$ 的单位上为正，则每个 $\ell\le K$ 必须整除 $\varphi(M)$。否则取 $\ell$ 在模 $\varphi(M)$ 下的逆指数，每个单位都是 $\ell$ 次幂剩余。因此
$$
 \log M\ge\sum_{\ell\le K}\log\ell\sim K .
$$
式（1）的权具有这种幂排除性质。固定 $h$ 时 $\sum_{\ell\le K}\log M_\ell=O_h(K)$，在总对数上同阶。此下界要求在所有整数幂上排除，未排除仅在一个窗口内或只对 $\Lambda(n)\Lambda(m)>0$ 的位置使用更小周期。

## 2. 会误删多少真配对

令 $\rho_\ell$ 为模 $M_\ell$ 下满足 $(nm,M_\ell)=1$ 的剩余类中 $E_\ell=1$ 的比例。对 $q\in\mathcal Q_\ell$，有 $q-\nu_q$ 个允许类，其中 $\nu_q=1$ 若 $q\mid t$，否则为 2。每一端至多有 $(q-1)/\ell$ 个非零幂剩余。由中国剩余定理和并集上界，对两个目标一致有
$$
 \rho_\ell\le 2\prod_{q\in\mathcal Q_\ell}
 \frac{q-1}{\ell(q-\nu_q)}
 \le 2\left(\frac{6}{5\ell}\right)^h,\qquad
 \sum_{\ell\le K}\rho_\ell\le
 2(3/5)^h\left(1+\frac{2}{h-1}\right). \tag{2}
$$
最后把从 2 起的整数和用首项及积分控制。取 $h=8$，右端小于 $0.044$。这只是允许类中的比例，不能直接用作真配对中的比例。对 $M=\operatorname{lcm}_{\ell\le K} M_\ell$，各允许类投影均匀，故有允许类能避开全部测试，上一节的周期下界确实适用。

**固定 $h\ge8$。** 记 $S=\mathfrak S(t)$ 为[奇异级数](../../core/unified_pairs.md)。有绝对常数 $C_0$ 使
$$
 0\le P-F\le C_0 XS\sum_{\ell\le K}\rho_\ell
          +O(\sqrt X L^3)+o_h(X). \tag{3}
$$
对真配对，固定 $\ell$ 和一个允许类 $a\bmod M_\ell$，写 $n=a+M_\ell u$。对 $n,m$ 两个线性式用[筛法基本引理，推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，水平 $X^{1/4}$，筛至 $X^{1/40}$。素数 $r\nmid M_\ell$ 的禁类数为 $\nu_r$，其余为零。对平方自由 $d$ 的计数余项为 $O(2^{\omega(d)})$，水平内合计 $O(X^{1/4+o(1)})$。由梅滕斯乘积，乘回至多 $L^2$ 的对数权后，每个允许类的真配对权至多
$$
 \ll \frac{XS}{M_\ell}\prod_{q\mid M_\ell}(1-\nu_q/q)^{-1}
       +O(X^{1/4+o(1)}).
$$
这里截断奇异级数的尾部倒数一致有界，因为 $r\nmid t$ 的因子为 $1-O(r^{-2})$，$r\mid t$ 的因子大于 1。固定 $h$ 时，充分大尺度上真素数都大于 $M_\ell$，总类数至多为 $L^{O_h(1)}$。乘以命中类数 $\rho_\ell M_\ell\prod_{q\mid M_\ell}(1-\nu_q/q)$ 后求和。高次幂最多被多扣 $\pi(K)$ 次，得式（3）。故对任意固定 $\eta>0$，可先选定 $h$，使 $P-F\le\eta XS$ 对充分大 $X$ 成立。这是绝对损失界，若 $P$ 很小仍可能全部误删。

**若允许稍大的模数。** 对任意固定 $A>0$，取
$$
 h=\left\lceil\frac{(A+4)\log L}{\log(12/7)}\right\rceil.
$$
此时各 $M_\ell\le\exp(O_A((\log L)^2))=X^{o(1)}$，可不用筛法。包括零类在内，每端模 $q$ 命中的比例为 $(1+(q-1)/\ell)/q\le7/(6\ell)$。每个剩余类在窗口内至多有 $X/M_\ell+1$ 个整数。直接对所有位置计数，有
$$
 0\le P-F\le\sum_{\ell\le K}B_\ell
 \le 2L^2\sum_{\ell\le K}(X+M_\ell)(7/(6\ell))^h
 \ll_A X/L^{A+2}.
$$
这也说明局限。若想保留任意固定对数精度，可以加大 $h$，但原先直接舍去高次幂的 $O(\sqrt X L^2)$ 已小于这个误差。式（1）的价值只在于能否**独立证明带符号和严格为正**。

### 只用一个固定周期

固定 $h=8$ 和整数 $Y\ge2$，令 $r$ 为大于 $Y$ 的最小素数。若希望权重非负，可改用
$$
 V_Y(n)=\prod_{\ell\le Y}(1-E_\ell(n)).
$$
这次要用共同周期。模数固定，指定和的允许类仍随目标变化。由式（2），在共同模数的允许类中，至少 $95.6\%$ 保留。若 $V_Y=1$ 且有一端是高次素数幂，则其指数没有不超过 $Y$ 的素因子，因而至少为 $r$。这样的幂不超过 $X^{1/r}+O(LX^{1/(r+1)})$ 个。因此
$$
 0\le\sum_n V_Y(n)\Lambda(n)\Lambda(m)
 -\sum_{n,m\ \mathrm{均为素数}}V_Y(n)\log n\log m
 \ll_Y X^{1/r} L^2.
$$
**小模数实例。** 取 $Y=7$，还可以牺牲一部分允许类，改为四个指数共用一枚素数 $421$。因 $420$ 被 $2,3,5,7$ 整除，取
$$
 U=\{a\in(\mathbb Z/421\mathbb Z)^\times:
 a^{420/\ell}\ne1\ \text{对每个 }\ell=2,3,5,7\},\qquad
 V(n)=\mathbf1_U(n\bmod421)\mathbf1_U(m\bmod421).
$$
同一证明给出 $O(X^{1/11}L^2)$ 的剩余误差。此处不再有 $95.6\%$ 的保留保证。$|U|=96$，差 2 有 22 个起点类，指定和遍历全部 421 个余数时，有序剩余类对数最少 9 个，最多 96 个。以下直接枚举幂像，独立于上面的模幂判据。

~~~python
from collections import Counter

U = set(range(421))
for exponent in (2, 3, 5, 7):
    U -= {pow(a, exponent, 421) for a in range(421)}
counts = Counter((a + b) % 421 for a in U for b in U)
assert len(U) == 96 and sum((a + 2) % 421 in U for a in U) == 22
assert (len(counts), min(counts.values()), max(counts.values())) == (421, 9, 96)
~~~

换成 $211$ 也能排除这四类幂，但 $-1$ 是二次非剩余，故和为 $0\bmod211$ 时不可能两端都是二次非剩余。模 421 避免了这项局部障碍。仍须证明真配对落入所保留的类，误差改进不能用于原来的 $B$。

对孪生素数，令 $m=n+2$ 并撤去窗口。若孪生素数有限，按二倍区间使用上界，
$$
 D_Y(s)=\sum_{n\ge1} V_Y(n)\Lambda(n)\Lambda(n+2)n^{-s}
$$
在 $\operatorname{Re}s>1/r$ 绝对收敛且全纯。相比[未过滤级数的 $1/2$ 界](../parity_route_audit.md#解析奇性的反例检验)，现在只须在这个更大的半平面内为**同一个固定 $Y$ 的级数**证明一处不可去奇性。尚无这样的证明。改变 $Y$ 就改变了级数，不能让 $Y$ 趋于无穷来断言原级数的全纯范围。

后续的[受限表示研究](restricted_pairs.md)直接计真素数，给出几乎所有偶数上的正性以及指定差 2 时共用素数的局部限制。

## 3. 零配对会迫使哪种偏差

固定 $h=8$。令 $D_\ell=B_\ell-\rho_\ell B$。由式（1）、（2），
$$
 P=0,\ B>0\quad\Longrightarrow\quad
 \sum_{\ell\le K}D_\ell\ge(1-\sum_{\ell\le K}\rho_\ell)B>0.956B.
$$
因此若能独立证明 $B>0$ 且 $\sum_\ell D_\ell\le0.95B$，便有 $P>0.006B$。若 $B=0$，所有测试也为零。对差 2 需要在无界尺度上排除这两种情况，指定和需要对每个充分大的偶数排除，再核实有限范围。中央窗口无表示不等于全局无表示。

**只控制一端能否给出这个界？** 对 $M=M_\ell$，把第二端换成只记录模 $M$ 互素性的权 $g_M(m)=M\mathbf1_{(m,M)=1}/\varphi(M)$。则对任意固定 $A>0$，
$$
 \sum_{\ell\le K}\left|\sum_n
 \Lambda(n)g_{M_\ell}(m)(E_\ell(n)-\rho_\ell)\right|\ll_A X/L^A.
$$
确实，按 $n\bmod M$ 分组。[Siegel–Walfisz 定理](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)在每个既约类给出相同主项，$g_M$ 排除另一端的禁类，允许类上的中心化权恰好求和为零。非既约类只涉及底数整除 $M$ 的素数幂。模数、总类数和权重至多为 $L$ 的固定次幂，可预留误差精度。

留下的部分为
$$
 \sum_{\ell\le K}\sum_n \Lambda(n)
 \big(\Lambda(m)-g_{M_\ell}(m)\big)(E_\ell(n)-\rho_\ell).
$$
仍缺这个双端和的单侧上界，且当 $B$ 仅有平方根量级或更小时，上面的 $X/L^A$ 也不能当作 $o(B)$。后续若只改进单端分布或继续增加测试素数，仍无法排除 $B=0$。保留这个检验，暂停单独优化幂剩余筛选。

**有限复算。** 按底数枚举窗口内的素数幂，用模幂独立计算式（1）。$X=24,26,\ldots,600$ 的两题共 578 组，含高次幂的 1163 个有序配对（跨窗口重复计）均有 $W\le0$。另取 $X=44$、指定和 44，窗口内 $P=0$，$B\approx15.70$，$F\approx-6.23$，可见重复扣减确实存在。

| $X=900000$ | 真配对数 | 含高次幂的配对数 | $W\le0$ 的真配对数 | $B$ | $F$ | $P$ |
|---|---:|---:|---:|---:|---:|---:|
| 差 2 | 2337 | 16 | 14 | 395718.14 | 392117.77 | 394494.79 |
| 和 900000 | 6260 | 30 | 36 | 1059729.04 | 1051274.42 | 1057356.84 |

表中后三列为对数加权和。有限样本不验证渐近估计或所需的偏差上界。
