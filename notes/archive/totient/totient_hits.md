# 欧拉函数与配对中恰好一个大公因子

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [原稿第 9.2 节](../twin_prime_research.md#92-原有代数思路中的两个可保留事实) · [续稿的多次命中](totient_multiple.md) · [有限校验](../../../checks/check_unified_pairs.py)

**研究推导，待独立复核。** 原稿要求素数 $d\mid q-1$ 大于 $\sqrt q$。这里把门槛降到 $c\log X$，在精确差与指定和上计算合数通过的次数。计算给出了恰好命中一个因子的渐近式，至少命中两个因子的下界仍缺失。

## 1. 可以独立计算哪一类

设 $q\in(X/3,2X/3]$，只取 $p$ 为素数的位置。差侧 $p=q-2,\ t=2$，和侧 $p=N-q,\ X=t=N$，$N$ 为偶数。和侧按有序对计数。写 $L=\log X,\ l=\log L,\ H=X/3,\ W=H/L^2$。此处 $W$ 不含奇异级数。固定 $c>0$，记
$$
 K_c(q)=\#\{d>cL:\ d\text{ 素},\ d\mid\gcd(q-1,\varphi(q))\},\qquad
 A_c(t)=Ll\sum_{\substack{d>cL\\d\text{ 素},\ d\nmid t-1}}\frac1{(d-1)^2}.
$$
$K_c$ 只数不同素数。令 $M_1,M_{\ge2}$ 分别计 $K_c=1,\ K_c\ge2$ 的位置，$T$ 计 $q$ 也为素数的位置。本稿推导为
$$
 \boxed{M_1=(A_c(t)+o(1))W,\qquad M_{\ge2}=T+o(W).} \tag{1}
$$
误差对和侧所有充分大的偶数一致。差侧 $A_c(2)=1/c+o(1)$。和侧两端界均可逼近，
$$
 \frac1{c+1}-o(1)\le A_c(N)\le\frac1c+o(1). \tag{2}
$$
例如 $c=1$ 时，差侧即使没有新孪生对，恰好一次命中的位置仍有约 $W$ 个。要用总命中数 $M_1+M_{\ge2}$ 推出正比例的真配对，需证明它比 $A_c(t)W$ 多出固定正比例的 $W$。

## 2. 合数命中的主要来源

以下 $d,e,r,s$ 都取素数。因为 $d\mid q-1$，所以 $d\nmid q$。由欧拉函数的乘积式，合数 $q$ 命中 $d$ 当且仅当
$$
 q=rh,\quad h>1,\quad r\equiv h\equiv1\pmod d . \tag{3}
$$
这允许 $r\mid h$。精确配对还要求 $d\nmid t-1$，否则 $d\mid p$。在式（3）中 $d\le\sqrt q<p$，故不能有 $p=d$。在 $r<p$ 时同理要求 $r\nmid t$。

**先删大模数。** 对 $d>L^4$，连 $p,r$ 的素性也放宽。写 $r=1+id,\ h=1+jd$，则 $ij\le X/d^2$。按 $i$ 求和，再对 $d$ 求和，至多 $O(XL/L^4)=o(W)$ 个分解。

**小素因子。** 先计 $cL<d\le L^4,\ r\le X^{1/10}$ 的 $(d,r)$ 出现次数。给定 $r\equiv1\bmod d$，要求 $q\equiv0\bmod r,\ q\equiv1\bmod d$，在 $p$ 上恰给出模 $dr$ 的一条剩余类。它既约当且仅当 $d\nmid t-1,\ r\nmid t$。模数 $dr$ 由大小顺序唯一拆分，且小于 $X^{1/5}$。由 [Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)对素数计数的形式，总次数为
$$
 (1+O(1/L))\frac HL
 \sum_{\substack{cL<d\le L^4\\d\nmid t-1}}\frac1{d-1}
 \sum_{\substack{r\le X^{1/10}\\r\equiv1\bmod d\\ r\nmid t}}\frac1{r-1}
 +o(W). \tag{4}
$$
使用区间两个端点的误差界，目标余类可随 $N$ 和模数而变。去掉内和的 $r\nmid t$ 限制，双和所增至多
$$
 \ll_c \sum_{\substack{r\mid t\\r>cL}}\frac{\log r}{rL l}
 \ll_c \frac1{L l},
$$
因为每个 $r-1$ 大于 $cL$ 的不同素因子至多 $O_c(\log r/l)$ 个，且 $\sum_{r\mid t}\log r\le L$。

对 $cL<d\le L^4$ 一致有
$$
 \sum_{\substack{r\le X^{1/10}\\r\equiv1\bmod d}}\frac1{r-1}
 =(1+o(1))\frac l{d-1}. \tag{5}
$$
固定任意小的 $\eta>0$。从 $\exp(L^\eta)$ 到 $X^{1/10}$ 用 [Siegel–Walfisz 定理](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)和分部求和，因 $d\le(\log r)^{4/\eta}$，得到 $((1-\eta)l+O_\eta(1))/(d-1)$。较小部分从 $2d$ 起用 [Brun–Titchmarsh 不等式](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=3)对 $1/(u\log(u/d))$ 积分，上界为 $O((1+\eta l)/(d-1))$，起点以前直接计数。再令 $\eta\downarrow0$。同一上界给出对 $cL<k\le L^8$ 的粗界 $\sum_{r\le X,\ r\equiv1\bmod k}1/(r-1)\ll l/\varphi(k)$。

由素数定理与分部求和，$\sum_{d>y}(d-1)^{-2}\sim1/(y\log y)$，故式（4）为 $(A_c(t)+o(1))W$。这也给出式（2）的上界。对下界，$N-1$ 的素因子总对数不超过 $L$。对任意固定 $\epsilon>0$，区间 $(cL,(c+1+\epsilon)L]$ 的素数总对数超过 $L$，故最多只能删掉少于该区间素数个数的项。删最小的素数损失最大，用余下的尾和再令 $\epsilon\downarrow0$。取 $N-1=3^j$ 达到上端极限。取 $N-1$ 为 $(cy,(c+1)y]$ 内所有素数的乘积，$y\to\infty$ 时 $L\sim y$，达到下端极限。

## 3. 重复计数和较大素因子

**小因子的重合。** 在式（4）的范围内，两个不同见证 $(d,r),(e,s)$ 同时出现时，$\{d,e\}$ 与 $\{r,s\}$ 不相交。对不同模因子的乘积用 Brun–Titchmarsh，模数至多 $L^8X^{1/5}$。非既约时无项。除去公因子 $O(X/L)$ 后，三种情形由式（5）及其粗界给出下表。表内 $d,e$ 均在 $(cL,L^4]$，以 $d$ 代替 $d-1$ 只影响隐常数。

| 情形 | 求和上界 |
|---|---|
| $d=e,\ r\ne s$ | $\displaystyle l^2\sum_d d^{-3}$ |
| $d\ne e,\ r=s$，此时 $r\equiv1\bmod de$ | $\displaystyle l\big(\sum_d d^{-2}\big)^2$ |
| $d\ne e,\ r\ne s$ | $\displaystyle l^2\big(\sum_d d^{-2}\big)^2$ |

三项均为 $o(1/L)$，故重复的损失为 $o(W)$。这一步同时控制一个 $d$ 对应多个 $r$ 和一个 $q$ 命中多个 $d$。

**中段。** 令 $\delta=l^{-3}$。在 $X^{1/10}<r\le X^{1-\delta}$，对模 $dr$ 的 $p$ 用 Brun–Titchmarsh，得 $O(X/(dr\log(X/r)))$，因为 $\delta L\gg\log d$ 且 $\log d=o(\delta L)$。按 $2^{-j-1}<1-(\log r)/L\le2^{-j}$ 分段，共 $O(\log l)$ 段。每段对 $r\equiv1\bmod d$ 再用 Brun–Titchmarsh 和分部求和，$\sum 1/r\ll(2^{-j}+1/L)/d\ll2^{-j}/d$。恰能抵消分母 $\log(X/r)$ 产生的 $2^j$。总数
$$
 \ll_c\frac{X\log l}{L}\sum_{d>cL}d^{-2}\ll_c W\frac{\log l}l=o(W).
$$

**最后一段所用的上筛。** 下面两处用到 $k=2,3$ 个一次式同时为素数的粗界。设变量区间长 $B\ge X^{1/2}$，所计素数均大于 $X^{1/10}$。除整除某个 $1\le |D|\le X^{O(1)}$ 的素数外，一次式的乘积模每个素数恰有 $k$ 个根。则计数为
$$
 \ll \frac{B}{L^k}\prod_{u\mid D,\ u\ {\rm prime},\ u>k}(1-k/u)^{-1}. \tag{6}
$$
这里可把 $u\le k$ 都并入 $D$。简证如下。只筛不整除 $D$ 的素数 $u\le z=X^\alpha$，取足够小的固定 $\alpha$。用 [Selberg 上筛定理 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=1)，除数截到 $Z=X^{1/20}$。分母为平方自由 $a\le Z$ 上的 $\prod_{u\mid a}k/(u-k)$ 之和，素因子限于所筛集合。不截断时为 $\prod_u(1-k/u)^{-1}$，按这些权归一化后 $\log a$ 的期望为 $\sum_u k\log u/u\le k\log z+O(1)$。令其小于 $(\log Z)/2$，至少保留一半。每个模数的取整误差至多为 $k^{\omega(a)}$，筛系数绝对值至多 $\prod_{u\mid a}(1-k/u)^{-1}\le a^{o(1)}$（允许固定常数），双和误差 $\ll Z^{2+o(1)}$。由 Mertens 乘积得到式（6）。

**大端。** 当 $r>X^{1-\delta}$ 时，$1<h\le X^\delta$。固定 $h\equiv1\bmod d$，写 $r=1+dj$，对 $r$ 与 $p=hr-2$ 或 $N-hr$ 用式（6）。除整除 $2dht$ 的素数外两个根相异。坏素数的乘积损失为 $O(l^2)$，因为 $u\le L$ 可用 Mertens 乘积，$u>L$ 的坏素数至多 $O(L/l)$ 个。每组 $h,d$ 计数 $\ll Xl^2/(hdL^2)$。对 $h=1+id,\ i\ge1$ 直接求和有 $\sum 1/h\ll\delta L/d$，故大端合计
$$
 \ll_c W l^2\delta L\sum_{d>cL}d^{-2}\ll_c W l\delta=o(W).
$$

至此，合数中恰好一次命中的数量为 $(A_c(t)+o(1))W$，至少两次命中的数量为 $o(W)$。整个计算没有使用 $T$ 的下界。

## 4. 真配对漏掉多少

若 $q$ 为素数，则 $K_c$ 就是 $q-1$ 中大于 $cL$ 的不同素因子数。写 $q-1=ab$，$a$ 是其中所有不超过 $cL$ 的素因子的完整幂次之积。先去掉 $a>X^{1/10}$ 的位置。即使不要求 $p,q$ 为素数，这些位置也至多
$$
 X\sum_{\substack{a>X^{1/10}\\P^+(a)\le cL}}\frac1a
 \le X^{19/20}\prod_{u\le cL,\ u\ {\rm prime}}(1-u^{-1/2})^{-1}
 \le X^{19/20}\exp(O_c(\sqrt L))=o(W).
$$
余下 $b\gg X^{9/10}$，若命中不足两次则 $b=r^j$。$j\ge2$ 时按 $a,r,j$ 计至多 $O(X^{1/10}\sqrt X L)$ 项。$j=1$ 时要求
$$
 r,\qquad ar+1,\qquad ar-1\ \text{或}\ N-1-ar
$$
三个数均素。坏素数都整除 $6at(t-1)$，故式（6）给出 $O(Xl^3/(aL^3))$。所有允许的 $a$ 的倒数和由 Mertens 乘积至多 $O_c(l)$，合计 $\ll_c Xl^4/L^3=o(W)$。结合第 3 节即得式（1）。

**适用边界。** 以 $c=1$ 为例，对差 2 独立证明 $M_1+M_{\ge2}\ge(1+\eta)W$ 在无界尺度上成立即可，$\eta>0$ 固定。对和侧需在每个充分大的偶数上超过对应 $A_1(N)$。只算不同门槛间的差会把 $T$ 一起消掉。下一步只值得尝试能直接给出多因子命中下界的输入。若展开 $\varphi(q)$ 后仍只计 $r<q$ 的见证，第 3 节已说明它们合起来贡献的多次命中为 $o(W)$。若让 $r=q$ 并预设其数量，则已经用到了待证的素数配对。

**有限核对。** [脚本](../../../checks/check_unified_pairs.py)固定 $d>10$，用莫比乌斯反演计算 $\varphi(q)$，另枚举式（3）的因子，对素数也允许 $h=1$。每个位置比较两种方法得到的素数集合。表中每格按 $0,1,\ge2$ 次命中排列。

| 窗口 | $q$ 合数 | $q$ 素数 |
|---|---:|---:|
| 差 2，$X=50000$ | 1384，35，0 | 8，142，72 |
| 和 $50000$ | 1334，37，0 | 12，172，86 |
| 和 $46190$ | 1243，5，0 | 10，237，25 |

$46190-1=11\cdot13\cdot17\cdot19$，这四个素数都无法命中。表中的零不能当作逐点结论。例如 $q=1013^2$，$q-2=1026167$ 为素数，而 $\gcd(q-1,\varphi(q))=1012=4\cdot11\cdot23$。有限核对不验证渐近式。
