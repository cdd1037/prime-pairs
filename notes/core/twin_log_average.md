# 固定差 2 的对数平均能保留哪些符号信息

[研究总纲](../../RESEARCH.md) · [两组筛权](../archive/signs/twin_sifted_composites.md#4-只留下一个单向上界) · [合数对公式](composite_weight_floor.md#3-回到差-2-的正负贡献)

**结论。** 在连续的二倍窗口中平均，可以把单个窗口的充分条件改成平均条件。仅要求乘法性、与莫比乌斯函数在素数上相差很少、以及固定仿射式的对数平均抵消，仍不能推出这个条件。下面构造同一个乘法函数，在所有充分大的窗口中都达不到所需上界。保留真实素数、精确差 2、两组筛权和平方自由支撑，只改变部分素数上的符号。

这限定了能从哪些输入推理。真实莫比乌斯函数在每个素数上都取 $-1$，构造不满足这条恒等式。下文沿用前稿的解析估计，推导待独立复核。

## 1. 跨尺度需要怎样的精度

沿用[筛后两组和](../archive/signs/twin_sifted_composites.md#1-两端的系数)的记号。取 $X/2<m\le X-2,\ n=m+2$，$T(X)$ 为孪生对数。令
$$
 L=\log X,\quad l=\log L,\quad Y=\exp(L/l^2),\quad R(v)=\mathbf1_{P^-(v)>Y},
 \qquad V(X)=\frac{(X/2-2)\mathfrak S(2)}{L^2}.
$$
$P^-$ 为最小素因子，$\mathfrak S(2)$ 是差 2 的奇异级数。两行分别固定一端的类型，另一端记为 $v$。

| 行 | 固定条件 | $v$ |
|---|---|---|
| $P$ | $m$ 为素数 | $n$ |
| $G$ | $n=rsq$，三个因子均素，$X^{0.1}<r\le X^{1/3}<s\le q$ | $m$ |

对平方自由的 $d\le X^{0.49}$ 且 $R(d)=1$，包括 $d=1$，定义
$$
 M_{i,g}(d)=\sum_{i,\ d\mid v} R(v)g(v),\qquad
 H_g(X)=\sum_{i,d}a_i(d)M_{i,g}(d).
$$
用[前稿第 4 节的系数](../archive/signs/twin_sifted_composites.md#4-只留下一个单向上界)，有 $a_P(1)=1$，$|a_i(d)|\le1$。此处直接用筛后的和，$H_\mu=\mathcal H+o(V)$。不对其他 $g$ 套用前稿的长项替换公式。由前稿的换位不等式和普通主项估计，
$$
 2T(X)\ge(0.077+o(1))V(X)-H_\mu(X). \tag{1}
$$

取 $X_j=2^j$，记 $\langle F\rangle_{J,K}=K^{-1}\sum_{j=J}^{J+K-1}F(X_j)$。在某列 $J,K\to\infty$ 上，若
$$
 \left\langle H_\mu/V\right\rangle_{J,K}\le 0.07+o(1),
 \qquad\text{则}\qquad
 \left\langle T/V\right\rangle_{J,K}\ge 0.0035+o(1). \tag{2}
$$
误差对任意这样的 $K$ 都趋零，因其受 $j\ge J$ 上的尾部上确界控制。每个窗口独立按 $V(X_j)$ 归一化，式（2）保证存在无界的好窗口。反过来，稀疏的好窗口不保证长段平均也好。平均条件本身仍待证明。

这个平均给每个二倍窗口相同权重，窗口内一个位置的权重与 $(\log m)^2/m$ 同阶，另有随窗口变化的筛权。普通对数平均只给 $1/m$。仅看真孪生位置，由[两线性式上筛](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)有
$$
 \sum_{j\ge J}\ \sum_{\substack{2^{j-1}<p\le 2^j-2\\p,p+2\ {\rm prime}}}\frac1p
 \ll\sum_{j\ge J}j^{-2}\ll 1/J.
$$
即使把这些位置上的符号逐个翻转，普通对数平均也几乎看不见。下面检验强制符号来自乘法函数后，这个问题是否仍在。

## 2. 一个固定的乘法函数

任取固定 $R_0\ge100$，选素数集
$$
 \mathcal S=\{r>R_0:\ r\text{ 素},\ P^-(r-2)>r^{1/8}\}.
$$
定义完全乘法函数 $\xi$，在 $\mathcal S$ 上取 $-1$，其余素数取 $1$。令 $\widetilde\lambda=\lambda\xi,\ \widetilde\mu=\mu\xi$。前者完全乘法，后者乘法且仍在含平方因子的数上为零。只用 $r-2$ 的粗筛条件定义 $\mathcal S$，不需要先知道孪生对是否无穷。

在 $(B,2B]$ 中，两式 $r,r-2$ 都避开小于 $B^{1/8}$ 的奇素数，二维上筛给出 $O(B/\log^2 B)$。这个集合也有同阶下界。先固定 $r$ 为素数，再对 $r-2$ 筛到 $(2B)^{1/8}$，水平取 $B^{3/8}$。由 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)和[线性下筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，筛参数趋于 3，下筛函数严格为正。端点取严格不等号至多改变一个筛素数的倍数，损失 $O(B^{7/8})$。分段求和得
$$
 \sum_{\substack{r\in\mathcal S\\r>Z}}\frac1r\ll\frac1{\log Z}. \tag{3}
$$
所以可取 $R_0$ 很大，让改动素数的倒数和任意小，并保留任意指定的有限段。

对固定整数 $a,c>0$ 和 $b,d$ 满足 $ad-bc\ne0$，取 $g_1$ 为上述任一修改后的函数，$g_2$ 为任意模长不超过 1 的乘法函数。由 [Tao 的对数平均 Elliott 定理，推论 1.5](https://arxiv.org/pdf/1509.05422#page=5)，当 $1\le\omega(x)\le x,\ \omega(x)\to\infty$ 时，
$$
 \sum_{x/\omega(x)<k\le x}\frac{g_1(ak+b)g_2(ck+d)}k=o(\log\omega(x)). \tag{4}
$$
只取两式为正的项。确实，原来的 $\lambda,\mu$ 在素数处同取 $-1$，满足该推论的非拟态条件。对任意狄利克雷特征 $\chi$ 和实频率 $t$，条件中的和 $\sum_{r\le x}(1-\Re(g_1(r)\chi(r)r^{-it}))/r$（$r$ 为素数）改变至多 $2\sum_{\mathcal S}1/r$，不影响发散。式（4）包括差恰为 2 的自相关，不含第 1 节随 $X$ 变化的筛选。

## 3. 素数端恰好多出两倍孪生对数

记 $\Delta_i(d)=M_{i,\widetilde\mu}(d)-M_{i,\mu}(d)$。对所有充分大的 $X$ 有
$$
 \sum_{i,d}\left|\Delta_i(d)-2T(X)\mathbf1_{i=P,\ d=1}\right|
 \ll \frac{Xl^8}{L^3}=o(V). \tag{5}
$$

**当 $v$ 是素数。** 因 $v>X/2$，只可能有 $d=1$。$P$ 行中 $v-2$ 为素数，故 $v\in\mathcal S$，每个真孪生位置增加 2。$G$ 行中 $v+2$ 的三个因子都超过 3。若 $v\in\mathcal S$，则 $v-2$ 也没有因子 3，但 $v-2,v,v+2$ 必有一个是 3 的倍数，矛盾。这部分完全不变。

**当 $v$ 是合数。** 只需计入 $r\mid v,\ r\in\mathcal S$ 的位置，允许重复上界。两行均要求 $v$ 和 $v\pm2$ 没有不超过 $Y$ 的素因子，因为最终 $Y<X^{0.1}$。写 $v=rs$，则 $Y<r\le X/Y$，$s>Y$。对给定 $v$，所有模数合计改变量至多
$$
 2\tau(v)\le4\tau(s)\le8\sum_{\substack{e\mid s\\ e\le\sqrt{s}}}1 .
$$
这里 $\tau$ 为约数个数。固定 $r,e$，写 $s=ek,\ K=X/(re)$。因 $e\le\sqrt{X/r}$，有 $K\ge\sqrt{X/r}\ge\sqrt Y$。对 $k$ 与 $rek\pm2$ 用两线性式上筛。每个奇素数 $\le Y^{1/100}$ 都排除两个不同剩余类，因为 $re$ 没有这样的小素因子。故可选 $k$ 的个数一致地为 $O(K/\log^2Y)$。例如取水平 $K^{1/2}$，筛参数至少 25，取整误差 $O(\sqrt K(\log K)^5)$ 可吸收。

由梅滕斯乘积，
$$
 \sum_{\substack{e\le X\\R(e)=1}}\frac1e
 \le \prod_{Y<q\le X,\ q\ {\rm prime}}(1-1/q)^{-1}
 \ll L/\log Y=l^2 .
$$
再用式（3），合数端总损失至多
$$
 \ll \frac{X}{\log^2Y}
 \sum_{\substack{r>Y\\r\in\mathcal S}}\frac1r
 \sum_{\substack{e\le X\\R(e)=1}}\frac1e
 \ll\frac{Xl^2}{\log^3Y}.
$$
这就得到式（5）。此步只用真实整数上的上筛，与式（1）的主项常数无关。

## 4. 平均不能排除这个对照

由式（5）和 $a_P(1)=1$，
$$
 H_{\widetilde\mu}(X)=H_\mu(X)+2T(X)+o(V).
$$
代入真实 $\mu$ 的式（1）得到
$$
 \boxed{\displaystyle
 \left\langle H_{\widetilde\mu}/V\right\rangle_{J,K}
 \ge 0.077-o(1)}
$$
对任意 $K\ge1$ 一致成立。甚至把等权平均改成尾部窗口上的任意非负加权平均，也不能降到 $0.07$。这里没有假定 $T$ 已有正下界，也没有把式（1）用于修改后的符号。

还有一个区别可以定量检验。模数 $d>1$ 的**未中心化**变化合计只有 $o(V)$。若先从每项减去模数 1 的对应份额，结果就不同。取 $\mathcal D$ 为素因子均在 $(Y,X^{0.1}]$、$1<d\le X^{0.49}$ 的平方自由数，令 $W=\sum_{d\in\mathcal D}1/\varphi(d)$。由式（5）和三角不等式，
$$
 \sum_{d\in\mathcal D}
 \left|\Delta_P(d)-\frac{\Delta_P(1)}{\varphi(d)}\right|
 =2T(X)W+O(Xl^{10}/L^3),\qquad W\asymp l^2. \tag{6}
$$
放开乘积上限并计入 1，欧拉乘积为 $\prod_{Y<r\le X^{0.1}}(1-1/r)^{-1}\asymp l^2$，其中 $r$ 为素数。按该权归一化后，各素数以概率 $1/r$ 独立入选，$\log d$ 的期望为 $(0.1+o(1))L$。由马尔可夫不等式截到 $0.49L$ 后仍保留固定比例，去掉 1 不影响量级。

式（6）显示，中心化会把模数 1 处的信息带回其他模数。若 $T\asymp V$，两种符号的中心化差距会达到 $Vl^2$。若 $T=0$，则没有这项增量。因此不能将式（6）当成独立下界，也不能把式（5）误读成对照函数通过了[未预筛的中心化检验](../archive/signs/twin_factor_threshold.md#1-放宽所需的误差精度)。

## 5. 先用真实的除数恒等式

令 $w_i(v)=R(v)\sum_{d\mid v}a_i(d)$，系数在原模数范围外取零。沿用两行的固定条件，记
$$
 U=\sum_{i,v}w_i(v),\qquad
 D_g=\sum_{i,v}w_i(v)\sum_{\substack{e\mid v\\1<e<v}}g(e).
$$
内和只在合数 $v$ 上非空。因 $v>1$，真实的 $\mu$ 满足 $\sum_{e\mid v}\mu(e)=0$。先做这一步再平均，有
$$
 H_\mu=-U-D_\mu,\qquad 2T\ge 2U+D_\mu+o(V).
$$
第二式保留了[前稿式（4）](../archive/signs/twin_sifted_composites.md#4-只留下一个单向上界)的普通主项 $U$。由 $U\ge(0.077+o(1))V$，若能独立证明
$$
 \left\langle D_\mu/V\right\rangle_{J,K}\ge -0.147-o(1), \tag{7}
$$
就有式（2）的孪生对数下界。这里 $0.147=2\times0.077-2\times0.0035$。

**改号对真因子和的影响是低阶的。** 有
$$
 |D_{\widetilde\mu}-D_\mu|\ll Xl^{12}/L^3=o(V).
$$
确实，素数端的内和恒为零。沿用第 3 节的 $v=rs$，筛权和真因子求和合计至多引入 $O(\tau(s)^2)$ 的重数。逐素数幂比较 $(h+1)^2\le\binom{h+3}{3}$，故可用有序四因子分解数作上界。把其中最大的因子放在最后，至多损失因子 4。写 $s=e_1e_2e_3 k$，则 $e_1e_2e_3\le (X/r)^{3/4}$，筛 $k$ 的区间尺度至少为 $Y^{1/4}$。仍筛到 $Y^{1/100}$，水平取区间尺度的平方根，筛参数至少为 $12.5$。三个 $e_j$ 的倒数和各付 $O(l^2)$，再乘 $O(X/\log^3Y)$ 即得。

因此式（7）中换用 $D_{\widetilde\mu}$ 不改变所需精度。第 4 节的对照无法排除这条估计，因为不能对 $\widetilde\mu$ 使用同一逐点恒等式。例如在 $r\in\mathcal S$ 上，$\sum_{e\mid r}\widetilde\mu(e)=2$。代价是要在 $e$ 与 $v/e$ 都可能很大的区域内处理带符号的因子分解。若直接把内和重新合为 $-1-\mu(v)$，就回到原问题。这里没有得到式（7），也没有证明它比原问题容易。

## 6. 有限复算与决定

取 $R_0=100$，为了在小窗口内保留两类样本，复算时把预筛点 $Y$ 固定为 5，其余 $P,G$ 条件不变。对每个平方自由 $v$，从素因子表统计属于 $\mathcal S$ 的因子个数。奇数个时，给每个 $d\mid v,\ d\le X^{0.49}$ 加上 $-2\mu(v)$，否则不加。下表将模数 1 的变化与只统计合数 $v$ 的变化并列。

| $X$ | $T$ | $\Delta_P(1)$ | 其中合数端 | $\Delta_G(1)$ | 其中合数端 |
|---|---:|---:|---:|---:|---:|
| $2^{16}$ | 355 | 18 | −692 | −138 | −138 |
| $2^{17}$ | 666 | 686 | −646 | −144 | −144 |
| $2^{18}$ | 1153 | 1568 | −738 | −150 | −150 |
| $2^{19}$ | 2071 | 3470 | −672 | −106 | −106 |
| $2^{20}$ | 3785 | 6538 | −1032 | −186 | −186 |

五个窗口中，$P$ 行两列相减均为 $2T$，$G$ 行相减均为零。逐个检查 $d>1$，变化都来自合数。另对两行预筛后每个 $v$ 枚举除数，核对真因子和为 $-1-\mu(v)$。固定预筛点的表只检验分解，不能检验式（5）的渐近误差。

**后续。** 暂停单独延长对数平均区间。[真因子和的分解与重算](twin_proper_divisors.md)将式（7）的充分门槛放宽到 $-0.365$，仍缺独立下界。
