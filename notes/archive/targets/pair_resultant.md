# 零配对时的非零整数与大模数余量

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [系数方法的停止条件](exceptional_coefficients.md#6-把试除加深到固定次幂)　2026 年 12 月 13 日

**本轮结论。** 若窗口内没有素数对，可以构造一个非零整数。将对数除以素数个数的平方后，小模数整除下界仍差约 $3\log\log X$。[第 3 节](#3-大模数要多出多少)给出大模数需要超过的基准。[第 4 节](#4-逐行多项式能否只放大一段重数)说明，对一段同余逐项加重，即使每行自选整系数多项式，也要付出接近整个结式取幂的代价。尚无独立估计越过门槛，推导待复核。

## 1. 一个整数同时记录所有模数

借用 [OpenAI 扩展黎曼猜想预印本引言](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L248-L305)中用范德蒙德行列式集中记录整除条件的办法。这里只用初等行列式恒等式，不假设该稿的结论。

取 $I=(X/3,2X/3)$，$H=X/3$，$L=\log X$，$P$ 为窗内素数集合，$m=|P|\sim H/L$。固定差取 $f(r)=r+2,\ t=2$，指定和取 $X=N$ 为偶数、$f(r)=N-r,\ t=N$。记
$$
 T=\#\{(p,r)\in P^2:p=f(r)\},\qquad
 R=\prod_{p,r\in P}(p-f(r)).
$$
这是两个首一多项式 $\prod_{p\in P}(x-p)$ 和 $\prod_{r\in P}(x-f(r))$ 的结式。将 $P$ 和 $f(P)$ 两列节点拼接，范德蒙德行列式的绝对值等于两列各自行列式的绝对值乘 $|R|$。两列各自无重复。**假设 $T=0$ 就保证 $R$ 是非零整数。** 指定和的计数有序，中央窗口无表示是全局反例的必要条件。

令 $R_*$ 为略去零因子后各绝对值的乘积。记 $\Lambda$ 为冯·曼戈尔特函数，$\psi(u)=\sum_{d\le u}\Lambda(d)$。对每个 $d$ 只统计同余，
$$
 A_d(b)=\#\{p\in P:p\equiv b\bmod d\},\qquad
 C_d=\sum_{b\bmod d}A_d(b)A_d(f(b)).
$$
每对相等节点对每个 $C_d$ 都贡献 1。由非零差绝对值不超过 $H+2$ 和素因子分解，精确地有
$$
 \log R_*=\sum_{d\le H+2}\Lambda(d)(C_d-T). \tag{1}
$$
所以 $T=0$ 时任何部分和 $\sum\Lambda(d)C_d$ 都是 $\log|R|$ 的下界。即便 $T>0$，式（1）仍可用于核对。

## 2. 大小上界与小模数贡献

**整数的大小。** 两列节点缩放到单位区间后都趋于均匀分布，平移 2 的端点差异趋零。于是
$$
 \frac{\log R_*}{m^2}=\log H+\int_0^1\!\int_0^1\log|u-v|\,du\,dv+o(1)
 =\log H-\frac32+o(1). \tag{2}
$$
为控制对角线附近，先将 $\log(|p-f(r)|/H)$ 在距离 $\delta H$ 处截断。由带任意对数精度误差的素数定理，每个 $r$ 周围距离 $h\ge H/L^3$ 内的素数至多 $O(h/L)$ 个。按距离二等分直到 $H/L^3$，截断损失除以 $m^2$ 后为 $O(\delta(1+|\log\delta|))$。更近的非零差用整数个数界，损失 $O(L(H/L^3+1)/m)=o(1)$。删去至多 $m$ 个零因子对主项影响 $O(L/m)$。最后令 $\delta\downarrow0$。

**模数到 $D=H/L^3$。** 记 $\gamma$ 为欧拉常数，定义绝对收敛且一致有界的修正项
$$
 K(t)=\sum_{\ell\mid t}\frac{\log\ell}{(\ell-1)^2}
      -\sum_{\ell\nmid t}\frac{\log\ell}{(\ell-1)^3},
$$
这里及下文 $\ell$ 为素数。两种目标都满足
$$
 \frac1{m^2}\sum_{d\le D}\Lambda(d)C_d
 =\log D-\gamma+K(t)+o(1). \tag{3}
$$
这一步没有假设零配对。

1. 对 $d=\ell^j\le B=L^8$，由 [Siegel–Walfisz 定理](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)可把 $A_d/m$ 换成既约类上的均匀分布，累积误差 $o(1)$。若 $\ell\mid t$，只有一个禁类，否则有两个。故 $C_d/m^2$ 的主项为
   $$
   \frac{\ell^{j-1}(\ell-2+\mathbf1_{\ell\mid t})}{\varphi(\ell^j)^2}.
   $$
   减去 $1/d$，乘 $\log\ell$ 后按 $j$ 求和，恰给出 $K(t)$ 中的相应项。延伸到全部素数幂的尾差一致为 $o(1)$。
2. 对 $d=\ell^j>B,\ j\ge2$，用 $C_d\le m(1+(H+2)/d)$。直到 $H+2$ 的贡献除以 $m^2$ 后都是 $o(1)$。确实，计入 $\log\ell$ 的高次幂计数为 $O(\sqrt u\log^2 u)$，偏和给出总界 $O(\sqrt X L^2/m+L\log^2 B/\sqrt B)$。对应的 $1/d$ 主项也可忽略。
3. 对 $B<\ell\le D$，因 $f$ 置换模 $\ell$ 的剩余类，由柯西不等式和有限傅里叶正交，
   $$
   |C_\ell-m^2/\ell|
   \le\sum_b(A_\ell(b)-m/\ell)^2
   =\frac1\ell\sum_{h=1}^{\ell-1}\left|\sum_{p\in P}e^{2\pi i hp/\ell}\right|^2 .
   $$
   在 $U<\ell\le2U$ 内，频率间距至少 $1/(4U^2)$。[加法大筛](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)给出该段误差乘 $\log\ell$、除以 $m^2$ 后至多 $O(L^2(1/U+U/H))$。按二倍区间求和得 $O(L^2/B+L^2D/H)=o(1)$。

最后用 $\sum_{d\le D}\Lambda(d)/d=\log D-\gamma+o(1)$ 得式（3）。该常数可由素数定理误差保证极限存在，再用 $-\zeta'(1+s)/\zeta(1+s)=1/s-\gamma+O(s)$ 确定。

## 3. 大模数要多出多少

令 $U_0=(H+2)/2$，$\vartheta(u)=\sum_{\ell\le u}\log\ell$。两列均为奇数，所以 $\ell>U_0$ 时没有非零差是 $\ell$ 的倍数。记 $F$ 为式（3）左端，$E$ 为下式（4）左端。将式（1）按模数分组，得到有限尺度的精确等式
$$
 m^2(F+E)=\log R_*+\vartheta(U_0)T
 +T\sum_{\ell^j\le D,\ j\ge2}\log\ell
 -\sum_{D<\ell^j\le H+2,\ j\ge2}(\log\ell)(C_{\ell^j}-T).
$$
末两项除以 $m^2$ 后由第 2 节的高次幂估计和 $T\le m$ 知均为 $o(1)$。代入式（2）、（3）得
$$
 \boxed{
 \frac1{m^2}\sum_{D<\ell\le U_0}(\log\ell)\,C_\ell
 =3\log L-\frac32+\gamma-K(t)
    +\frac{\vartheta(U_0)T}{m^2}+o(1)}. \tag{4}
$$
这里保留 $\vartheta(U_0)$，因为式（3）用的是完整同余计数，已经计入小模数内的相等节点。也可直接将所有模数的 $T$ 项相加，再减去 $\ell>U_0$ 的贡献。

若能独立证明左端至少比 $3\log L-3/2+\gamma-K(t)$ 多固定的 $\eta>0$，则 $T\ge(2\eta+o(1))H/L^2$。固定差只需沿无界尺度，指定和须对全部充分大偶数一致并另核实有限范围。这个条件尚未证明。

**反向检验。** 若只统计有非零差的同余对，把式（4）左端的 $C_\ell$ 换成 $C_\ell-T$，右端仅余基准加 $o(1)$，因为 $\vartheta(D)T/m^2\le O(D/m)=o(1)$。这对任何目标都成立。故即便精确算完所有非零差的贡献，仍得不到所需的固定增量。将整个结式取幂也会同比放大两边。与[参考稿的放大步骤](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L319-L354)相比，尚缺只增强整除下界的独立机制。暂停直接取幂或细分非零差，不能把式（4）当成已获得的素数对下界。

**有限复算。** 取 $X=24,30,\ldots,600$，两种目标共 194 组，按差值和按剩余类两种方式核对式（1）的整数乘积形式。另用子集 $\{31,37,41\}$ 和 $X=90$ 检验非零情形，差 2 与和 90 的 $|R|$ 分别为 $294912$ 和 $80932110336$。子集只检验代数恒等式，不是原窗口的反例。

再对 $X=30000,300000,900000$ 的两种目标用整数卷积计算差值频数，核对本节的精确等式。$X=900000$ 时有 $23101$ 个窗内素数，差 2 和指定和分别有 $2337$ 和 $6260$ 个有序配对。若直接用式（4）省去趋零项，左端减右端主项分别约为 $-0.157$ 和 $-0.155$。这些有限误差不能用作一致的渐近界。

## 4. 逐行多项式能否只放大一段重数

参考稿[引言的辅助数位拆分](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L406-L502)同时考虑局部重数和剩余的秩。其[实际局部估计](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L1136-L1172)作用在按次数分组的张量上，即使单个值在该素数处可逆也能使用。这里检验一个更直接的整数构造，结论只限于下列逐项整除条件。

写 $y=f(r)$，在每一行 $p$ 略去 $y=p$ 的位置。选任意整系数多项式 $F_p(Y)$，允许依赖 $X,p$，次数不限，且所有保留的 $F_p(y)$ 非零。令
$$
 Z=\prod_{p,r\in P,\ f(r)\ne p}|F_p(f(r))|.
$$
只在 $D<\ell\le 2D$ 的素数上要求
$$
 \ell\mid p-y\quad\Longrightarrow\quad \ell^k\mid F_p(y),
 \qquad 1\le k\le X/L^8,\quad k\in\mathbb Z. \tag{5}
$$
**大小下界。** 对两种目标一致有
$$
 \log Z\ \ge\ k\log R_*-O(km^2/L). \tag{6}
$$
取 $F_p(Y)=(Y-p)^k$ 可达到 $k\log R_*$。由第 2 节的加法大筛估计，这一段的非零差原本只贡献 $(\log 2+o(1))m^2$，其中相等节点的扣减至多为 $O(Dm)=o(m^2)$。若 $k\ge2$，仅按式（5）多计的重数带来约 $(k-1)m^2\log 2$，但式（6）要求相对原结式增加约 $(k-1)m^2\log H$ 或更多的对数大小。

### 每行需要多少次同余

令 $S_p=\sum_{D<\ell\le 2D}(\log\ell)\#\{r\in P:\ell\mid p-f(r)\}$，暂含相等节点。对任意 $B_0\subset P$，记 $b=|B_0|$。由正交关系，
$$
 \sum_{p\in B_0} S_p=bm\sum_{D<\ell\le2D}\frac{\log\ell}{\ell}
     +O\left(\frac L D(H+D^2)\sqrt{bm}\right).
$$
主项来自零频率。其余频率的两列指数和分别在 $B_0$ 和 $f(P)$ 上求和，模 $\ell$ 的非零频率系数至多为 $L/D$。由柯西不等式和第 2 节的加法大筛，两列的平方和分别为 $O((H+D^2)b)$、$O((H+D^2)m)$。取 $B_0=\{p:S_p<m/3\}$，主项系数趋于 $\log 2$，故
$$
 b\ll L^2D^2/m\ll m/L^2 .
$$
对其余行，略去相等节点只损失 $O(D)=o(m)$。因 $D^2>H+2$，每个保留位置至多命中一枚这样的素数，且只含其一次幂。故每行至少有 $m/(4L)$ 个命中位置，每枚素数至多占 $1+H/D=1+L^3$ 个位置。

### 有限插值判据

固定一行，在保留位置中取出所有满足 $|F_p(y)|\le V$ 的点，记为 $S$。若正整数 $n$ 满足
$$
 |S|\ge n,\qquad n!>2^n V,\qquad
 \prod_{\substack{D<\ell\le 2D\\\exists y\in S:\ \ell\mid p-y}}\ell
 > V\frac{(2(H+2))^{n-1}}{(n-1)!}, \tag{7}
$$
则 $|F_p(y)|\ge|p-y|^k$ 对 $S$ 中每个点成立。有限情形也可换用任意一组满足 $\ell^2>H+2$ 且符合式（5）的素数。

1. 在任意 $n+1$ 个不同整数点 $y_0<\cdots<y_n$ 上，整系数多项式的插值多项式仍有整系数，因为它是除以首一多项式 $\prod_i(Y-y_i)$ 的余式。若点都在 $S$，由 $|y_i-y_j|\ge |i-j|$ 及拉格朗日公式，$n$ 次项系数的绝对值至多 $V\sum_{i=0}^n1/(i!(n-i)!)=2^nV/n!<1$，故该项为零。固定 $n$ 个点再逐个添加其他点，可得同一个次数 $<n$ 的整系数多项式 $G$ 在 $S$ 上与 $F_p$ 相等。
2. 在这 $n$ 个点上插值，得 $|G(p)|\le V(2(H+2))^{n-1}/(n-1)!$。式（7）左侧每枚素数都整除 $G(p)$，故 $G(p)=0$。除去 $Y-p$ 后仍为整系数多项式，在 $S$ 上的绝对值仍不超过 $V$，每个命中位置所需重数只减少 1。重复 $k$ 次得 $(Y-p)^k\mid G$。各点的商为非零整数，判据得证。

### 从乘积大小推出逐点下界

对于非例外行，若该行对数和已达 $kmL$，就已覆盖原行取 $k$ 次幂的对数大小。否则取 $V=\exp(8kL^2)$、$n=\lceil8kL^2\rceil$。因为每个因子都是非零整数，至多 $m/(8L)$ 个位置超出 $V$。于是 $S$ 至少还有 $m/(8L)$ 个命中位置，式（7）左端的对数至少为
$$
 \frac{m\log D}{8L(1+L^3)}\gg X/L^4 .
$$
右端对数至多 $O(kL^3)=O(X/L^5)$，并且 $n=o(m)$、$n!>2^nV$。判据适用。超出 $V$ 的点已经满足 $|F_p(y)|>|p-y|^k$。故每个非例外行的乘积都至少达到该行原乘积的 $k$ 次幂。至多 $O(m/L^2)$ 个例外行各损失至多 $kmL$，得到式（6）。

**允许挑选素数。** 对所有行共用的任意子集 $\mathcal S\subset(D,2D]$，若 $\sum_{\ell\in\mathcal S}(\log\ell)/\ell\ge c>0$，只在这些素数上要求式（5）也能得到式（6），隐含常数可依赖 $c$。加法大筛对频率子集仍成立。将例外行门槛改为 $cm/2$，扣去相等节点后至少有 $cm/(3L)$ 个命中位置。取 $\log V=6kL^2/c$、$n=\lceil\log V\rceil$，仍有至少 $cm/(6L)$ 个位置可用，其余推导不变。

**有限复算。** 取 $X=30000$，用 $101\le\ell\le1000$ 的素数检验式（7）。在额外的逐点限制 $V=(H+2)^k$ 下，$k=1,2,3,4$ 分别可取 $n=11,16,20,24$。对两题各 1033 行，用全部非零差位置计算左端，每行均通过。该样本只检验有限判据，没有检验渐近重数范围。

**停止条件。** 暂停逐行整系数多项式的统一加重。式（6）没有排除跨行求和后才成立的整除关系，也没有给出真实素数对的下界。后续的[跨行行列式检验](cross_determinant.md)分别计算了一种构造的非零性、整除重数与大小。
