# 单位权与素因子限制能否保住差 2

2026 年 12 月 13 日 · [研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [反演误差与补权](reflection_errors.md) · [有限核验](../../../checks/check_unit_support.py)

**问题。** 前稿用大于 1 的权重补回了删去的素数。现在要求每个位置只能取 0 或 1，保持分段和余类内的总数，同时排除带有小素因子的整数。这样能否迫使差 2 出现？

**结论。** 在下面指定的筛点，仍能把孪生位置全部避开。补进来的每个数都是两个接近平方根的素数之积。所有窗口和、所有非零行移位的计数变化仍为 $o(M/\log^2 M)$。若把筛点进一步推近平方根，可补位置的总数会降到 $o(M/\log^2 M)$，此时最小重合数与真实孪生计数相差同一小量。两个结论都没有证明最小重合数为正。

本稿只讨论这些具体约束。构造允许第二端含合数，窗口之间可以重选。以下推导尚未独立复核，未主张新颖性。

## 1. 先解一个有限最小值问题

令 $I=\{M+1,\ldots,2M\}$，$n_i=6i+1$，$a_i=\mathbf1_{\mathbb P}(n_i-2)$，$b_i=\mathbf1_{\mathbb P}(n_i)$。记 $T=\sum_I a_i b_i$。将 $I$ 任意分格，取 $1\le z<6M$。写 $r_i(z)=\mathbf1_{P^-(n_i)>z}$，$P^-$ 表示最小素因子。对每格 $E$ 记
$$
 B_E=\sum_E b_i,\quad D_E=\sum_E a_i b_i,\quad
 N_E(z)=\sum_E(1-a_i)(r_i(z)-b_i).
$$
$D_E$ 是删去的孪生数，$N_E$ 只数第一端为合数、第二端为过筛合数的位置。

考虑满足下列条件的所有实序列 $y$。
$$
 y_i^2=y_i,\qquad y_i\le r_i(z),\qquad
 \sum_{i\in E}y_i=B_E\quad(\text{每格}).
$$
原始 $b$ 可行。令 $m(z)=\min_y\sum_I a_i y_i$，$[t]_+=\max(t,0)$。有精确公式
$$
 \boxed{m(z)=\sum_E\left[B_E-\sum_E(1-a_i)r_i(z)\right]_+
       =\sum_E[D_E-N_E(z)]_+.} \tag{1}
$$
每格可用的非重合位置为 $B_E-D_E+N_E(z)$ 个。先留住 $b$ 中所有非重合位置，再选用至多 $D_E$ 个过筛合数，最后只把缺额从原有孪生位置补回，即达到最小值。第一种写法不必输入 $D_E$。

若强制 $y_i\le b_i$，仅总数相等就推出 $y=b$。式（1）显示放宽算术支撑后，单位权真正增加的是每个位置最多填一次的限制。

## 2. 筛点离平方根还有多远

沿用[前稿第 5 节](reflection_errors.md#5-同时保持分段总量和全部非零移位的主项精度)的分格。记
$$
 X=6M,\quad L=\log M,\quad w=\log L,\quad
 W=\prod_{5\le p\le w}p,\quad g=W/\varphi(W).
$$
$X$ 是本稿的左端尺度。将 $I$ 尽量等分为 $J=\lfloor\exp(w^2)\rfloor$ 个连续段，再按 $i\bmod W$ 分格。每段长 $Y\asymp M/J$，下文用所在段的实际长度。由素数定理及 Mertens 乘积，$W\le L^2$，$g\asymp\log w$。称 $i\equiv r\bmod W$ 且 $(6r-1,W)=(6r+1,W)=1$ 的格为允许格。其余格 $D_E=0$。

令
$$
 z=\sqrt X\,e^{-f},\qquad 1\ll f=O(g).
$$
先看 $f=\lambda g$，其中 $\lambda>0$ 固定。此时 $z=X^{1/2-o(1)}$。下面证明对允许格一致有
$$
 N_E(z)=(12+o(1))\,\frac{Y f}{\varphi(W)L^2},\qquad
 D_E\le(72+o(1))\,\frac{Yg^2}{WL^2}. \tag{2}
$$
两式之比给出 $D_E/N_E\le6/\lambda+o(1)$。特别是

- **固定 $\lambda>6$ 时，所有充分大的窗口均有 $m(z)=0$。** 例如取 $f=7g$ 即可。这里的 6 是本次上筛给出的充分常数。
- **若 $0\le f=o(g)$，则 $0\le T-m(z)=o(M/L^2)$。** 这只控制损失，不赋予 $T$ 正下界。

第二点来自全体允许格的合计。每段允许余类数为 $V=\prod_{5\le p\le w}(p-2)$，故
$$
 \frac{V}{\varphi(W)}
 =\frac1g\prod_{5\le p\le w}\left(1-\frac1{(p-1)^2}\right)
 =\frac{4C_2/3+o(1)}{g},\qquad
 C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right).
$$
对 $f=\lambda g$，由（2）
$$
 \sum_{E\ \mathrm{允许}} N_E(z)
 =(16C_2\lambda+o(1))M/L^2. \tag{3}
$$
由（1），$T-m(z)$ 不超过此和。对 $0\le f=o(g)$，用任意固定 $\lambda>0$ 的上界及单调性，再令 $\lambda\downarrow0$ 即得。总数充足也可能在某一格缺位置，不能用（3）推断所有格同时够用。

例如，**若额外假定** $T\sim12C_2M/L^2$，则 $\lambda<3/4$ 时 $m(z)$ 必有正比例余量。这个条件推论仅标示常数差距，不能倒过来当作孪生下界。

## 3. 每格可用的半素数

以下证明（2）的第一式，取 $f=\lambda g$。因 $z^3>2X+1$，每个过筛合数唯一写成 $n_i=pq$，其中 $z<p\le q$ 且均为素数，包括平方。先不管 $a_i$。

固定 $z<p\le\sqrt X$，有 $q>p$。条件 $i\equiv r\bmod W$ 等价于
$$
 q\equiv (6r+1)p^{-1}\pmod{6W}.
$$
这是一个既约余类。$q$ 所在实区间长 $6Y/p$，且 $\log q=(1/2+o(1))L$。使用 [Siegel–Walfisz 定理（Tao 讲义，习题 64）](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)，去掉素数幂和对数权后，计数一致为
$$
 (6+o(1))\,\frac{Y}{p\varphi(W)L}.
$$
这里 $\varphi(6W)=2\varphi(W)$。两个端点各自的误差为 $O((X/p)\exp(-c\sqrt L))$，相对于主项一致可忽略，因为 $\log J+\log W+\log L=o(\sqrt L)$。端点的整数取整也可吸收。

同一定理取模 1 并分部求和，得到
$$
 \sum_{z<p\le\sqrt X}\frac1p
 =\int_z^{\sqrt X}\frac{dt}{t\log t}+O(e^{-c'\sqrt L})
 =(2+o(1))f/L .
$$
$\sqrt X<p\le\sqrt{2X+1}$ 的区间放弃 $q\ge p$ 来作上界，其素数倒数和为 $O(1/L)$。由 $f\to\infty$，这部分可忽略。因此过筛合数总量有（2）第一式的主项。

还要去掉 $a_i=1$ 的位置。固定 $p$，写 $q=q_0+6Wt$，在长约 $Y/(Wp)$ 的区间上筛 $q,pq-2$。对 $3<\ell\nmid W$ 且 $\ell\ne p$，两个根互异。筛点取区间长度的充分小固定次幂，低于 $p$。按[反演稿第 3 节的上筛](reflection_transfer.md#3-真素数子集中的删点检验)，略去 $\ell\mid W$ 损失 $O(g^2)$，而 $\log(Y/(Wp))\sim L/2$。因此去掉的总数至多
$$
 \ll\sum_{z<p\le\sqrt{2X+1}}\frac{Yg^2}{Wp L^2}
 \ll\frac{Yg^2 f}{W L^3}
 =o\left(\frac{Y f}{\varphi(W)L^2}\right).
$$
这给出所需的 $N_E$。此处筛的是待补位置，没用任何孪生下界。

## 4. 每格最多需要补多少个位置

证明（2）的第二式。写 $i=r+Wt$，令 $U$ 为对应的整数 $t$ 的个数，则 $U=Y/W+O(1)$，$\log U\sim L$。令 $R=\sqrt U/L^{10}$。对 $6i-1,6i+1$ 使用 [Selberg 上界筛（Tao 讲义，定理 30）](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。在 $w<p\le R$ 处每次排除两个不同余类，目标素数均大于 $R$，故
$$
 D_E\le \frac U{G(R)}+O(R^2 L^5),\qquad
 G(R)=\sum_{\substack{d\le R\\(d,6W)=1}}\mu^2(d)
 \prod_{p\mid d}\frac2{p-2}.
$$
平方自由 $d$ 的取整误差至多 $2^{\omega(d)}$，筛系数的界为 $3^{\omega(d)}$。乘积在平方自由数上等于六重约数函数，求和到 $R^2$ 为 $O(R^2 L^5)$。

为核准随 $W$ 变化的常数，把 $G$ 的被加函数的 Dirichlet 级数写成 $\zeta(1+s)^2 H(s)$，其中
$$
 H(s)=\prod_{p\le w}(1-p^{-1-s})^2
 \prod_{p>w}\left(1+\frac{2p^{-s}}{p-2}\right)(1-p^{-1-s})^2
 =\sum_{d\ge1}c_d d^{-s}.
$$
在 $s=0$ 处有
$$
 H(0)=\frac1{9g^2}
 \prod_{p>w}\left(1-\frac1{(p-1)^2}\right)^{-1}
 =\frac{1+o(1)}{9g^2}.
$$
取 $\delta=1/\log w$，对充分大的 $w$ 有 $\sum_d|c_d|d^\delta\ll(\log w)^C$，$C$ 为绝对常数。小素数部分用 $p^\delta\le e$ 及素数倒数和。大素数部分展开后一次系数 $2/(p-2)-2/p=O(p^{-2})$，二次和三次系数分别为 $O(p^{-2})$ 与 $O(p^{-3})$，绝对乘积有界。

用 $\sum_{k\le v}\tau(k)/k=\tfrac12\log^2 v+O(\log(2v))$，其中 $\tau$ 是普通约数函数。按 $d$ 卷积后，用 $\sum |c_d|\log d\ll(\log w)^C/\delta$ 和 $\sum_{d>R}|c_d|\ll R^{-\delta}(\log w)^C$ 得
$$
 G(R)=\tfrac12H(0)\log^2R+o(L^2/g^2)
 =(1+o(1))\,L^2/(72g^2).
$$
代入即得（2）。这里只对允许格应用该论证。

## 5. 所有反射和与非零行移位

取固定 $\lambda>6$ 和第 1 节的最小化构造。此时 $y=b-t+c$，其中 $t_i=a_i b_i$，$c$ 指示补入的半素数。窗口外都取零。用 $C_h(a,y)=\sum_i a_i y_{i+h}$，星号表示加法卷积。则
$$
 \max_s |(a*y-a*b)_s|
 +\max_s |(y*y-b*b)_s|
 +\max_{1\le |h|\le M-1}|C_h(a,y)-C_h(a,b)|
 \ll\frac{M w(1+f)}{L^3}=o(M/L^2). \tag{4}
$$
$a*a$ 不变。第二端含合数，式（4）比较原始和替代集合上的表示数。

**删点。** [前稿第 5 节](reflection_errors.md#5-同时保持分段总量和全部非零移位的主项精度)中纯删点所用的三式上筛给出 $O(Mw/L^3)$。特别是 $h\ne0$ 时三式不同，$h=0$ 时有两个条件重合，故不将零移位放入（4）。

**补位。** 只要有一端是补入的 $n_i=pq$，另一端须是素数或同样过筛的半素数。在 $a*y$、$y*y$、$C_h(a,y)$ 中另一端分别为
$$
 6s-pq,\qquad 6s+2-pq,\qquad pq-(6h+2).
$$
对每个目标，记常数部分为 $d=6s,6s+2$ 或 $6h+2$，均非零且 $|d|\ll M$。固定 $z<p\le\sqrt{2X+1}$，在长 $O(M/p)$ 的整区间内筛 $q$ 与 $d-pq$ 的小素因子，符号不影响整除性。筛点取 $(M/p)^\kappa$，$\kappa$ 为充分小的正常数，低于 $z$ 和 $p$。除 $\ell\mid d$ 时少一个根外，每个 $\ell>3$ 有两个根。由同一上筛，例外因子 $\ll |d|/\varphi(|d|)\ll w$。总数至多
$$
 \ll \frac{Mw}{L^2}\sum_{z<p\le\sqrt{2X+1}}\frac1p
 \ll\frac{Mw(1+f)}{L^3}.
$$
$y*y$ 中按任一端为补位至多数两遍。这也覆盖两端都是半素数的情形，无须假设补位独立随机。由此得到（4）。

此外，每格总数相等且 $y$ 有界，故模 $W$ 各类前缀差至多 $O(Y)$，小于任意固定 $M/L^A$。于是前稿的单端混合项估计仍成立。不能据此推断所有模数上的素数分布定理都得到保留。

## 6. 哪一个平方和真能识别补位

对任意格 $E$ 和系数 $\alpha_{E,d}$，所有可行 $y$ 都满足
$$
 \sum_{i\in E} y_i^2
 \left|\sum_{\substack{d\mid n_i\\d\le z}}\alpha_{E,d}\right|^2
 = B_E|\alpha_{E,1}|^2. \tag{5}
$$
这是逐点恒等式。在 $y_i=1$ 处只有 $d=1$ 能出现。这个结论限制了只对第二端取小约数、系数在格内固定的办法。它没有覆盖依赖第一端的系数。

改取
$$
 F_i=\sum_{\substack{z<p\le\sqrt{n_i}\\p\mid n_i}}1,\qquad
 S(y)=\sum_i y_i^2 F_i^2 .
$$
当 $z^3>2X+1$ 时，每个入选合数恰有一个这样的素因子，平方也只计一次。所以 $S(y)$ 恰好等于入选合数个数。每格总数固定，每加入一个合数就少取一个素数。于是
$$
 \left|T-\sum_i a_i y_i\right|\le S(y),\qquad
 \min_{y:\ \sum a_i y_i=m(z)} S(y)=T-m(z). \tag{6}
$$
第二式由第 1 节的构造取等。更一般地，若只允许非负整数预算 $S(y)\le K$，则
$$
 \min_{y:\ S(y)\le K}\sum_i a_i y_i=\max\{m(z),T-K\}.
$$
下界由（6）及 $m(z)$ 的定义给出。将第 1 节的构造按同格一删一补拆成 $T-m(z)$ 次替换，只做前 $\min\{K,T-m(z)\}$ 次就取等。

对可行的零重合构造，最小代价正好是 $T$。在原始 $b$ 上 $S(b)=0$，但这并不排除 $T=0$。所以该平方和能识别补入的合数，直接由它推孪生正下界会陷入循环。

**下一步的判据。** 由（1），真正有用的独立估计是某个允许格内
$$
 \sum_{i\in E}(1-a_i)r_i(z)< B_E.
$$
右边可由单端素数定理估计，左边要求了解过筛第二端和合数第一端的联合分布。对固定 $\lambda>6$，第 2 节已经排除此不等式。对 $f=o(g)$，若只用 $\sum_E r_i$ 减去 $\sum_E a_i r_i$，又会把待证的配对计数放回去。重启前应先指出怎样独立控制左边，或明确利用了式（5）以外的哪一种跨端信息。

## 7. 有限核验

运行 `python checks/check_unit_support.py`。程序先穷举两个小格的所有二值第一端和总量，复核（1）。再固定两段、模 5 分格，对每个实际样本按最小素因子从大到小补位。$z_*$ 为允许零重合的最大整数筛点，严格要求 $P^-(n_i)>z_*$。后三列给出该次构造中各类绝对变化的最大值。

| $M$ | 原始孪生数 | $z_*$ | $m(z_*+1)$ | 混合和 | 第二端自卷积 | 非零移位 |
|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 284 | 36 | 1 | 71 | 112 | 54 |
| 8192 | 515 | 52 | 4 | 112 | 184 | 100 |
| 16384 | 922 | 88 | 7 | 178 | 342 | 163 |

例如最后一行，筛点 89 时至少有 7 处重合。这里的重合指 $a_i=y_i=1$，允许第二端为过筛合数。原始 $b$ 本身可行，所以 $T\ge m(89)$。该表核验有限恒等式，未采用渐近参数，也不能外推到无穷尺度。
