# 从 U 到 V 的检验与停止点

[研究总纲](../../RESEARCH.md) · [双截点原稿](twin_band.md) · [有限核验](../../checks/check_twin_transfer.py)

**本轮结论，待独立复核。** 右端有小素因子的部分可以直接消去。余下部分即使保留真实的合数对位置、左端负项的范围和向右的所有短除数估计，仍有一个与主项同阶的自由度。下面构造只改左端权重的对照，给出这一自由度的大小。停止用这些条件把 $[C,U]$ 的抵消传给 $[C,V]$。对照不满足真实 $C$ 的全部条件，结论不涉及孪生素数猜想的真假。

后续检验分两步。[反向整除](#33-反向整除到四次方根)可补到 $X^{1/4}$。[保留两端全部二次项](twin_gram.md)单独检查精确关系 $C=V-U$ 能提供的约束。两种对照保留的条件不同。

## 1. 要传递的估计

沿用[双截点稿](twin_band.md)的记号。$I=(X/2,X]$，$J=(X/2,X-2]$，$L=\log X$，$\ell=\log L$，$w=\ell^4$，$R=X^{1/4}e^{-w}$，$D=Re^{-w}$。写

$$
 [a,b]=\sum_{m\in J}a(m)b(m+2),\qquad
 S_t(n)=\sum_{d\mid n,\ d\le t}\mu(d)\log(n/d),\qquad
 f(n)=\mathbf1_{n\ {\rm prime}}\log n .
$$

定义

$$
 K=\frac{S_R S_D}{\log n},\quad C=K-f,\quad
 U=\frac{(S_R-S_D)^2}{4\log n},\quad
 Q=\frac{(S_R+S_D)^2}{4\log n},\quad V=Q-f.
$$

$C=V-U$。$C,U,V$ 都在素数处为零。负的 $C(m)$ 只可能出现在集合 $\mathcal E$ 中，即 $m$ 有平方自由除数落在 $(D,R]$。下文 $O_A(XL^{-A})$ 对每个固定 $A>0$ 成立。

上稿给出 $[C,U]=O_A(XL^{-A})$。由于 $C=V-U$，上稿式（1）也给出

$$
 [f,f]=2C_2|J|+[C,V]+O_A(XL^{-A}).
 \tag{1}
$$

因此本轮只检验能否不使用未知配对数，给 $[C,V]$ 一个超过 $-2C_2|J|$ 的下界，余量至少为某个固定 $X/L^a$。式（1）只用于交代目标及量级。

## 2. 真实合数的哪一部分能消去

取 $E=R^2e^w=\sqrt X e^{-w}$，称 $G$ 通过向右的短除数检验，若对任意固定 $A,B>0$ 有

$$
 \sum_{e\le E}\tau(e)^B\sup_{J'\subseteq J}
 \left|\sum_{\substack{m\in J'\\ e\mid m+2}}G(m)\right|
 \ll_{A,B}XL^{-A}.
 \tag{2}
$$

实区间 $J'$ 任取，$\tau$ 为约数个数函数。真实 $C$ 通过此检验。[上稿式（3）的证明](twin_band.md#2-可独立证明的消去)可以把模数上限从 $R^2$ 放宽到 $E$。素数项仍低于任意所需的 $\sqrt X/L^B$。其余项按 $d\le D$ 展开，模 $[d,e]$ 的剩余类与模数的公因数仍不超过 $2D$，取整总误差至多 $RDE L^{O(1)}=Xe^{-4w}L^{O(1)}$。其余约数矩估计不变。

令 $y=\exp(\ell^2)$，$s_y(n)=\mathbf1_{\exists p\le y,\ p\ {\rm prime},\ p\mid n}$，$r_y=1-s_y$。对通过（2）且 $|G(m)|\ll L^b\tau(m)^b$ 的权重，$b$ 固定，有

$$
 [G,s_y V]=O_A(XL^{-A}),\qquad
 [G,r_y V]=[G,V]+O_A(XL^{-A}).
 \tag{3}
$$

**证明。** 在窗口上 $s_yV=s_yQ$，因为被小素数整除时右端一定是合数。展开 $Q$ 得模数至多 $R^2$ 的除数和，系数高度与总变差之和为 $O(L\tau(d)^2)$。将 $s_y$ 作截到 $k=\lceil\ell^{3/2}\rceil$ 阶的容斥。合并到最小公倍数后模数至多 $R^2y^k\le E$，系数只多付固定次约数幂。由（2）及分部求和，截断部分满足所需界。

令 $\omega_y(n)$ 数不超过 $y$ 的不同素因子，$j=k+1$。容斥误差逐点至多 $\binom{\omega_y(n)}j$。将这一上界平方后，按两组素数的并集大小 $i$ 求和，每枚素数最多有三种归属，得到

$$
 \sum_{n\le X}\binom{\omega_y(n)}j^2
 \le X\sum_{i=j}^{2j}\frac{(3\sum_{p\le y}1/p)^i}{i!}
 \ll_A XL^{-A}.
$$

这里 $\sum_{p\le y}1/p=O(\log\ell)$，而 $j\asymp\ell^{3/2}$。固定次约数矩和柯西不等式足以支付 $G(m)Q(m+2)$。这证明（3）。同样的论证适用于 $U$ 和第 5 节的短除数权 $H$。

还可以把小素因子按最小者分开。对每个 $p\le y$，在 $p\mid n$ 下只对更小的素数容斥，取至多 $k-1$ 阶。给各 $p$ 任意单位符号。合并后每个非空平方自由乘积由其最大素因子唯一确定这一行，误差总和逐点至多 $\binom{\omega_y(n)}{k+1}$，因为漏计的每组选定 $k+1$ 个素数也有唯一最大者。故

$$
 \sum_{p\le y,\ p\ {\rm prime}}
 \left|[C,\mathbf1_{P^-(n)=p} V]\right|\ll_A XL^{-A}.
$$

这里 $P^-$ 是最小素因子。即使逐行保留符号再取绝对值，已经控制的这些行也不会提供主项尺度的正余量。

## 3. 留在真实合数位置上的对照

令 $\lambda(n)=(-1)^{\Omega(n)}$，$\Omega$ 按重数计。取

$$
 \mathcal D=\{D<d\le R:\mu^2(d)=1,\ (d,6)=1\},\quad
 B(m)=\mathbf1_{m\equiv5\bmod6}\sum_{d\in\mathcal D,\ d\mid m}1,\quad
 \Gamma=\sum_{d\in\mathcal D}\frac1{\varphi(6d)} .
$$

令

$$
 \Delta(m)=-\frac{B(m)}{\Gamma}\lambda(m+2).
 \tag{4}
$$

这里 $\Gamma\asymp w$。下界按倍长区间使用与 6 互素的平方自由整数有正密度及 $1/\varphi(6d)\ge1/(6d)$。上界用 $d/\varphi(d)=\sum_{a\mid d}\mu^2(a)/\varphi(a)$ 和 $\sum_a1/(a\varphi(a))<\infty$，每段 $T<d\le2T$ 的倒数权和有界。

只要 $\Delta(m)\ne0$，就有 $m\in\mathcal E$、$m$ 为合数、$(m,m+2)\equiv(5,1)\bmod6$，且 $|\Delta(m)|\ll\tau(m)/w$。它使用右端的真实因子奇偶性。没有移动整数、改写素数标签或选择假想的合数分解。它会改变左端的数值，且并非由左端的 $S_R S_D$ 公式产生。

**命题。** $\Delta$ 通过（2），并且

$$
 [\Delta,U]=O_A(XL^{-A}),\qquad
 [\Delta,V]=-|J|+O_A(XL^{-A}).
 \tag{5}
$$

这两项都只涉及两端为合数的位置。由（3），在两式右端权中再乘 $r_y$，结论也不变。

### 3.1 为什么向右的检验看不出这个改动

用到刘维尔函数在算术级数中的 Bombieri–Vinogradov 界，参见 [Shao 论文首页的定理及其后说明](https://msp.org/ant/2017/11-4/ant-v11-n4-p06-p.pdf#page=3)。所用形式为对任意固定 $A>0$，若 $Q_1\le \sqrt T/(\log T)^{B(A)}$，则

$$
 \sum_{q\le Q_1}\max_{(a,q)=1}\sup_{I'\subseteq[T/2,T]}
 \left|\sum_{k\in I',\ k\equiv a\bmod q}\lambda(k)\right|
 \ll_A T(\log T)^{-A}.
 \tag{6}
$$

从文献的例外模数表述到（6），按倍长区间分模数，例外模数用 $O(T/q)$ 平凡界，子区间端点用步长 $T/(\log T)^F$ 的网格，初始精度可任意提高。全体整数上 $\lambda$ 的和有任意对数节省，由 $\lambda(n)=\sum_{a^2\mid n}\mu(n/a^2)$ 及经典 Möbius 和界得到。若写作既约类平均，其去除与模数不互素者后的和也有同样精度。事实上，乘积 $\prod_{p\mid q}(1+p^{-s})$ 将 $\lambda$ 的狄利克雷级数变成限制在 $(n,q)=1$ 上的级数。卷积中平方自由 $d\mid q$ 的倒数和至多为对数幂，且 $T/d\gg\sqrt T$。再用 $\sum_{q\le Q_1}1/\varphi(q)\ll(\log T)^2$ 即可。

固定 $e\le E$，令 $m+2=ek$。对 $d\in\mathcal D$，由 $d\mid m$ 与 $m\equiv5\bmod6$ 得

$$
 ek\equiv2\pmod d,\qquad ek\equiv1\pmod6.
$$

若 $(e,6d)>1$ 则无解，否则 $k$ 落在模 $6d$ 的一个既约类中。又有 $\lambda(ek)=\lambda(e)\lambda(k)$，无需假设 $(e,k)=1$。取 $T=X/e$，则

$$
 6d\le6R,\qquad \frac{6R}{\sqrt{X/e}}\le6e^{-3w/2}.
$$

这提供了（6）所需的全部对数余量。对 $d$ 求和后，每个 $e$ 的区间误差为 $O_A(X/(eL^A))$，再乘以 $\tau(e)^B$ 求和，只付固定对数幂。除以 $\Gamma$ 后即得（2）。这里用的是 $m+2$ 方向。对 $m-2$ 作相同替换时 $\lambda(ek+4)$ 无法分离，本证明不覆盖该方向。

### 3.2 对 V 的影响可以独立计算

$U,Q$ 都是第 2 节所述的短除数和。由（2）有 $[\Delta,U],[\Delta,Q]=O_A(XL^{-A})$。而 $n=m+2$ 为素数时 $\lambda(n)=-1$，故

$$
 [\Delta,f]=\frac1\Gamma\sum_{d\in\mathcal D}
 \sum_{\substack{n\in J+2\\n\equiv1\bmod6\\n\equiv2\bmod d}}f(n)
 = |J|+O_A(XL^{-A}).
$$

最后一步只需[素数的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，模数为互不重复的 $6d$。这里只要求右端为素数，左端已经由 $d\mid m$ 确认为合数。由 $V=Q-f$ 得（5），没有调用孪生计数。

### 3.3 反向整除到四次方根

同一个 $\Delta$ 对任意固定 $A,B>0$ 满足

$$
 \sum_{e\le X^{1/4}}\tau(e)^B\sup_{J'\subseteq J}
 \left|\sum_{\substack{m\in J'\\ e\mid m-2}}\Delta(m)\right|
 \ll_{A,B} XL^{-A}. \tag{8}
$$

这次保留 $n=m+2$ 作求和变量，不分解 $\lambda(n)$。展开 $B(m)$ 后，对每个 $d\in\mathcal D$ 的条件为

$$
 n\equiv1\pmod6,\qquad n\equiv2\pmod d,\qquad n\equiv4\pmod e.
$$

当且仅当 $e$ 为奇数且 $(d,e)=1$ 时相容。特别地 $3\mid e$ 允许，因为 $4\equiv1\bmod3$。相容时是模 $q=\operatorname{lcm}(6d,e)$ 的一个既约类。对固定 $q$，$d,e$ 均为 $q$ 的除数，所以连同外权的总重至多 $\tau(q)^{B+2}$。又

$$
 q\le6R X^{1/4}=6\sqrt X e^{-w}.
$$

令 $M_q$ 为（6）在 $T=X$ 时的内层最大区间误差。因 $J'+2\subseteq I$，待证和至多为 $\Gamma^{-1}\sum_{q\le6\sqrt X e^{-w}}\tau(q)^{B+2}M_q$。由 $M_q\le X/q+1$ 和柯西不等式，

$$
 \left(\sum_q\tau(q)^{B+2}M_q\right)^2
 \le\left(\sum_q M_q\right)
 \left(\sum_q\tau(q)^{2B+4}(X/q+1)\right).
$$

第一因子由（6）有任意对数节省，第二因子由固定次约数矩至多为 $XL^{O_B(1)}$，得（8）。若把 $e$ 直接放大到（2）的 $E$，模数上限 $6RE$ 会超过（6）的范围。这个证明没有覆盖完整反向检验。

## 4. 原有输入的边界

对任意固定实数 $t$，把左端临时换成 $C_t=C+t\Delta$，右端 $U,V$ 始终不变。

| 检验项目 | 对照结果 |
|---|---|
| 左端素数处为零，$\mathcal E$ 外非负 | 保留，$\mathcal E$ 外与 $C$ 完全相同 |
| 上篇正贡献来源 $m=pq,\ X^{1/3}<p\le X^{2/5}$ | 逐点不变。两枚因子都大于 $R$ |
| 左端约数型大小界、向右的检验（2）、最小素因子至多 $y$ 的逐行消去 | 保留，常数可依赖 $t$ |
| 上篇辅助和的正、负两部分各自 $\gg XL$ | 保留。正部仍包含同一个半素数子集，差仍为 $O_A(XL^{-A})$ |
| $[C_t,V]$ | 相对 $[C,V]$ 改变 $-t|J|+O_{A,t}(XL^{-A})$ |
| 反方向的整除检验 | 保留到 $X^{1/4}$，未证明到 $E$ |
| 左端精确公式 $C=V-U$ | 没有保留 |

为说明误差量级，真实 $[C,V]=O(X)$ 由（1）和经典双素数上界得到。对 $m,m+2$ 应用[线性式上界的证明](../closure/two_sided_closure.md#3-两个上界工具)，坏素数只涉及固定集合，故未加权计数为 $O(X/L^2)$。这里只需上界，不用未知的正下界。取充分大的**固定** $t>0$ 就能使 $[C_t,V]$ 落到 $-2C_2|J|$ 以下，取相反方向则能让它高于该值。这表明表内保留的条件单独不足以保证所需下界。式（1）是对真实 $C$ 的结论，不能套给 $C_t$。

## 5. 直接用短除数权逼近 V 也有误差下限

设 $H(n)=\sum_{a\mid n,\ a\le R^2} h_a(n)$，$h_1=0$，其余系数的高度和总变差之和逐个为 $O(L^b\tau(a)^b)$，$b$ 固定。这样 $H$ 在素数处为零，且 $[\Delta,H]=O_A(XL^{-A})$。用（3）的同一证明可在右端再乘 $r_y$。于是

$$
 \sum_{\substack{m\in J,\ m,m+2\ {\rm composite}\\P^-(m+2)>y}}
 \frac{B(m)}{\Gamma}\,|V(m+2)-H(m+2)|
 \ \ge\ |[\Delta,r_y(V-H)]|
 \ \ge\ |J|-O_A(XL^{-A}).
 \tag{7}
$$

这是真实合数位置上的绝对误差下限，权重 $B/\Gamma$ 已写明。特别是 $H=U$ 也在其内。它**没有**把 $B/\Gamma$ 换成 $|C|$，也没有断言真实带符号误差一定很大。

**停止点。** 小素因子层可控，但全部主项尺度的偏差仍能留在其余合数上。直接回到 $[C,Q]-[C,f]$ 会经 $[C,f]=[K,f]-[f,f]$ 回到未知配对数。仅凭表内保留的输入、换短除数权、或按（7）的权重做绝对逼近，这三种推法到此停止。只有能独立利用对照未保留的信息并给出窗口误差的估计，才值得重开。没有得到孪生素数正下界。

## 6. 有限核验

在仓库根目录运行 `python -B checks/check_twin_transfer.py`。程序对每个 $e\le R^2$ 将整数和直接枚举与按模 $6d$ 换元的结果逐项比较，再核对最小素因子分组、容斥余项、$[\Delta,V]-[\Delta,U]=[\Delta,K]-[\Delta,f]$ 以及（7）取 $H=U$ 时的三角不等式。除数和计算使用浮点对数。下表除以窗口内的整数个数，有限截点单独指定。

| $X$ | $R,D,y$ | 改权位置数 | $[\Delta,U]$ 归一化 | $[\Delta,V]$ 归一化 |
|---:|---:|---:|---:|---:|
| 10000 | 10, 4, 5 | 262 | −0.014699 | −0.833482 |
| 100000 | 17, 7, 7 | 1751 | −0.004535 | −0.858264 |
| 200000 | 21, 9, 11 | 4197 | 0.001937 | −0.896733 |
| 1000000 | 31, 13, 13 | 16923 | −0.001277 | −0.920289 |

对式（8）另以 $e\le\lfloor X^{1/4}\rfloor$ 核对反向同余类。逐项比较直接枚举的整数列表、合并模数后的列表及刘维尔和。上表四组分别检查 20、51、84、155 个 $(d,e)$，含不相容的情形。有限核验检查换元和符号，不证明渐近精度，也不把上表数值当作真实 $[C,V]$ 的估计。
