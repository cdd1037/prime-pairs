# 平移与反射的统一归约

2026 年 12 月 13 日 · [研究总纲](../../RESEARCH.md) · [原单端归约](../archive/twin_prime_research.md) · [傅里叶审计](../archive/parity_route_audit.md#28-固定配对的傅里叶检验) · [核验程序](../../checks/check_unified_pairs.py)

## 1. 两个问题共用同一列系数

**结论。** 在同一个区间内，对两个端点都作 Vaughan 分解。消去含短项的部分后，孪生侧只剩一列有符号实数的移位自相关，哥德巴赫侧只剩这列数的自卷积。二者在全部目标上的平方和严格相等。固定目标上的单侧下界依然缺失。

这是对本项目[原审计 §17](../archive/parity_route_audit.md#17-阶段结论与黎曼猜想的启发)中统一研究思路的具体推导。相关背景可参看 [Pintz 对两题主弧的共同处理](https://arxiv.org/abs/1804.05561)。下列论证使用经典定理，未主张首创性，尚未经过独立同行或形式化复核。

令 $I=(X/2,X]$，$L=\log X$，固定 $0<\tau<1/4$，$R=X^\tau$。令 $f=\Lambda_{\mathbb P}$ 只在素数处取对数权，$\Lambda$ 则包含高次素数幂。对 $\epsilon\in\{+1,-1\}$ 和整数 $0<|t|\le 2X$，记
$$
n=\epsilon m+t,\quad J=\{u\in I:\epsilon u+t\in I\},\qquad
P_\epsilon(t)=\sum_{m\in J\cap\mathbb Z}f(m)f(\epsilon m+t).
$$
$|J|$ 指实区间长度。用 $\mathfrak S(t)=0$ 于奇数，偶数则取
$$
\mathfrak S(t)=2 C_2\prod_{\substack{p\mid t\\p>2}}\frac{p-1}{p-2},
\qquad C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right).
$$
定义实数列，区间外一律补零，
$$
\alpha_R(r)=\sum_{\substack{a\mid r\\a>R}}\mu(a),\qquad
b(m)=\mathbf1_I(m)\sum_{\substack{rv=m\\r,v>R}}\alpha_R(r)\Lambda(v).
$$
这里 $b$ 是 Vaughan 长项，和反例稿中的抽样权无关。定义
$$
C_b(h)=\sum_m b(m)b(m+h),\qquad G_b(N)=\sum_m b(m)b(N-m).
$$

对任意固定 $A>0$，以下误差一致于上述所有非零目标，隐常数只依赖 $\tau,A$，
$$
\boxed{
P_\epsilon(t)=\mathfrak S(t)|J|+
\begin{cases}C_b(t),&\epsilon=+1,\\G_b(t),&\epsilon=-1\end{cases}
+O_{\tau,A}(XL^{-A}).} \tag{1}
$$
空窗口贡献为零。差 0 不在式（1）的范围内。

| 应用 | 如何取窗口 | 尚缺的独立下界 |
|---|---|---|
| 孪生素数 | $h=2$，$\lvert J\rvert=X/2-2$，与原稿只限制较大端相差至多两个边界整数 | 某个固定 $a>0$，沿无界尺度有 $C_b(2)\ge-C_2X+X/L^a$ |
| 强哥德巴赫 | 每个充分大偶数 $N$ 取 $X=2N/3$，两端均在 $(N/3,2N/3)$，$\lvert J\rvert=N/3$ | 某个固定 $a>0$，逐个有 $G_b(N)\ge-\mathfrak S(N)N/3+X/L^a$，另需覆盖有限范围 |

两行都是充分条件。第二行只数中央区间内的有序表示，允许两个素数相同。原猜想允许一端很小。哥德巴赫侧的局部因子会随 $N$ 变，只有目标差 2 的那一行可以直接用 $2C_2$。

## 2. 两端短项的计算

### 2.1 分解及小分母系数

对 $u\in I$ 令
$$
c_d(u)=\mathbf1_{d\le R}\mu(d)\log(u/d)
-\sum_{\substack{av=d\\a,v\le R}}\mu(a)\Lambda(v),
\quad
S(m)=\sum_{\substack{d\mid m\\d\le R^2}}c_d(m).
$$
由[基础报告式（3.6）](../archive/twin_prime_research.md#34-vaughan-恒等式和第一项主部)，在 $I$ 上 $\Lambda=S+b$ 精确成立。

**与筛选条件的关系。** 若 $P^-(m)>R$，第一项只剩 $d=1$，第二项要求 $a,v\mid m$ 且 $a,v\le R$，只能取 $a=v=1$，此时 $\Lambda(1)=0$。因此
$$
 S(m)=\log m,\qquad b(m)=\Lambda(m)-\log m\le0 .
$$
素数给出 $b(m)=0$，两个不同素数的乘积给出 $b(m)=-\log m$。单个长项能区分这两种情形，但若首端 $p$ 已经是素数，乘积 $b(p)b(m)$ 在两种情形下都为零。式（1）的长项求和覆盖整个配对窗口。两端最小素因子都大于 $R$ 时乘积非负，所以负贡献只能出现在至少一端有不大于 $R$ 的素因子的位置。这个符号判断没有控制负贡献的总量。

回到短项的平均估计，定义
$$
H_q(u)=\sum_{\substack{d\le R^2\\q\mid d}}\frac{c_d(u)}d,
\qquad h_q=\frac{\mu(q)}{\varphi(q)}.
$$
由 $\sum_{v\mid d}\Lambda(v)=\log d$，$c_d$ 的高度和总变差均为 $O(L)$。总有 $|H_q(u)|\ll L^2/q$。核心是如下小分母估计，对任意固定 $B>0$，
$$
H_q(u)=h_q+O_{\tau,B}(L^{-B}/q),\qquad q\le\sqrt R. \tag{2}
$$

先记 $M_j(Y;q)=\sum_{n\le Y,(n,q)=1}\mu(n)(\log n)^j/n$。对 $X^{\tau/2}\le Y\le X$，$q\le\sqrt R$，有
$$
M_0(Y;q)\ll_{\tau,B}L^{-B},\quad
M_1(Y;q)=-q/\varphi(q)+O_{\tau,B}(L^{-B}).
$$
为核对一致性，从[基础报告 §3.2](../archive/twin_prime_research.md#32-两个调和-möbius-和)的 $q=1$ 估计开始。对 $\mu(n)/n$ 卷积上只含 $p\mid q$ 的整数 $l$ 的权 $1/l$，恰好得到限制 $(n,q)=1$ 的系数。$l\le\sqrt Y$ 部分使用零点自由区给出的任意对数节省，带对数时展开 $\log n=\log l+\log(n/l)$。系数总和为 $q/\varphi(q)$。

为处理 $l>\sqrt Y$，取 $\eta=1/\log L$。有
$$
\prod_{p\mid q}(1-p^{-1+\eta})^{-1}\ll L^{O(1)}.
$$
对 $p\le L^2$ 用 $p^\eta\le e^2$ 与素数倒数和估计，对更大素数用其个数 $O(L)$。故尾部倒数和 $\ll Y^{-\eta/2}L^{O(1)}$，可吸收截断的调和和与额外对数。这也容许把主项乘积补全。

代回 $H_q$ 的第一部分，得
$$
\frac{\mu(q)}q\{\log(u/q)M_0(R/q;q)-M_1(R/q;q)\}.
$$
第二部分固定 $v\le R$ 后令 $k=q/(q,v)$，对应内和为 $\mu(k)M_0(R/k;k)/k$。合计误差只多付
$$
\sum_{v\le R}\frac{\Lambda(v)(q,v)}v
\le\sum_{g\mid q}\varphi(g)\!\sum_{\substack{v\le R\\g\mid v}}\frac{\Lambda(v)}v
\ll L^{O(1)}.
$$
这里内和若非零，$g$ 必为 1 或单一素数幂，符合的因子数为 $O(1+\log q)$，且各项 $\ll L^2$。选更高的初始精度便得（2）。这一处理包含 $a,v$ 不互素和 $q$ 非平方自由的情形。

### 2.2 同时处理真实端与短项

用 $\rho_q(t)=\sum_{d\mid(q,t)}d\mu(q/d)$ 表示 Ramanujan 和。用到两条有限恒等式，
$$
\frac{\mathbf1_{(d,t)=1}}{\varphi(d)}
=\frac1d\sum_{q\mid d}h_q\rho_q(t),\qquad
g\mathbf1_{g\mid t}=\sum_{q\mid g}\rho_q(t). \tag{3}
$$
第一条按素数核对，第二条由 Möbius 反演得到。$\rho_q(-t)=\rho_q(t)$，这一步解释了平移和反射为何共用局部主项。

以下和均在 $m\in J$ 上，$n=\epsilon m+t$。对 $S(m)f(n)$，条件 $d\mid m$ 给出 $n\equiv t\bmod d$。非既约类无贡献，因为 $d\le R^2<X/2$ 而 $n$ 为大素数。用 [Bombieri–Vinogradov 定理 17.1](https://kskedlaya.org/ant/chap-bombieri.html)与[原稿 §3.1 的区间网格法](../archive/twin_prime_research.md#31-所用的平均算术级数估计)，再按 $c_d$ 偏和，得
$$
\sum S(m)f(n)=
\int_J\sum_{q\le R^2}\rho_q(t) H_q(u)h_q\,du+O_{\tau,A}(XL^{-A}). \tag{4}
$$
反射使积分方向反转，换元后的长度因子仍为 1。交换两端所得 $f(m)S(n)$ 同理，$H_q$ 的自变量改为 $\epsilon u+t$。换用完整 $\Lambda$ 时，高次素数幂在这两个和中的误差至多 $X^{1/2+o(1)}$，因为 $|S(m)|\ll L\,d_2(m)$。

对 $S(m)S(n)$，两个整除条件 $d\mid m,e\mid n$ 恰在 $(d,e)\mid t$ 时相容，周期为 $[d,e]$。用式（3）第二条并对乘积偏和，得
$$
\sum S(m)S(n)=
\int_J\sum_{q\le R^2}\rho_q(t)H_q(u)H_q(\epsilon u+t)\,du
+O(R^4L^2). \tag{5}
$$
每对模数取整损失 $O(L^2)$，$4\tau<1$ 确保可支付。这里若把两端短项当成独立事件，恰会丢失 $t$ 的局部因子。

### 2.3 收尾

对于 $t\ne0$，$|\rho_q(t)|\le(q,t)$。用 $(q,t)=\sum_{g\mid(q,t)}\varphi(g)$ 或直接按公因子估计，有
$$
\sum_{q\ge1}\frac{(q,t)}{q^2}\ll\sum_{g\mid |t|}1/g\ll L,\qquad
\sum_{q>K}\frac{(q,t)}{q^2}\ll d_2(|t|)/K .
$$
后一式对每个 $g\mid t$ 累加 $g/(gk)^2$，按 $gk>K$ 截断。取 $K=\sqrt R$，$d_2(|t|)\le X^{o(1)}$。式（4）（5）的小分母部分用（2），其余用粗界 $|H_q|+|h_q|\ll L^2/q$（在 $q\le R^2$ 上）。补无限级数时可用 $|h_q|\ll\log(2q)/q$，用 $\log^2(2q)\ll q^{1/4}$ 后按同一公因子求和得 $O(d_2(|t|)K^{-3/4})$。三项共同的积分主项均为
$$
|J|\sum_{q\ge1}h_q^2\rho_q(t)
=|J|\prod_p(1+\rho_p(t)/(p-1)^2)=|J|\mathfrak S(t).
$$
展开 $b(m)b(n)=(\Lambda-S)(m)(\Lambda-S)(n)$，两个交叉项减去一个短项乘积，净留一次主项。完整 $\Lambda$ 双端和换回真素数时，高次幂代价 $O(\sqrt X L^3)$。式（1）得证。

## 3. 从一题向另一题能传递多少信息

以下始终固定同一个 $X$，不能把来自不同窗口的 $G_b(N)$ 拼成一列。写 $e(x)=\exp(2\pi ix)$，$\widehat b(\alpha)=\sum_m b(m)e(m\alpha)$。因 $b$ 为实数，
$$
\widehat C_b=|\widehat b|^2,\qquad
\widehat G_b=\widehat b^2,\qquad
\boxed{\widehat C_b=|\widehat G_b|.} \tag{6}
$$

### 3.1 共同的均方上界

Parseval 给出
$$
\boxed{\sum_{h\in\mathbb Z}|C_b(h)|^2=\sum_{N\in\mathbb Z}|G_b(N)|^2
=\int_0^1|\widehat b(\alpha)|^4\,d\alpha\ll_{\tau,A}X^3L^{-A}.} \tag{7}
$$
求和包含全部奇偶目标，差 0 也在均方内。上界证明如下。展开 $m=acv$，固定 $v>R,c\ge1$，对 $a>R$ 的内和用 [Davenport 的 Möbius 指数和界，Green–Tao 式（1.3）](https://aif.centre-mersenne.org/item/10.5802/aif.2401.pdf#page=21)。非空区间的两个截断端点都至少为 $R$，相位 $\alpha cv$ 可以任取，故
$$
\|\widehat b\|_\infty
\ll_{\tau,B} XL^{-B}\sum_{cv\le X/R}\frac{\Lambda(v)}{cv}
\ll_{\tau,B}XL^{2-B}.
$$
另一方面 $|b(m)|\le d_2(m)\log m$，因为 $\sum_{v\mid m}\Lambda(v)=\log m$。由 $d_2^2\le d_4$ 得 $\int|\widehat b|^2\ll XL^5$。取 $B$ 足够大即得（7）。

于是任给固定 $a,D>0$，每一侧超过 $X/L^a$ 的目标至多 $O_{\tau,a,D}(X/L^D)$ 个。只要窗口重叠长度 $\gg X$，式（1）在其余非零偶数目标上给出正主项。这是同一固定窗口内的结论。一个坏差值就可以是 2，一个坏和就可以是眼前要处理的 $N$。不能从这里逐点推出原猜想。

### 3.2 从全部和恢复指定差

由（6），**完整的、有数值的**反射长项决定所有平移长项，
$$
C_b(2)=\int_0^1\left|\sum_N G_b(N)e(N\alpha)\right|\cos(4\pi\alpha)\,d\alpha. \tag{8}
$$
因 $b$ 为实数，虚部积分为零。若用实数近似列 $g$ 代替 $G_b$，将右端记为 $Q_2(g)$，则
$$
|C_b(2)-Q_2(g)|\le \|\widehat G_b-\widehat g\|_2=\|G_b-g\|_{\ell^2}. \tag{9}
$$
因此，若独立构造 $g$ 使右端 $o(X/L^a)$ 且 $Q_2(g)\ge -C_2X+2X/L^a$，便可沿该无界尺度序列推出孪生正性。只知每个偶数有表示，不能提供这串长项的数值。即便对 $O(X)$ 个系数逐项只有 $O(X/L^B)$ 的误差上界，直接合计也只能保证 $O(X^{3/2}/L^B)$，任意固定 $B$ 均不够。式（1）逐点使用时有效，不能据其精度直接完成这次反演。

**不能用零列代替。** 对 $m=pq\in I$，其中 $X^{1/3}<p\le X^{2/5}$，$q$ 为素数，则 $p<q$ 且二者均大于 $R$，有 $b(m)=-\log m$。素数定理给出每个 $p$ 对应 $\gg X/(pL)$ 个 $q$，$p$ 的倒数和趋于 $\log(6/5)>0$。这些乘积互不重复，所以
$$
\|G_b\|_{\ell^2}=\|C_b\|_{\ell^2}\ge C_b(0)=\sum b(m)^2\gg XL .
$$
式（9）用零列时的误差预算已经过大。要改善这个结果，需要能描述长项波动的近似列，或直接控制带 $\cos(4\pi\alpha)$ 的误差。此处下界针对总范数，未给出单个 $C_b(2)$ 的下界。

### 3.3 为什么倒过来会丢信息

$\widehat C_b$ 只保存模平方。用一般有限集合检验这一问题时，即使全部差的次数和两端点都已知，也不能保证指定和的表示数相同。这类同差多重集称为 homometric sets，参见 [The Structure of Homometric Sets](https://epubs.siam.org/doi/10.1137/0603035)。

取 $U_0=\{1481,1483,1607\}$，$V_0=\{0,6,396\}$。构造
$$
E=U_0+V_0,\qquad F=U_0+(396-V_0).
$$
两组均为 $(1050,2100]$ 中的 9 个素数，每个元素的构造表示唯一。两组最小值、最大值相同，也不互为镜像。每个有序差在两组中的重数相同，因为 $V_0-V_0$ 的重数关于零对称。

| 单位权计数 | $E$ | $F$ |
|---|---:|---:|
| 差 2 | 3 | 3 |
| 和 3094 的有序表示 | 4 | 0 |

$E$ 中有 $1481+1613=1487+1607=3094$，再计交换次序。这个例子只说明一般有限序列的反演有歧义。它使用真素数的子集及单位权，既没有反驳全体素数上的哥德巴赫猜想，也没有构造两列来自不同 Vaughan 分解的 $b$。

## 4. 核验和研究判断

运行 `python checks/check_unified_pairs.py`。程序用有理数检查式（3）及合并后的局部和，覆盖到模数 128 和七个包含非互素情形的目标。对 $X=500,2100$，按整除定义计算 $S,b$，验证精确分解、$P^-(m)>R$ 时的长项公式、长项能量相等、离散 Fourier 反演及上面的素数子集例子。

| $X$ | $R$ | 直接计算 $C_b(2)$ | 从全部 $G_b$ 恢复 |
|---:|---:|---:|---:|
| 500 | 4 | 241.80408937 | 241.80408937 |
| 2100 | 6 | 627.29065577 | 627.29065577 |

这些数值没有检验渐近误差的大小。在两端短项中用主项直接替代有限和，会改变小窗口中的结果。

**阶段判断。** 两题共享相同的长项序列和同一个总体均方预算。若目标是交叉利用结果，式（8）给出了有方向的入口。最有价值的输入是保留相位的定量信息，尤其是能在式（9）取绝对值之前控制指定频率的误差。单纯提高平均节省、把一个目标改写成全体目标的反演、或者把“每个偶数有表示”当成全部表示数已知，都没有独立证明所需的正余量。
