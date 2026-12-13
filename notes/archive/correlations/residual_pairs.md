# 提高筛点后，真实素性偏差还剩多少

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [乘积直线](../../core/product_lines.md) · [周期标记](periodic_labels.md) · [有限复算](../../../checks/check_product_lines.py)　2026 年 12 月 13 日

**结论。** 在普通行上，能把两端真实素性偏差的一部分单独算出来。差 2 时这部分为负，指定和时符号取决于哪些新筛素数整除目标。把筛点提高到超过任意固定对数幂后，剩余偏差与另一端任意有界短周期函数的相关都很小，后一结论有模数限制。两端同时取剩余偏差时仍缺下界。以下为使用经典分布定理的内部推导，尚待独立复核。

## 1. 保留有限尺度的主项

沿用[乘积直线稿第 1 节](../../core/product_lines.md)。令 $I=(X/2,X]$，$m=rs,\ n=pq=\epsilon m+t$ 都在 $I$ 中，$J$ 为允许的 $m$ 区间，$H=|J|$。取 $(\epsilon,t)=(1,2)$ 或 $(-1,N)$，后一种取任意充分大的偶数 $N$，$X=2N/3$。写
$$
 L=\log X,\quad z=X^{1/3},\quad Y=X^{1/2-1/\log L},\quad
 b=\frac{L}{(\log L)^{3/2}},\quad u=\exp\!\left(\frac{L}{(\log L)^3}\right).
$$
只取不同素数 $z<r,p\le Y$ 且 $(rp,t)=1$，按有序对计。$\sum'$ 遍历这些行及其全部整数位置，暂不筛掉任何位置。记 $P(v)=\mathbf1_{v\ {\rm prime}}$，对 $b\le c\le u$ 令
$$
 g_c=\prod_{\ell\le c}(1-1/\ell)^{-1},\qquad
 x_c(v)=\frac{g_c}{\log v}\mathbf1_{\ell\nmid v\ (\forall\,\ell\le c)},\qquad
 d_c=P-x_c .
$$
$\ell$ 始终指素数。因 $s,q>\sqrt X$ 且 $g_u\ll\log u=o(L)$，这些函数在所用范围内绝对值至多 1。$P,x_c,d_c$ 都在原位置筛排除的整数上为零。定义
$$
 \mathcal T(f,h)=\frac{L^2}{H\mathfrak S(t)}\sum' f(s)h(q),\qquad
 \sigma_c=\prod_{\ell\le c}
 \frac{\ell(\ell-2+\mathbf1_{\ell\mid t})}{(\ell-1)^2},
 \qquad \mathfrak S(t)=\lim_{c\to\infty}\sigma_c .
$$
保留下面的积分，避免把普通的 $O(1/L)$ 近似误差误当成可忽略的任意负对数幂。
$$
 B_X=\frac{L^2}{H}\sum_{r,p}\frac1{rp}
 \int_J\frac{dm}{\log(m/r)\log((\epsilon m+t)/p)} .
$$
由[乘积直线稿式（4）](../../core/product_lines.md)，$B_X=(\log 2)^2+o(1)$。

对每个固定 $A>0$，以下记 $\simeq$ 表示相差 $O_A(L^{-A})$。本稿前两个估计对上述两题都成立，不要求 $(t,\prod_{\ell\le u}\ell)$ 小。对 $b\le c\le e\le u$，
$$
 \mathcal T(P,x_c)\simeq\mathcal T(x_c,P)
 \simeq\mathcal T(x_e,x_c)\simeq\mathcal T(x_c,x_e)
 \simeq B_X\,\sigma_c/\mathfrak S(t). \tag{1}
$$
展开两端的偏差即得
$$
 \boxed{\begin{aligned}
 \mathcal T(d_b,d_b)-\mathcal T(d_u,d_u)
    &\simeq B_X\,\frac{\sigma_u-\sigma_b}{\mathfrak S(t)},\\
 \mathcal T(P,P)&\simeq B_X+\mathcal T(d_u,d_u).
 \end{aligned}} \tag{2}
$$
第二行用到 $\sigma_u/\mathfrak S(t)=1+O((1+L)/u)$，因为大于 $u$ 且整除 $t$ 的素数至多 $O(L)$ 个，其余尾项由平方倒数和控制。等价地，写 $d_b=d_u+(x_u-x_b)$，交叉项都 $\simeq0$，第一行只留下 $x_u-x_b$ 的自相关或自卷积。

**符号与大小。** 若 $b<\ell\le u$ 内没有素数整除 $t$，每个新增因子为 $1-1/(\ell-1)^2$。由素数定理及偏和，$\sum_{b<\ell\le u}(\ell-1)^{-2}\sim1/(b\log b)$。于是式（2）第一行的差为
$$
 -\frac{(\log 2)^2+o(1)}{b\log b}.
$$
这覆盖差 2 及[前稿](periodic_labels.md)的两列指定和。一般的指定和在 $\ell\mid t$ 时新增因子为 $\ell/(\ell-1)$，可能改变符号。

## 2. 如何越过完整周期的长度限制

$u$ 的素数连乘积远大于行长。以下只用短的容斥和。取偶数 $k\sim(\log L)^{3/2}$，记
$$
 D=u^k=\exp(o(L/\log L)).
$$
对不被 $\ell\le c$ 整除的指示，按不同筛素因子的个数分别截到 $k$ 和 $k-1$，得到上下界。每项是 $\mu(d)\mathbf1_{d\mid v}$，$d\le D$。在独立的模素数平均中，若每个坏事件概率至多 $1/(\ell-1)$，两界之差的期望至多
$$
 \frac1{k!}\left(\sum_{\ell\le u}\frac1{\ell-1}\right)^k
 \le\left(\frac{O(\log L)}{k}\right)^k\ll_A L^{-A}. \tag{3}
$$
这里只要求不同素数之间独立，同一素数在两端的条件可以有关联。

**两端都是筛权。** 对每行同时筛 $s,q$，直接按素数取坏事件的并。在两端都筛的素数处，有 $2-\mathbf1_{\ell\mid t}$ 个坏余类，只筛一端时有一个。式（3）的分子内改用 $\sum 2/\ell$ 仍成立。对至多 $k$ 个素数的交集，沿直线参数计数，余类至多 $2^k$ 个。用偏和加入 $g_e g_c/(\log s\log q)$，每个余类以密度乘积分代替的误差为 $O(1)$，因为该权的上界和总变差均有界。总误差 $O(Y^2 D2^k)\ll_A XL^{-A}$。两端都筛的局部比例乘 $g_c^2$ 后给出 $\sigma_c$，只筛一端的额外因子恰好抵消。这证明式（1）的两项筛权公式。

**一端是真素数。** 对 $P(s)x_c(q)$ 只在 $q$ 端截断。因为 $p>D$，条件 $d\mid q$ 等价于 $d\mid\epsilon rs+t$。固定 $r,p,d$ 后，需要 $s$ 为素数，同时
$$
 s\equiv-\epsilon t/r\bmod p,\qquad d\mid\epsilon rs+t,\qquad s\in J/r .
$$
先处理模 $p$ 的主特征，即去掉第一个同余并乘 $1/(p-1)$，因 $s>p$ 自动与 $p$ 互素。若 $(d,t)>1$ 则没有解。其余 $d$ 各指定一个单位类。对固定 $r$，由 [Bombieri–Vinogradov 定理，定理 17](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)及偏和，所有 $d\le D$ 的素数计数误差绝对值之和为 $O_A((X/r)L^{-A})$，因 $D=(X/r)^{o(1)}$。对积分端点逐点用该界再积分即可。去掉素数幂及加入 $g_c/\log q$ 不影响精度。再求和用 $\sum_r1/r,\sum_p1/p\ll1$。将 $1/(p-1)$ 换成 $1/p$ 的损失也可吸收。

主项中 $\ell\nmid t$ 的坏概率为 $1/(\ell-1)$，$\ell\mid t$ 时为零。由式（3）补全乘积得到
$$
 g_c\prod_{\ell\le c,\ \ell\nmid t}\left(1-\frac1{\ell-1}\right)=\sigma_c.
$$
非主特征按下一节式（4）对每个 $d$ 求和。交换两端时将 $t$ 换成 $-\epsilon t$，局部条件不变。

## 3. 对任意周期函数统一处理非主特征

用二进块 $r\asymp R,p\asymp Q$，记 $U=X/R$。设 $|a_s|\le1$，每行给出任意模 $M$ 函数 $|G_{rp}|\le1$，$M<z$。令 $a_{rp}^*=-\epsilon t/r\bmod p$，定义
$$
 E_{rp}=\sum_{s\in J/r}a_s G_{rp}(s)
 \left(\mathbf1_{s\equiv a_{rp}^*\bmod p}
 -\frac{\mathbf1_{p\nmid s}}{p-1}\right).
$$
逐行乘上上界和总变差均为 $O(1)$ 的光滑权也允许。则
$$
 \frac{\sum_{\rm block}|E_{rp}|^2}{RQ(U/Q)^2}
 \ll M L^2\left(\frac1R+\frac1Q+\frac{Q^2}{X}+\frac{RQ}{X}\right). \tag{4}
$$
这是[乘积直线稿第 3 节](../../core/product_lines.md)的变体。先按 $s\bmod M$ 分开，Cauchy 只损失因子 $M$，去掉了随行变化的 $G_{rp}$。对每类 $j$，系数固定为 $a_s\mathbf1_{s\equiv j\bmod M}$。由偏和可取所有子区间上的最大偏差。固定 $p$ 后每个非零目标类出现至多 $O(1+R/Q)$ 次。对每个子区间作二进分段再用 Cauchy，放宽到所有标准段后，对目标类求平方和。模 $p$ 的特征正交给出因子 $1/(p-1)$，非主特征均本原。用[乘法大筛，命题 10](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，每层对标准段及 $j$ 合计的系数平方和至多 $O(U)$。故分子至多
$$
 O\big(M L^2(1+R/Q)(U+Q^2)U/Q\big),
$$
即得式（4）。第 2 节取 $M=d$，$G_{rp}=\mathbf1_{d\mid\epsilon rs+t}$，$a_s=P(s)$。由 $Q^2/X,RQ/X\le\exp(-2L/\log L)$，再用 Cauchy 求绝对值之和，即便付出 $D$ 个模数和 $O(L^2)$ 个块，仍是 $O_A(XL^{-A})$。至此式（1）得证。

## 4. 剩余偏差对短周期测试有多小

另取整数 $M\le\exp(L/\log L)$ 且 $(M,t)\le L^C$，$C$ 为任意固定常数。周期不必是素数连乘积。则
$$
 \boxed{\frac{L^2}{H\mathfrak S(t)}
 \sum_{j\bmod M}\left|\sum_{q\equiv j\bmod M}' d_u(s)\right|
 \ll_{A,C} L^{-A}.} \tag{5}
$$
交换 $s,q$ 也成立。这等价于对所有 $|G|\le1$ 的模 $M$ 函数一致有 $\mathcal T(d_u,G)\simeq0$，取各类内和的符号即可。这里 $G$ 在所有行共用。若保留原位置筛，则把 $M$ 换为它与原筛周期的最小公倍数，并重新检查两条模数条件。

**小模数上的偏差。** 设 $B$ 固定。对 $d\le L^B$ 的任一余类 $j$ 和 $s\asymp U$ 内任一区间 $K$，
$$
 \sum_{s\in K,\ s\equiv j\bmod d}d_u(s)\ll_{A,B} U L^{-A}. \tag{6}
$$
非单位类两项均为零。单位类上的素数由 [Siegel–Walfisz 定理，习题 64](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)给出主项 $\varphi(d)^{-1}\int_K dv/\log v$。筛权按第 2 节容斥，只筛不整除 $d$ 的素数，端点误差至多 $O(D)$。因 $u>L^B$，主项系数为
$$
 \frac{g_u}{d}\prod_{\ell\le u,\ \ell\nmid d}(1-1/\ell)=\frac1{\varphi(d)}.
$$

**去掉模 $p$ 的约束。** 在式（4）中取 $a_s=d_u(s)$，$G_{rp}(s)=G(p^{-1}(\epsilon rs+t))$，逆元取模 $M$。当前 $M$ 的上限仍留出指数节省。主特征中可将 $\mathbf1_{p\nmid s}/(p-1)$ 换成 $1/p$，每行误差 $O(U/Q^2+1/Q)$。补回 $r=p$ 的主特征项至多 $O(X/z)$。在每个块内将 $r$ 分成相对宽度至多 $L^{-F}$ 的 $O(L^F)$ 段，每段固定一个代表值替代 $J/r$ 中的 $r$，得到不随行变化的区间 $K$。只改变端点，块内误差 $O(XL^{-F}+R)$，$F$ 可任意取大。下文只需估计
$$
 \frac1{RU}\sum_{r\ {\rm 在段内}}\sum_{s\in K}d_u(s)
 \sum_{p\ {\rm 在块内}}\frac1p G(p^{-1}(\epsilon rs+t)).
$$
这里 $r,p$ 仍各自只取与 $t$ 互素的指定范围素数。若此式对每个固定幂次都小于相应负对数幂，就能支付分段及分块的损失，因为 $RU=X$。

**按频率分母处理。** 记 $e(y)=\exp(2\pi i y)$，令
$$
 f(\xi)=U^{-1}\sum_{s\in K}d_u(s)e(s\xi),\qquad
 \widehat G(\xi)=M^{-1}\sum_{v\bmod M}G(v)e(-v\xi).
$$
将 $G$ 展开，每个 $p$ 把频率重排为 $p a/d$，其中 $d\mid M$、$a\in U_d=(\mathbb Z/d\mathbb Z)^\times$。分母 $d$ 的贡献为
$$
 \sum_{a\in U_d}e(at/d)
 \left(\frac1R\sum_r f(\epsilon ra/d)\right)
 \left(\sum_p\frac1p\widehat G(pa/d)\right).
$$
$d\le L^B$ 时，式（6）按余类相加即可支付 $O(L^{2B})$ 个频率，包含常数项。

对其余分母，记 $E_f(d)=\sum_{a\in U_d}|f(a/d)|^2$，$E_G$ 同样定义。由于 $M<U$，按 $s\bmod M$ 聚合后 Parseval 给出
$$
 \sum_{d\mid M} E_f(d)
 =\frac{M}{U^2}\sum_{j\bmod M}
 \left|\sum_{s\in K,\ s\equiv j\bmod M} d_u(s)\right|^2\ll1,
 \qquad \sum_{d\mid M} E_G(d)\le1 .
$$
$r,p$ 的权分别为 $1/R,1/p$，在模 $d$ 的每个单位类上总权都 $\ll1/d$，因为 $d\le M<z$。故[周期标记稿式（3）](periodic_labels.md)中的两个乘子平方和参数均为 $O(1)$。该式的特征展开对未归一化权同样成立，以上贡献的绝对值至多
$$
 O\left(\sqrt{\frac{d}{\varphi(d)\varphi(d/(d,t))}}\,
 \sqrt{E_f(d)E_G(d)}\right)
 \ll \frac{L^{1+C/2}}{\sqrt d}\sqrt{E_f(d)E_G(d)} .
$$
用 Cauchy 对 $d>L^B$ 求和，得到 $O(L^{1+C/2-B/2})$。先按目标精度选 $F$，再选足够大的 $B$，最后在式（6）取足够高的精度，式（5）成立。若 $(M,t)$ 很大，上述相位界可能失效，式（1）、（2）不受此限制。

**可以扣除各余类的均值。** 在 $q\equiv j\bmod M$ 的 $n_j$ 个位置内，记 $d_u(s),d_u(q)$ 的均值分别为 $\alpha_j,\beta_j$，空类取零。记 $j(q)=q\bmod M$。由 $|\beta_j|\le1$，式（5）控制了 $\sum_j n_j\alpha_j\beta_j$ 的归一化值。因此
$$
 \mathcal T(d_u,d_u)
 \simeq\frac{L^2}{H\mathfrak S(t)}\sum'
 (d_u(s)-\alpha_{j(q)})(d_u(q)-\beta_{j(q)}). \tag{7}
$$
也可改按 $s$ 分组。两种分组各自成立，不能据此按 $(s,q)$ 的余类对同时分组。[行内频率分析](row_spectrum.md)在较小的模数范围内另用加法大筛处理逐行的余类对。

## 5. 有限样本与剩下的问题

[复算脚本](../../../checks/check_product_lines.py)仍取 $Y=3\lfloor X^{1/3}\rfloor/2$，在 $(sq,6)=1$ 的同一批位置上比较筛点 3 与 7。下表用实际的 $\mathcal T(x_3,x_3)$ 作分母。第一列差额取 $\mathcal T(d_3,d_3)-\mathcal T(d_7,d_7)$，第二列取 $\mathcal T(x_7,x_7)-\mathcal T(x_3,x_3)$。脚本另从两个混合项独立核对两列之和。

| $X$ | 目标 | 位置数 | 偏差之差 | 筛权之差 | $\sigma_7/\sigma_3-1$ | 余类均值贡献 |
|---|---|---:|---:|---:|---:|---:|
| $2^{30}$ | 差 2 | 272403 | −0.085800 | −0.088533 | −0.088542 | 0.000052 |
| $2^{30}$ | 指定和 | 544842 | −0.086744 | −0.087962 | −0.088542 | 0.000048 |
| $5\cdot2^{27}$ | 指定和 | 386190 | +0.217040 | +0.215147 | +0.215278 | 0.000019 |

前两行的局部比值为 $(15/16)(35/36)-1$，末行因 $5\mid t$ 改为 $(5/4)(35/36)-1$。最后一列按 $q\bmod35$ 分组，取 $d_7$，列出式（7）扣掉的均值乘积之和与 $\sum' x_3(s)x_3(q)$ 的比值。有限样本只核对分解和数值，未验证渐近误差。

**仍需估计的量。** 对普通行，式（2）把真实半素数配对的正比例下界归结为 $\liminf\mathcal T(d_u,d_u)>-(\log 2)^2$。式（5）即使允许读完所有余类再挑选符号，也只控制一个短周期上的测试。要用它替换另一端的 $d_u$，还须独立控制替换误差。一个具体问题是能否估计同一余类内部偏差的相关。补回较小素因子超过 $Y$ 的尾部和比较[同窗口扣减量](../../core/composite_pairs.md)也仍需单独处理，任意对数精度只针对这里的普通行。
