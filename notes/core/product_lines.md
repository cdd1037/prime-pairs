# 两个乘积方程 · 每条直线上还缺什么

2026 年 12 月 13 日 · [研究总纲](../../RESEARCH.md) · [合数配对](composite_pairs.md) · [整数核验](../../checks/check_product_lines.py)

**结论与范围。** 固定每个乘积中较小的素因子后，差 2 和指定和都化为一条直线上的两个素性条件。在每条线上，已知两个条件分别满足的次数，可以计算随机错开位置时的平均重合数。把这些平均值相加，以前稿的单位归一化，本稿推导得到 $(\log 2)^2+o(1)$。真实重合数还要加上两个素性指示在同一位置的偏差乘积之和。这个和的符号仍未控制。

第 1 节是代数恒等式。第 2 至 4 节为使用经典平均分布定理的内部推导，尚未独立复核。第 5 节说明只知道每条线的两端次数会丢掉什么。没有假定两个素性条件独立。

## 1. 固定两个较小因子

沿用[前稿](composite_pairs.md)的窗口。令 $I=(X/2,X]$，$m=rs$，$n=pq=\epsilon m+t$，要求 $m,n\in I$。令 $J$ 为允许 $m$ 的实区间，$H$ 为其长度。$J'$ 是对应的 $n$ 区间。两种情形分别是
$$
 (\epsilon,t)=(1,2),\qquad (\epsilon,t)=(-1,N),\quad X=2N/3\ \text{且 }N\text{ 为偶数}.
$$
记 $L=\log X$，$z=X^{1/3}$。先限制素数 $r,p$ 落在 $(z,Y]$，$2Y^2<X$，且 $r\ne p,\ (rp,t)=1$。于是 $s,q>Y$，大小次序唯一。由
$$
 s_0\equiv-\epsilon t r^{-1}\pmod p,\quad
 q_0=\frac{\epsilon rs_0+t}{p}
$$
得到全部整数解
$$
 s=s_0+pj,\qquad q=q_0+\epsilon rj,\qquad r(s_0+pj)\in J.
$$
若 $r=p$ 必有 $r\mid t$。若 $r\mid t$ 或 $p\mid t$，两端乘积有公共素因子。在上述大小范围内，四个因子均为素数时只能是 $r=p\mid t$。这些特殊配对在第 4 节单列。

取 $W$ 为小于 $z$ 的若干素数的乘积。只保留 $(sq,W)=1$ 的位置，记个数为 $K_{rp}$。令 $a_j=\mathbf1_{s\ {\rm prime}}$，$b_j=\mathbf1_{q\ {\rm prime}}$，在保留位置上记
$$
 A_{rp}=\sum_j a_j,\qquad B_{rp}=\sum_j b_j,\qquad T_{rp}=\sum_j a_j b_j .
$$
省略下标，有
$$
 T=\frac{AB}{K}+\sum_j(a_j-A/K)(b_j-B/K). \tag{1}
$$
空行两项都记零。第一项也是固定两侧次数、把一侧在本行均匀随机置换时的期望。第二项记作 $E_{rp}$，是该行的协方差乘 $K$。式（1）对真实整数逐行成立。

## 2. 局部条件和单侧次数

只在渐近推导中取
$$
 w=\frac{L}{(\log L)^2},\quad W=\prod_{\ell\le w}\ell,\quad
 Y=X^{1/2-1/\log L},\quad g=\frac W{\varphi(W)} .
$$
$\ell$ 遍历素数。由素数定理 $\log W=O(w)$，而 $X/Y^2=\exp(2L/\log L)$，后者超过 $W$ 的任何固定次幂。下文极限均指充分大的 $X$。

模 $\ell\mid W$ 时，$s=0,q=0$ 各排除一个余类，两者重合恰当 $\ell\mid t$。记
$$
 V=\prod_{\ell\le w}\left(1-\frac{2-\mathbf1_{\ell\mid t}}{\ell}\right),
 \qquad \sigma_W=g^2V .
$$
每个完整周期恰有 $WV$ 个允许位置。因此
$$
 K_{rp}=\frac{H}{rp}V+O(W),\qquad
 \sigma_W=(1+o(1))\mathfrak S(t). \tag{2}
$$
这里 $\mathfrak S(t)$ 是[统一归约](unified_pairs.md)的奇异级数。补全乘积时，不整除 $t$ 的尾项由 $\sum_{\ell>w}O(1/\ell^2)$ 控制。整除 $t$ 的部分在 $w<\ell\le L$ 上由素数倒数和给出 $o(1)$，在 $\ell>L$ 上至多有 $O(L/\log L)$ 项，每项 $O(1/L)$。因此对变化的 $N$ 也一致。

写 $L_r=\log(X/r),\,L_p=\log(X/p)$。单侧次数的近似值为
$$
 A^*_{rp}=\frac{HVg}{rpL_r},\qquad B^*_{rp}=\frac{HVg}{rpL_p}.
$$
以下只在非特殊的 $(r,p)$ 上求和。第 3 节给出以下分块估计。取 $r\asymp R,p\asymp P$，可截断在 $(z,Y]$ 内，令 $U=X/R$。则对任意固定 $D>0$，一侧有
$$
 A_{rp}=A^*_{rp}(1+O(1/L))+\eta_{rp},\qquad
 \sum_{\rm block}|\eta_{rp}|^2\ll_D L^{-D}RP(U/P)^2 . \tag{3}
$$
另一侧交换 $R,P$ 即可。这里的平均只改变两个素因子，目标差或和始终固定。

## 3. 为什么可以平均两个小因子

**先对模 $p$ 分离主特征。** 固定 $r,p$。因 $p\nmid W$，在 $s\equiv-\epsilon t/r\bmod p$ 上，$(q,W)=1$ 等价于 $(\epsilon rs+t,W)=1$。$s$ 为素数时自动与 $W$ 互素。对 $h=r\bmod W$ 定义
$$
 c_h(s)=\mathbf1_{s\ {\rm prime}}\mathbf1_{(\epsilon hs+t,W)=1}.
$$
在 $s\in J/r$ 内，$s>p$。由特征正交，主特征贡献为
$$
 \frac1{p-1}\sum_{s\in J/r} c_h(s).
$$
把第二个指示按 $d\mid W$ 容斥。若 $(d,t)>1$，相应素数和为零。否则用[素数的 Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)，因 $W=U^{o(1)}$，对每个 $r$ 的容斥误差总和为 $O_D(U/(\log X)^D)$，可取任意高的 $D$。主项为
$$
 \frac1{p-1}\int_{J/r}\frac{du}{\log u}
 \prod_{\substack{\ell\le w\\\ell\nmid t}}\left(1-\frac1{\ell-1}\right).
$$
乘积等于 $Vg$，积分为 $H/(rL_r)\,(1+O(1/L))$。这给出式（3）的第一项，主特征的对数误差可并入 $\eta$。

**非主特征的平方和。** 对固定 $h$，先把可变区间 $J/r$ 放宽为对 $[1,O(U)]$ 内子区间的最大偏差。固定 $p$ 后，映射 $r\mapsto-\epsilon t/r\bmod p$ 在非零余类上是双射，每个目标余类出现至多 $O(1+R/P)$ 次。区间最大值用二进分段处理。任一子区间由 $O(L)$ 个标准块组成。先对这些块用 Cauchy，再放宽为全部标准块的平方和，才对所有非零余类用特征正交。模 $p$ 的非主特征全为本原特征，得到因子 $1/(p-1)\ll 1/P$。

对每个标准块使用[乘法大筛，命题 10](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。每层的系数平方和至多 $O(U)$，共 $O(L)$ 层。最后对 $h$ 的至多 $W$ 种取值相加，得到
$$
 \sum_{\rm block}|\eta^{\rm nonprincipal}_{rp}|^2
 \ll W L^2(1+R/P)\frac{(U+P^2)U}{P}.
$$
除以 $RP(U/P)^2$，右侧至多为常数倍的
$$
 W L^2\left(\frac1R+\frac1P+\frac{P^2}{X}+\frac{RP}{X}\right).
$$
由于 $R,P\gg X^{1/3}$ 且 $R,P\le Y$，此量小于任意固定负对数幂。反向由 $m=\epsilon n-\epsilon t$ 同样处理，式（3）成立。

## 4. 能确定的平均量与仍未知的偏差

由式（2），$K_{rp}\gg H/(rp g^2)$。式（3）的均方误差可用 Cauchy 转到乘积。具体地，在每个块上 $K_{rp}\asymp HV/(RP)$，$A^*,B^*\ll HVg/(RPL)$。展开 $AB/K$，含一个或两个 $\eta$ 的项取绝对值求和，由式（3）及 $g\ll\log w$ 均为 $O_D(XL^{-D})$，可支付 $O(L^2)$ 个块。其余相对误差为 $O(1/L)+o(1)$。从而
$$
 \frac{L^2}{H\mathfrak S(t)}
 \sum_{r,p}\left|\frac{A_{rp}B_{rp}}{K_{rp}}-
 \frac{H\sigma_W}{rpL_rL_p}\right|=o(1).
$$
由素数倒数和及偏和，
$$
 \sum_{z<r\le Y}\frac{L}{rL_r}
 =\int_{1/3}^{1/2}\frac{du}{u(1-u)}+o(1)=\log 2+o(1).
$$
对角 $r=p$ 及整除 $t$ 的大素数对这个乘积主项只贡献 $o(1)$。因此
$$
 \frac{L^2}{H\mathfrak S(t)}\sum_{r,p}\frac{A_{rp}B_{rp}}{K_{rp}}
 =(\log 2)^2+o(1). \tag{4}
$$

**补回窗口。** 在归一化后的真实配对数中，$r=p\mid t$ 的特殊项可忽略。这样的素数只有 $O(1)$ 个，每个贡献至多 $O((X/z+1)L^2)$ 的对数权。还要检查较小因子超过 $Y$ 的尾部。对任意固定 $0<\delta<1/6$，充分大时这部分总包含在一端的较小因子超过 $X^{1/2-\delta}$ 的集合中。该端仍为半素数，故其权重可用[前稿](composite_pairs.md)的 $B_{1/2-\delta}$。另一端只要求通过 $X^{1/3}$ 筛选。用前稿第 2 节的单端线性上筛，两个方向各至多
$$
 4\int_{1/2-\delta}^{1/2}\frac{du}{u(1-u)}+o_\delta(1).
$$
两侧的 $o_\delta(1)$ 指固定 $\delta$ 后令 $X\to\infty$。再令 $\delta\downarrow0$ 即可。这里仅尾部的处理依赖前稿的线性筛输入。前稿也给出 $C_{1/3}=O(1)$，所以把 $\log m\log n$ 换成 $L^2$ 的相对误差 $O(1/L)$ 可吸收。

令 $\mathcal E_{\epsilon,t}=L^2\sum E_{rp}/(H\mathfrak S(t))$。按式（1）、（4）有
$$
 C_{1/3}=(\log 2)^2+\mathcal E_{\epsilon,t}+o(1),\qquad
 [f,f]=(\log 2)^2+\mathcal E_{\epsilon,t}-D_{1/3}+o(1). \tag{5}
$$
式中 $f$ 是真实素数上的对数权。$(\log2)^2\approx0.48045$ 是平均重合量的主系数，不能用作 $C_{1/3}$ 的下界。即使能证明 $\mathcal E_{\epsilon,t}=o(1)$，仍要和同窗口内的 $D_{1/3}$ 比较。用前稿的 $D_{1/3}\le4\log 2+o(1)$ 还不够。

## 5. 保留每条线的两端次数是否足够

只保留每条线上的 $K,A,B$，允许分别在该行的 $K$ 个位置重新放置两个二值标记。重合数恰好能取到以下区间的每个整数，
$$
 \max(0,A+B-K)\le T\le\min(A,B).
$$
固定第一个标记集合后，从中选 $T$ 个位置，从其余位置选 $B-T$ 个即可。

**渐近时每条普通行都允许零重合。** 对于任意固定 $c>1$，再看 $w<\ell\le w^c$ 的素数。这些素数均小于 $r,p,s,q$。在已保留的 $K$ 个位置中，对这些素数的任意平方自由乘积 $d$，由中国剩余定理，
$$
 \#\{j:d\mid s\}=K/d+O(W)
$$
因为每个允许的模 $W$ 余类内仅需指定一个模 $d$ 余类。对 $q$ 同理。对 $s$ 取到第 $2h$ 层的容斥上界，误差除以 $K$ 后为 $O_h(W(1+w^c)^{2h}/K)=o(1)$，在所有普通行上一致。用素数倒数和，固定 $h,c$ 后得到
$$
 \limsup_{X\to\infty}\max_{r,p}\frac{A_{rp}}{K_{rp}}
 \le\sum_{j=0}^{2h}\frac{(-\log c)^j}{j!}.
$$
令 $h\to\infty$ 得 $1/c$，再令 $c\to\infty$。对 $B/K$ 也成立。故充分大时每条普通行均有 $A+B\le K$。可以在每行同时把重合数置零，保留所有行的两侧次数和式（4）的平均量。

**限制。** 这种重新放置允许同一个整数在不同行被赋予不同标记，也不要求新标记保留 $W$ 以外的整除信息。它只检验逐行次数的辨别能力，并未构造真实素数的反例。后续[跨行检验](../archive/correlations/shared_labels.md)在两题共用同一整数标记的条件下，比较精确的次数奇偶性与允许整数误差时的结果。

## 6. 有限核验

[脚本](../../checks/check_product_lines.py)分别用筛表分解全部整数、用模逆枚举直线。检查两个方向、共同素因子、周期长度、逐行分解及允许重合范围。有限样本取 $W=6$，$Y$ 如表，独立于渐近选参。下表是普通行上的无权计数，平均量按每行 $AB/K$ 求和。

| $X$ | $Y$ | 目标 | 真实重合数 | 平均量 | 只保留次数时的范围 |
|---:|---:|---|---:|---:|---:|
| $10^6$ | 300 | 差 2 | 421 | 444.076 | 167 至 759 |
| $10^6$ | 300 | 和 1500000 | 1042 | 915.829 | 138 至 1876 |
| $10^7$ | 320 | 差 2 | 302 | 360.236 | 0 至 960 |
| $10^7$ | 320 | 和 15000000 | 792 | 697.953 | 0 至 2056 |

另取 $X=1010000$、$Y=300$、$N=1515000$，确认截断内除 1040 个普通配对外还有 228 个共用较小素因子的配对。样本没有验证渐近估计，也不能从两种偏差的符号推断两题存在相反偏置。
