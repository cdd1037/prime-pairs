# 模 421 下，共用一个素数的差与和

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [幂剩余检验](power_residues.md#只用一个固定周期)　2026 年 12 月 13 日

令 $U$ 为模 421 的 96 个原根，即上稿中避开二、三、五、七次幂的类。以下只计真实素数。研究一个比单独的受限哥德巴赫表示更强的问题，要求同一个 $p$ 同时参与
$$
 p+q=N,\qquad p'=p+h,\qquad p,p',q\in(N/3,2N/3),\qquad
 p,p',q\bmod421\in U. \tag{1}
$$

**结果与边界。** 第 2、3 节推导出存在固定的 $H$，对几乎所有偶数 $N$，式（1）有 $0<h\le H$ 的解。甚至可预先指定任意相容的 $p,q$ 两个模 421 类，并让 $p'$ 与 $p$ 同类。这里的 $h$ 是 421 的倍数，不能取成 2。若另走一条路令 $h=\pm2$，不再要求同类，第 1 节证明仍有 8 个模 2526 的偶数类根本无解。这个障碍只针对共用素数且三端受限的要求。渐近推导待独立复核。

## 1. 强行指定差 2 会失去哪几类

记 $T=\{a\in U:a+2\in U\}$，有 $|T|=22$。若 $p$ 是孪生对的较小端，则 $p\equiv2\bmod3$，$p\bmod421\in T$。若是较大端，则 $p\equiv1\bmod3$，$p\bmod421\in T+2$。这里 $N$ 充分大，三端均大于 421。分别枚举得到
$$
 (\mathbb Z/421)\setminus(T+U)=\{97,147,272,322\}=:E,\qquad
 (\mathbb Z/421)\setminus(T+2+U)=E+2.
$$
两集合不交。但 $N\equiv1\bmod3$ 时，若用较大端，$q$ 就是 3 的倍数，故只能用较小端。$N\equiv2\bmod3$ 时相反。于是对偶数 $N$，两种方向都被排除恰好发生在以下八类（仅就模 3、421 而言）
$$
 N\bmod2526\in\{322,568,1114,1166,1360,1412,1958,2204\}. \tag{2}
$$
这占全部偶数的 $8/1263$。其他素数 $r\ge5$、$r\ne421$ 上，$p,p+h,N-p$ 最多禁去三个剩余类。故其余偶数没有单个素数造成的局部障碍。仅要求 $p+q=N$ 时，模 421 的每种和都有至少 9 个有序类对，式（2）不能用来反驳原猜想。

~~~python
U = {a for a in range(1, 421)
     if all(pow(a, 420 // l, 421) != 1 for l in (2, 3, 5, 7))}
T = {a for a in U if (a + 2) % 421 in U}
E = set(range(421)) - {(a + b) % 421 for a in T for b in U}
assert len(T) == 22 and E == {97, 147, 272, 322}
assert [n for n in range(0, 2526, 2)
        if all(n % 3 == (2 + s) % 3 or (n - s) % 421 in E for s in (0, 2))
        ] == [322, 568, 1114, 1166, 1360, 1412, 1958, 2204]
~~~

## 2. 先找有邻近素数的首端

令 $X\le N\le1.1X$，$L=\log X$，$w=\log L$，$W=\prod_{r\le w}r$，乘积只遍历素数。由素数定理 $W=L^{1+o(1)}$。以下 $k$ 是足够大的固定整数，取
$$
 D=421\prod_{r\le 2k}r,\quad h_i=iD\quad(0\le i<k),\quad H=(k-1)D .
$$
固定偶数类 $R\bmod W$ 和 $a,b\in U$，$a+b\equiv R\bmod421$。充分大时 $421\mid W$。选 $1\le c\le W$，满足
$$
 c\equiv a\bmod421,\qquad
 (c+h_i,W)=(R-c-h_i,W)=1\quad(0\le i<k). \tag{3}
$$
模 421 由 $a,b$ 保证。其余 $r\le2k$ 时只禁 $0,R$，模 2 这两类重合。更大的素数至多禁 $2k$ 类。中国剩余定理给出所需 $c$。**同一类内所有 $N$ 共用这个选择。**

令 $Y=X/W$，$x=\lfloor0.43Y\rfloor$，在 $x\le u<1.2x$ 上取 $L_i(u)=Wu+c+h_i$。它们的值在 $(0.42X,0.53X)$ 内，故对整个目标段，$L_i(u)$ 与 $N-L_i(u)$ 均在中央窗口内。下面得到某一对 $i<j$ 以及集合 $\mathcal A$，其每个 $u$ 都使 $L_i(u),L_j(u)$ 为素数，且
$$
 M=|\mathcal A|\gg_k Y/L^k,\qquad
 P^-\left(\prod_{\nu=0}^{k-1}L_\nu(u)\right)\ge x^\rho\quad (u\in\mathcal A), \tag{4}
$$
其中 $P^-$ 表示最小素因子，$\rho>0$ 固定。$i,j$ 可随 $X,R,a,b$ 变化。

**所用多维筛。** 用 [Maynard《Dense clusters of primes in subsets》定理 3.1 及证明式（6.2）至（6.12）](https://arxiv.org/pdf/1405.2593#page=8)，取其 $B=1,\theta=1/3,\delta=1/2$，底集为上述短一些的固定比例区间。逐项核对假设如下。

* $r\mid W$ 时由式（3）无禁根，$r>w$ 时至多 $k<r$ 个根。系数为固定对数幂以内，线性式互不成比例。区间分布的两项要求由取整即得。
* 对 $u\bmod d$ 的允许类，相应素数落在模 $Wd$ 的一个既约类，所需相对分母是 $\varphi(Wd)/\varphi(W)$。因 $Wd\le Wx^{1/3}\le X^{0.4}$，[Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)对区间两端作差，给出任意固定对数精度。模 $W$ 的总数用 [Siegel–Walfisz 定理](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)，误差乘 $\sum_{d\le x^{1/3}}\varphi(W)/\varphi(Wd)\ll L$ 仍可吸收。每式的素数个数乘 $\varphi(W)/W$ 后渐近于区间整数个数除以 $L$。
* 取固定 $k$ 使原证明保证至少两式为素数。这里需要其证明中更具体的正贡献集合。式（6.2）每出现一个小于 $x^\rho$ 的素因子就扣 $k$，因此正贡献点还满足式（4）的粗糙性。对这些点使用原式（6.3）的逐点权重上界和式（6.11）的总和下界，得 $\gg_k Y/L^k$ 个点。按至多 $\binom{k}{2}$ 对下标取出现次数最多的一对。

## 3. 让同一个首端参与指定和

**先防止首端过度集中。** 对任意固定 $B_0$，$d\le L^{B_0}$ 且 $(d,W)=1$ 时，记 $M_z$ 为 $\mathcal A$ 落在 $z\bmod d$ 的个数。由式（4），
$$
 \max_z M_z\ll_{k,B_0} \frac{M}{d}(\log w)^k
                     \left(\frac d{\varphi(d)}\right)^k. \tag{5}
$$
确实，令 $u=z+dv$，上筛所有 $k$ 个式子。对 $r\nmid Wd$，因 $r>w$ 且 $r\nmid(h_i-h_j)$，禁去恰好 $k$ 个类。忽略 $r\mid Wd$ 的限制。用[筛法基本引理，推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，水平 $x^{1/4}$，筛至 $x^{\min(\rho/2,1/40)}$。平方自由模数 $s$ 的余项至多 $O(k^{\omega(s)})$，合计 $O_k(x^{1/4+o(1)})$。由 $1-k/r\le(1-1/r)^k$ 和梅滕斯乘积，主项上界为常数倍
$$
 \frac{Y}{d}\left(\frac{\log w}{L}\frac d{\varphi(d)}\right)^k.
$$
结合式（4）得式（5）。这里需要全部 $k$ 式都没有小素因子，只用两式的素性会损失 $L^{k-2}$。

**再估计补数为素数的次数。** 取 $1\le b_0\le W$，$b_0\equiv R-c-h_i\bmod W$，故 $(b_0,W)=1$ 且 $b_0\equiv b\bmod421$。令
$$
 s_N=(N-c-h_i-b_0)/W,\qquad J=\lceil2Y\rceil,\qquad
 g(v)=\frac{\varphi(W)}W\mathbf1_{Wv+b_0\ \mathrm{为素数}}\log(Wv+b_0).
$$
当 $u\in\mathcal A$ 时，$1\le s_N-u\le J$，且 $W(s_N-u)+b_0=N-L_i(u)$。目标是证明
$$
 \sum_{\substack{X\le N\le1.1X\\N\equiv R\bmod W}}
 \left|\sum_{u\in\mathcal A}g(s_N-u)-M\right|^2
 \ll_k YM^2\left(L^{-2}+\frac{(\log w)^k}{\sqrt w}\right). \tag{6}
$$

写 $e(t)=\exp(2\pi it)$，$F(\alpha)=\sum_{u\in\mathcal A}e(u\alpha)$，
$G(\alpha)=\sum_{1\le v\le J}g(v)e(v\alpha)$，$V(\alpha)=\sum_{1\le v\le J}e(v\alpha)$。不同 $N$ 对应不同 $s_N$，故由 Parseval，式（6）左端至多为 $\int_0^1|F|^2|G-V|^2\,d\alpha$。

1. **次弧。** 取 $Q=L^{B_0}$，$B_0$ 依赖 $k$ 且足够大。主弧为既约分数 $a/d$、$d\le Q$ 周围半径 $Q/Y$ 的弧，在单位圆上互不相交。弧外 $|G|+|V|\ll_k Y/L^{k+3}$。对 $V$ 用几何级数。对 $G$ 展开模 $W$ 的剩余类，用[素数次弧估计，命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)，频率是 $(\alpha+j)/W$。若其中之一在分母 $\le L^C$、半径 $L^C/X$ 的弧内，则 $\alpha$ 在上述主弧内，只需 $B_0>C$。取次弧节省足以支付 $W\le L^2$ 和去掉高次幂的误差。用 $\int|F|^2=M$ 及式（4），这部分为 $O_k(YM^2/L^2)$。
2. **主弧系数。** 对 $\alpha=a/d+\beta$，按 $v\bmod d$ 分组，用 Siegel–Walfisz 定理及分部求和得
   $$
   G(\alpha)=\frac{\varphi(W)}{\varphi(Wd)}
   \sum_{\substack{z\bmod d\\(Wz+b_0,d)=1}}e(az/d)\,V(\beta)
   +O_k(Y/L^{k+3}).
   $$
   这里 $Wd$ 和 $1+J|\beta|$ 都是固定对数幂以内，定理误差可预留任意对数精度。$d=1$ 时主项与 $V$ 抵消。$d>1$ 时 $|V(\alpha)|\ll d$。若 $(d,W)>1$，共有素因子的整个素数幂分量上没有禁类，完全指数和为零。若 $(d,W)=1$，平移变量后得到拉马努金和，系数绝对值为 $|\mu(d)|/\varphi(d)$，此时 $d>1$ 必有 $d>w$。所有逐点误差再用 $\int|F|^2=M$ 即可。
3. **同分母合计。** 固定 $\beta$，由正交性和式（5），
   $$
   \sum_{a\bmod d}|F(a/d+\beta)|^2
   \le d\sum_{z\bmod d}M_z^2
   \ll_k M^2(\log w)^k(d/\varphi(d))^k .
   $$
   由 $\int_0^1|V|^2=J$，余下主弧合计至多为常数倍
   $$
   YM^2(\log w)^k\sum_{d>w}\frac{(d/\varphi(d))^{k+2}}{d^2}
   \ll_k YM^2(\log w)^k/\sqrt w ,
   $$
   最后用固定 $k$ 下 $(d/\varphi(d))^{k+2}\ll_k d^{1/2}$。这就给出式（6）。

因此每个 $R,a,b$ 下，除 $o_k(Y)$ 个目标外，加权和至少为 $M/2$。误差界一致，合计至多 $W\cdot96^2$ 组，故例外总数为 $o(X)$。每个命中的 $u$ 给出
$$
 p=L_i(u),\quad p'=L_j(u),\quad q=N-p,\quad h=h_j-h_i.
$$
因 $g(v)\ll L$，至少有 $\gg_k Y/L^{k+1}$ 个不同的 $p$。按固定比例分段即可得到开头的几乎所有偶数结论。以 $p$ 为首端的差也只有 $D,2D,\ldots,(k-1)D$ 这些可能值，故其中至少一个固定差在无界尺度上反复出现。这个推导借用了多维筛和圆法，未核定新颖性。

**有限核对。** 对 $W=2,6,30,210$，分别取 $b_0=1,W-1$（$W=2$ 两次相同），遍历 $1\le d\le64$ 及既约分子。直接对允许类求指数和，10080 次计算的主弧系数绝对值与第 2 步相符，误差均小于 $10^{-10}$。这只检查局部系数。

## 4. 哪一步仍不能指定目标

* **指定差。** 若改用 $h_0=0,h_1=2$，多维筛不再提供式（4）。即使只对式（2）以外的目标做，仍需要指定差 2 的真实素数对下界。上面的 $D$ 是为同时安排式（3）选的，所有输出间距都不同于 2。
* **指定和。** 单个目标没有表示时，在式（6）左边只付出 $M^2$，右边的允许误差远大于它。即使去掉邻近素数的要求，这个平均步骤仍不能排除一个指定例外。
* **取舍。** 保留几乎处处的正性及式（2）的局部检验。停止用这一共同条件同时追求两项原猜想。若要重开，差 2 需要指定两式同时取素的独立输入，指定和则需要对单个 $s_N$ 的单侧估计。继续减少高次幂不会补上这两步。
