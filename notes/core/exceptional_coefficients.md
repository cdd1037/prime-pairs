# 零配对会迫使多少个系数出现偏差

[研究总纲](../../RESEARCH.md) · [上一条路线的停止条件](parity_switch.md#7-消去目标配对数后的门槛)　2026 年 12 月 13 日

**必要条件，推导待独立复核。** 固定一个偶数 $N$，考察 $p+aq=N$，其中 $p,q$ 为素数。若中央窗口内 $a=1$ 的表示为零，则在许多个区间 $(M,2M]$ 内，至少有常数倍 $M/\log N$ 个系数 $a>1$ 的带权表示数超过下文基准一个固定比例。差 2 有同一结论。这里没有排除这种偏差，也没有证明两个猜想。

## 1. 固定目标，改变系数

本稿用新窗口 $I=(X/3,2X/3)$，长度 $H=X/3$，$L=\log X$。写 $v=aq$，$p=t+\sigma v$。

| 目标 | 参数 | $a=1$ 的含义 |
|---|---|---|
| 指定和 | $X=N$ 为偶数，$t=N,\ \sigma=-1$ | $q$ 和 $N-q$ 都是素数 |
| 固定差 | $X$ 趋于无穷，$t=-2,\ \sigma=1$ | $q$ 和 $q-2$ 都是素数 |

指定和的真正反例一定在此窗口为零，反向不成立。用[奇异级数](unified_pairs.md) $S=\mathfrak S(|t|)$。取充分大的固定 $s$，再令 $X$ 趋于无穷。设
$$
 D=X^{1/5},\quad z=D^{1/s},\quad Q=X^{1/4},\quad A=X^{3/4},
 \qquad \mathcal A=\{1\le a\le A:P^-(a)>z\},
$$
其中 $P^-$ 是最小素因子，$P^-(1)=\infty$。定义
$$
 R_a=\sum_{\substack{aq\in I\\q,\ p=t+\sigma aq\ \mathrm{均为素数}}}
          \log p\log q,\qquad
 x_a=\frac{aR_a}{HS}.
$$
以下只用 $a\in\mathcal A$。若 $(a,t)>1$ 则 $R_a=0$，因为 $p>a$。$x_a=1$ 只是比较基准，不假设任何单个系数的渐近公式。

**结论。** 若 $R_1=0$，则至少有 $\gg_s L$ 个不同的二次幂 $M$，$z/2\le M<A$，满足
$$
 \#\{a\in\mathcal A\cap(M,2M]:a>1,\ x_a>1+1/(10s)\}
 \gg_s M/L . \tag{1}
$$
隐含常数与目标无关。证明分两步，先证明系数总和近似守恒，再限制单个系数能承担的份额。

## 2. 从素因子对数求和

要证
$$
 \sum_{a\in\mathcal A}\frac{x_a-1}{a}
     =O(se^{-s})+o_s(1),\qquad
 \sum_{a\in\mathcal A}\frac1a
     =e^{-\gamma}(15s/4+1)+O(se^{-s})+o_s(1). \tag{2}
$$
这里 $O$ 的常数独立于 $s$，$o_s(1)$ 表示固定 $s$ 后趋零，$\gamma$ 为欧拉常数。分别取 $b(v)=\mathbf1_{\{p\ \mathrm{素}\}}\log p$ 和 $b(v)=1$，对应归一化常数 $S_b=S$ 和 $1$。考虑
$$
 B=\sum_{\substack{v\in I\\P^-(v)>z}} b(v),\qquad
 B_r=\sum_{\substack{v\in I\\P^-(v)>z\\r\mid v}} b(v)
 \quad(z<r\le Q,\ r\ \mathrm{素}).
$$
两种权分别用密度 $g(r)=\mathbf1_{r\nmid t}/(r-1)$ 和 $g(r)=1/r$，在平方自由数上乘性延拓。令 $G=\prod_{\ell\le z}(1-g(\ell))$，乘积取素数。梅滕斯公式给出
$$
 G=(1+o_s(1))\,e^{-\gamma}S_b/\log z .
$$
素数权时，$t$ 中大于 $z$ 的素因子只有 $O_s(1)$ 个，补入其局部因子只改变相对 $o_s(1)$。另有 $1\ll S\ll\log L$，对不超过 $L$ 的素数用梅滕斯乘积，其余至多有 $O(L/\log L)$ 个因子，每个为 $1+O(1/L)$。

**所用分布范围。** 记 $e(k)=\sum_{v\in I,\ k\mid v} b(v)-Hg(k)$。对平方自由 $k\le DQ=X^{9/20}$，单位权有 $e(k)=O(1)$。素数权在 $(k,t)=1$ 时用 [Bombieri–Vinogradov 定理及其筛法应用](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，此时 $p\equiv t\bmod k$。对两个端点取差，若从冯·曼戈尔特权出发，每模去掉高次素数幂至多花 $O(\sqrt X L^2)$。若 $(k,t)>1$，则两项均为零。两种权均有 $\sum_k|e(k)|\ll_C X/L^C$，$C$ 任意固定。

[筛法基本引理，推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)适用，因为 $g(\ell)\le 1/\ell+O(1/\ell^2)$ 且 $g(\ell)<1$。以水平 $D$ 筛到 $z$，分别得到
$$
 B=HG(1+O(e^{-s}))+O(X/L^3),\qquad
 B_r=Hg(r)G(1+O(e^{-s}))+O\left(\sum_{d\le D,\ d\mid\prod_{\ell\le z}\ell}|e(rd)|\right).
$$
若 $g(r)=0$，直接用 $B_r=0$。每个 $rd$ 唯一确定大于 $z$ 的素因子 $r$，故第二式余项乘 $\log r$ 后求和仍为 $o(X)$。

**换序。** 对 $a\le A$，$aq\in I$ 迫使 $q>Q/3>z$。于是
$$
 \sum_{a\in\mathcal A}\sum_{\substack{q\ \mathrm{素}\\aq\in I}}b(aq)\log q
 =\sum_{\substack{v\in I\\P^-(v)>z}} b(v)
       \sum_{\substack{q\mid v,\ q\ \mathrm{素}\\q\ge v/A}}\log q .
$$
同一 $v$ 的每个合格素因子各计一次。因 $\log v=\sum_{r^j\mid v,\ j\ge1}\log r$（$r$ 为素数），可用下式在 $U=Q$ 和 $U=Q/3$ 的取值分别作下界和上界，允许 $o(X)$ 误差。
$$
 LB-\sum_{z<r\le U}(\log r) B_r,\qquad U=Q,\ Q/3 .
$$
将 $\log v$ 换成 $L$ 损失 $O(B)=o_s(X)$。含 $r^2\mid v,\ r>z$ 的位置总损失至多 $O(XL^2/z)$。两端都满足
$\sum_{z<r\le U}g(r)\log r=\log(Q/z)+O_s(1)$。因此除以 $HS_b$ 后，两种权都得到
$$
 e^{-\gamma}\frac{L-\log(Q/z)}{\log z}+O(se^{-s})+o_s(1)
 =e^{-\gamma}(15s/4+1)+O(se^{-s})+o_s(1).
$$
素数权左端为 $\sum x_a/a$。单位权时每段 $q$ 的对数和由素数定理给出 $H/a+O(H/(aL^3))$，因 $X/a\ge X^{1/4}$ 可一致使用。求和得式（2）。

**有限复算。** 取 $X=65536,104976,240000$，各取 $z=3,5$ 测试两种目标。先枚举 $(a,q)$ 再按 $v$ 分解，12 组的有序项逐一相同。例如 $X=240000,z=5$ 时，指定和与差 2 分别有 11482 和 4262 项。另对第 4 节逐组核对了有序异项加对角项等于平方和。这些复算不检验渐近误差。

## 3. 单个系数与单个区间的上界

**一致上界。** 有 $x_a\ll1$。只需看 $(a,t)=1$。令 $Y=X/a\ge X^{1/4}$，在长 $Y/3$ 的整数区间上同时筛 $q,t+\sigma aq$。素数 $\ell$ 对应的禁类数 $\nu(\ell)$ 在 $\ell\mid at$ 时为 1，其余为 2。取水平 $Y^{1/2}$，筛至 $Y^{1/10}$。对平方自由 $d$ 的取整误差至多 $\prod_{\ell\mid d}\nu(\ell)\le\tau(d)$，合计 $O(\sqrt Y\log Y)$。由同一基本引理的二维上界，筛积满足
$$
 \prod_{\ell\le Y^{1/10}}(1-\nu(\ell)/\ell)
 \ll\frac{S}{\log^2 Y}
       \prod_{\ell\mid a}\frac{\ell-1}{\ell-2}
 \ll \frac{S}{\log^2 Y}.
$$
最后一步用 $\ell>z$ 且因子个数至多 $15s/4$。乘上至多 $L^2$ 的对数权即得所述上界。

**分散到多个区间。** 取固定 $s$ 足够大，使式（2）第一式绝对值小于 $1/8$，第二式小于 $3s$，再取 $X$ 充分大。若 $x_1=0$，则 $\sum_{a>1}(x_a-1)/a\ge7/8$，此处仍限 $a\in\mathcal A$。未超过 $1+1/(10s)$ 的项合计至多 $3/10$。由一致上界，超过门槛的系数集合 $\mathcal B$ 必有 $\sum_{a\in\mathcal B}1/a\gg1$。

对每个 $(M,2M]$，$M\ge z/2$，只筛去不超过 $\min(z,M^{1/10})$ 的素数，以 $M^{1/2}$ 为水平。单位权的一维上筛给出 $\#(\mathcal A\cap(M,2M])\ll_s M/L$。因此每段最多承担 $O_s(1/L)$ 的倒数和。总共只有 $O(L)$ 段，低于 $cM/L$ 个超额系数的段合计至多 $O(c)$。取 $c>0$ 足够小即得式（1）。

## 4. 下一步只检验系数方向的偏差

对上面的固定 $s$，令 $n_M$ 为式（1）左端。若能在固定目标下证明
$$
 \sum_{\substack{M=2^j\\z/2\le M<A}}\frac{n_M}{M}=o(1), \tag{3}
$$
即可排除该窗口零配对。甚至只需在除 $o(L)$ 个区间外一致有 $n_M=o(M/L)$。指定和须覆盖每个充分大的偶数，差 2 只需沿无界尺度成立。式（3）仅用 $a>1$，仍未证明。

普通上筛只给式（3）左端 $O_s(1)$。[关于哥德巴赫例外数的研究](https://arxiv.org/abs/2610.15559)估计随目标变化的例外个数，不能直接控制这里固定目标、改变系数的超额次数。式（2）的有符号总和已经包含 $a=1$，反复估计同一个总和无法识别超额发生在哪些系数。

**另一项足够的估计。** 只计共用 $a>1$ 的两组不同表示。写 $w_a(q)=\log p\log q$，限于 $R_a$ 中的项，其余为零。令
$$
 W=\sum_{a\in\mathcal A,\ a>1}\frac1a,\qquad
 J=\frac1{(HS)^2}\sum_{a\in\mathcal A,\ a>1}a
          \sum_{q_1\ne q_2} w_a(q_1)w_a(q_2).
$$
内层有序。补回 $q_1=q_2$ 的贡献至多为
$L^2\sum_{a>1}x_a/(HS)\ll L^2 A/X=o(1)$，这里仍限 $a\in\mathcal A$。由 $x^2\ge2x-1$ 和式（2）的 $1/8$ 误差界，
$$
 J=\sum_{a\in\mathcal A,\ a>1}\frac{x_a^2}{a}+o(1)
   \ge W+7/4-2x_1-o(1). \tag{4}
$$
所以零配对迫使 $J\ge W+7/4-o(1)$。若能独立证明 $J\le W+1$，便有 $R_1/(HS)\ge3/8-o(1)$。这一检验不需要先证明式（3）。目前第 3 节只给 $J\ll W$，没有所需的常数精度。下一步只检查固定目标下的这个上界，若仍只能得到同阶估计，暂停这条分支。
