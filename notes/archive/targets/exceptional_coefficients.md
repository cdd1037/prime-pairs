# 零配对会迫使多少个系数出现偏差

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [上一条路线的停止条件](../signs/parity_switch.md#7-消去目标配对数后的门槛)　2026 年 12 月 13 日

**必要条件，推导待独立复核。** 固定一个偶数 $N$，考察 $p+aq=N$，其中 $p,q$ 为素数。若中央窗口内 $a=1$ 的表示为零，则在许多个区间 $(M,2M]$ 内，至少有常数倍 $M/\log N$ 个系数 $a>1$ 的带权表示数超过下文基准一个固定比例。差 2 有同一结论。[第 5 节](#5-共用系数的上界与停止条件)检验单端分布，[第 6 节](#6-把试除加深到固定次幂)检验真实素数一定能通过的试除条件。两项检验各有局限。

## 1. 固定目标，改变系数

本稿用新窗口 $I=(X/3,2X/3)$，长度 $H=X/3$，$L=\log X$。写 $v=aq$，$p=t+\sigma v$。

| 目标 | 参数 | $a=1$ 的含义 |
|---|---|---|
| 指定和 | $X=N$ 为偶数，$t=N,\ \sigma=-1$ | $q$ 和 $N-q$ 都是素数 |
| 固定差 | $X$ 趋于无穷，$t=-2,\ \sigma=1$ | $q$ 和 $q-2$ 都是素数 |

指定和的真正反例一定在此窗口为零，反向不成立。用[奇异级数](../../core/unified_pairs.md) $S=\mathfrak S(|t|)$。取充分大的固定 $s$，再令 $X$ 趋于无穷。设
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

## 4. 排除零配对的两个充分条件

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
所以零配对迫使 $J\ge W+7/4-o(1)$。若能独立证明 $J\le W+1$，便有 $R_1/(HS)\ge3/8-o(1)$。这一检验不需要先证明式（3）。

## 5. 共用系数的上界与停止条件

**真实素数的上界。** 固定 $a$，沿用 $Y=X/a$。当 $(a,t)=1$ 时，对素数 $q$ 加权 $\log q$，上筛 $p=t+\sigma aq$。取水平 $Y^\theta$、筛点 $Y^{\theta/2}$，固定 $0<\theta<1/2$。素数 $\ell\nmid at$ 的排除密度为 $1/(\ell-1)$，其余为零。模数与 $at$ 互素时用 $q\equiv-\sigma t/a$ 所在的既约剩余类，余项由 Bombieri–Vinogradov 控制。对整除 $at$ 的奇素数作[独立补筛](../../core/mixed_terms.md#4-单端线性筛与两端的比较)，对数损失可吸收。$a$ 的因子都大于 $z$，补入奇异级数只改变相对 $o_s(1)$。

由[线性筛定理 2](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)的 $F(2)=e^\gamma$，乘回 $\log p\le L$ 得 $x_a\le(2/\theta+o_s(1))L/\log Y$。先取极限再令 $\theta\uparrow1/2$，由 $Y\ge X^{1/4}$ 及式（2）得
$$
 x_a\le16+o_s(1),\qquad
 J\le(16+o_s(1))\sum_{a>1,\ a\in\mathcal A}x_a/a
 \le(16+o_s(1))(W+9/8).
$$
这个界离 $W+1$ 很远。以下检验即使保留所有 $a$ 共用同一套标记，单端分布能否给出所需的改进。

**替代标记的范围。** 固定 $X,t,\sigma$，保留真实素数 $q$，只将 $p$ 的素性换为同一函数 $\xi(p)\in\{0,1\}$，记 $\widetilde b(v)=\xi(p)\log p$。带波浪号的量使用该权。可同时做到
$$
 \sum_{d\le X^{9/20}}\max_{(h,d)=1}
 \left|\sum_{\substack{v\in I\\p\equiv h\bmod d}}\widetilde b(v)
        -\frac H{\varphi(d)}\right|\ll_C XL^{-C},\qquad
 \left|\sum_{v\in I}\widetilde b(v)\mu(v)\right|
 \ll XS(\log L)^2/L , \tag{5}
$$
其中 $C$ 是任意固定正数。同时 $\widetilde b$ 只支持在 $(v,t)=1$ 且 $p$ 没有不超过 $y=\exp(L/(\log L)^2)$ 的素因子的位置。设 $\lambda(n)=(-1)^{\Omega(n)}$，$\Omega$ 按重数计。对 $\mathcal A$ 中所有系数一致有
$$
 \widetilde x_1=0,\qquad
 \widetilde x_a=\mathbf1_{(a,t)=1}(1-\lambda(a))+o_s(1). \tag{6}
$$
因此第 2 节的整除分布仍成立。若 $(d,t)=1$ 用式（5）的 $h=t$，否则用支撑条件。由 $\widetilde x_a^2=2\widetilde x_a+o_s(1)$、$\sum 1/a=O_s(1)$ 和式（2），
$$
 \widetilde J=2\sum_{a\in\mathcal A}\widetilde x_a/a+o_s(1)
 \ge 2W+7/4-o_s(1). \tag{7}
$$
这里只用式（4）的对角项估计，它对替代标记同样成立。故即使有式（5）及 $x_a\le16+o_s(1)$ 这两项信息，也推不出 $J\le W+1$。

### 构造与核对

写 $U(n)=\mathbf1_{P^-(n)>y}$，$c_y=\prod_{\ell\le y}(1-1/\ell)^{-1}\sim e^\gamma\log y$。先取非负权
$$
 b_*(v)=c_y\,U(p)\,[1+U(v)\lambda(v)]\,\mathbf1_{(v,t)=1}. \tag{8}
$$
因 $y<z$，当 $v=aq$ 且 $a\in\mathcal A$ 时，$U(v)=1$ 且 $\lambda(v)=-\lambda(a)$。这一步使同一个 $v$ 的所有分解共用相同标记。若 $(a,t)=1$，去掉 $q\mid t$ 只损失 $O(L)$ 个位置。对素数 $q$ 筛 $p$ 至 $y$，用水平 $X^{1/50}$，因 $Y\ge X^{1/4}$ 可用 Bombieri–Vinogradov。由基本引理，归一化前的筛积满足
$$
 c_y\prod_{\ell\le y,\ \ell\nmid t}(1-1/(\ell-1))=(1+o(1))S .
$$
故 $b_*$ 满足式（6），包括 $a=1$ 时的精确零值。

**分布核对。** 用 [Shao 文首所列的 Bombieri–Vinogradov 定理](https://msp.org/ant/2017/11-4/ant-v11-n4-p06-p.pdf#page=3)对 $f=\mu,\lambda$ 的版本。对 $m\le X^{47/100}$ 定义 $E_f(m)=\max_b|\sum_{v\in I,\ v\equiv b\bmod m}f(v)|$，这里允许非既约类。则
$$
 \sum_{m\le X^{47/100}}\tau(m)^2 E_f(m)\ll_C XL^{-C}. \tag{9}
$$
先去掉 $\tau(m)^2$。对 $\lambda$ 和既约类，将定理按模数分段求和，例外模数用平凡界。全区间均值可由 $\lambda(n)=\sum_{j^2\mid n}\mu(n/j^2)$ 和[莫比乌斯和界](https://arxiv.org/abs/0807.1736)的常函数情形吸收。对任意类提出 $g=(b,m)$，用 $\lambda(gu)=\lambda(g)\lambda(u)$。剩余模数 $m/g\le(X/g)^{47/100}$，对 $g$ 求和只损失对数。

对 $\mu(v)=\lambda(v)\sum_{j^2\mid v}\mu(j)$，取 $B$ 充分大。若 $j\le L^B$，代入 $v=j^2u$，则 $\lambda(v)=\lambda(u)$。若同余式有解，$u$ 落在模 $m/(m,j^2)$ 的一个剩余类。同一新模数至多对应 $\tau(j^2)$ 个旧模数。对长度尺度 $X/j^2$ 用刚证的 $\lambda$ 界，模数指数上限可从 $0.47$ 换成 $0.48$。若 $j>L^B$，每模至多有 $X(m,j^2)/(mj^2)+1$ 项。由 $\sum_{m\le X}(m,j^2)/m\ll L\tau(j^2)$，尾项合计 $\ll XL\sum_{j>L^B}\tau(j^2)/j^2+X^{0.97}$，取大 $B$ 即可。最后用柯西不等式、$E_f(m)\ll X/m$ 和 $\sum_{m\le X}\tau(m)^4/m\ll L^{16}$ 恢复权重，最后一界由欧拉乘积得到。

在既约类 $p\equiv h\bmod d$ 上暂去掉式（8）的互素条件。以水平 $X^{1/50}$ 分别筛 $U(p)$ 和 $U(p)U(v)$。前者的单位权主项乘 $c_y$ 后为
$$
 \frac Hd\prod_{\ell\mid d,\ \ell\le y}(1-1/\ell)^{-1}
 =\frac H{\varphi(d)}(1+O(L/y)).
$$
后者的 $\lambda$ 项用两次非负筛的差，权分别为 $1+\lambda(v)$ 和 1，主项相消。整除 $d$ 的小素数由既定剩余类直接判断，其余每素数最多禁两类，若全禁则该和为零。筛模 $r$ 与 $d$ 互素，合并为 $m=dr\le X^{47/100}$，禁类组合和分解数合计至多 $\tau(m)^2$。故用式（9）和相同的取整误差界即可。基本引理误差因子为 $O(\exp(-(\log L)^2/50))$，乘上 $c_y$ 和模数倒数和仍有任意对数精度。恢复互素条件只须排除 $\ell\mid t,\ \ell>y$。每个 $\ell$ 在每个既约类内至多占 $O(X/(d\ell)+1)$ 个位置，总损失可吸收。

**均值核对。** 估计 $U(p)\mu(v)$ 时，在上述 $d=1$ 的筛中用 $1+\mu(v)$ 和 1 的差，式（9）仍适用。恢复互素条件的误差同上。另一个含 $U(p)U(v)$ 的项直接取绝对值。二维基本引理给出其数量 $\ll XS/(\log y)^2$，乘 $c_y$ 即得式（5）的第二个界。

**改为单一的 0/1 标记。** 对每个 $p$ 独立地以概率 $b_*(v)/\log p$ 取 $\xi(p)=1$，因 $2c_y=o(L)$ 这是合法概率。对式（5）各剩余类、均值及各 $R_a$ 同时应用 Hoeffding 不等式。含 $n>0$ 个位置的和，每项取值范围长度至多 $L^2$，偏差超过 $L^3\sqrt n$ 的概率至多 $2e^{-2L^2}$。检验数只有 $X^{O(1)}$ 个，故存在同时满足的选择。各模偏差合计 $\ll L^3\sqrt{X X^{9/20}}$，各系数归一化偏差 $\ll L^3\sqrt{a/X}$，均可吸收。零概率的位置保留为零。

**有限复算。** 沿用第 2 节的三个 $X$，取 $(y,z)=(2,3),(3,5)$，两种目标合计 12 组。逐项核对式（8）中的 $1-\lambda(a)$、目标项为零、同一 $p$ 在所有分解中共用标记，以及异项与平方和的关系。未用有限样本检验渐近分布。

**停止条件。** 标记依赖固定目标，允许 $p$ 为没有小素因子的合数，不能作为整数反例。式（5）的单端分布、均值和共用标记都不能排除式（7）。

## 6. 把试除加深到固定次幂

真实素数 $p$ 必有 $P^-(p)>z=X^{1/(5s)}$。式（8）只要求通过 $y=X^{o(1)}$。以下仍先固定充分大的 $s$，再令 $X$ 趋于无穷。记 $U_z(n)=\mathbf1_{P^-(n)>z}$，$K=5s e^{-\gamma}$。给 $R_a,x_a,J$ 加上标 $[z]$，表示保留真实素数 $q$，把 $p$ 的素性条件换成 $U_z(p)=1$，仍用原来的对数权。

### 试除能排除什么

对 $(a,t)=1$ 的 $a\in\mathcal A$，在素数 $q$ 上以 $X^{1/10}$ 为水平筛 $p$。因 $X/a\ge X^{1/4}$，可用 Bombieri–Vinogradov，且 $a$ 在筛素数处均可逆。第 2 节的筛积为 $G$，$\log p=L+O(1)$。由[筛法基本引理](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，筛参数是 $s/2$，一致有
$$
 x_a^{[z]}=\frac{LG}{S}(1+O(e^{-s/2}))+o_s(1)
           =K(1+O(e^{-s/2}))+o_s(1).
$$
若 $(a,t)>1$，用素数定理粗估 $x_a^{[z]}\ll L$ 即可。这些 $a$ 的倒数和 $\ll_s L/z$，因为它们含有某个大于 $z$ 且整除 $t$ 的素数。第 4 节的对角误差仍为 $o_s(1)$，故
$$
 J^{[z]}=K^2\big(W+O(We^{-s/2})+o_s(1)\big). \tag{10}
$$
在式（8）的构造中额外要求 $U_z(p)=1$，每个位置入选概率至多 $2c_y/\log p\ll1/(\log L)^2$。把加深试除后的各行也加入第 5 节的集中估计，便可同时使保留下来的 $\widetilde J$ 至多为 $O_s((\log L)^{-4})+o_s(1)$。同样的试除保留真实 $J$ 的每一项。这里比较的是两种标记的保留方式，未假设真实 $J$ 有正下界。

对真实素数，$J/J^{[z]}$ 是通过试除的两组不同表示中两个 $p$ 同时为素数的带权比例。要由第 4 节的充分条件排除零配对，只需把此比例压到 $(W+1)/J^{[z]}$ 以下。若零配对成立，此比例至少是 $(W+7/4-o_s(1))/J^{[z]}$。由式（10），两者相差的量级只有 $1/(K^2W)$。这是对所需精度的换算，尚未改善真实 $J$ 的上界。

### 通过试除并保持总数的另一套标记

只改动 $U_z(v)=1$ 的位置，其他位置仍按真实素性标记 $p$。令 $M$ 为这些可改动位置中真实素数 $p$ 的个数。在集合
$$
 \mathcal T=\{v\in I:U_z(v)U_z(p)=1,\ (v,t)=1,\ \lambda(v)=1\}
$$
中恰选 $M$ 个位置标记为 1，其余可改动位置标记为 0。整个窗口的标记数不变，且对任意 $d>1$，只要 $d$ 有不超过 $z$ 的素因子，$d\mid v$ 上的标记逐项未变。因为 $v=q$ 为素数时 $\lambda(v)=-1$，目标行必为零。

**可选位置足够。** 令 $c_z=\prod_{\ell\le z}(1-1/\ell)^{-1}$。有
$$
 M=\frac{HG}{L}(1+O(e^{-s})+o_s(1)),\qquad
 |\mathcal T|=\frac{HG}{2c_z}(1+O(e^{-s})+o_s(1)).
$$
第一式用第 2 节的 $B$。第二式对 $v$ 用非负权 $(1+\lambda(v))/2$，以水平 $D$ 同时筛 $v,p$。每个 $\ell\le z$ 在 $\ell\mid t$ 时禁一类，否则禁两类，故筛积恰为 $G/c_z$。式（9）控制禁类组合上的符号和。另去掉 $(v,t)>1$ 至多损失 $O_s(X/z)$ 个位置。于是所需抽样比例为
$$
 \rho=M/|\mathcal T|=\frac2K(1+O(e^{-s})+o_s(1))<1.
$$
**改动规模。** 最多改变 $2M\ll_s XS/L^2$ 个标记。由素数定理，这占窗口内真实素数总数的比例至多为 $O_s(S/L)=o_s(1)$。因此对于任意 $|f(v)|\le1$，对数加权和的改变量至多为 $O_s(XS/L)$。特别地，若真实权满足式（5）的莫比乌斯均值界，则新标记也满足。对许多模数分别取最大值再求和时，不能直接套用这个结论。

**保留哪些估计。** 均匀抽取 $M$ 个位置。可先以概率 $\rho$ 独立抽取再条件于总数为 $M$，该事件是二项分布的众数，概率至少 $1/(|\mathcal T|+1)$。故第 5 节的同时集中估计仍给出满足下述各界的一次选择。用帽号表示这次选择。

- 每个 $a\in\mathcal A$ 对应的 $v=aq$ 都有 $U_z(v)=1$ 且 $\lambda(v)=-\lambda(a)$。在 $(a,t)=1$ 时只需另删去 $q\mid t$ 的至多 $O(L)$ 项。因而
  $$
  \widehat x_a=\mathbf1_{(a,t)=1}(1-\lambda(a))(1+O(e^{-s/2}))+o_s(1).
  $$
- 第 2 节的 $B$ 和按 $\log r$ 汇总的 $B_r$ 仍有原来的筛法精度。对 $B$ 用总数相同及 $\log p=L+O(1)$。对 $z<r\le Q,\ r\nmid t$，在上面同时筛 $v,p$ 的计算中加入 $r\mid v$，主项变为 $HG/(2rc_z)$。合并模数 $rd\le QD$，$r$ 唯一确定，故式（9）仍能吸收余项与 $\log r$ 权。去掉 $(v,t)>1$ 的总误差用 $\sum_{r\mid v}\log r\le L$。乘回 $\rho(L+O(1))$ 后，$1/r$ 与 $1/(r-1)$ 的相对差为 $O(1/z)$。若 $r\mid t$ 则该项为空。抽样偏差加权合计至多 $O(L^4\sqrt{XQ})=o(X)$。

因此式（2）仍成立。由 $\widehat x_1=0$ 及第 4 节的平方和展开，
$$
 \widehat J=2(W+1)+O(se^{-s/2})+o_s(1)>W+1.
$$
**有限复算。** 沿用第 2 节的 12 组样本，逐组核对总数、试除条件、目标行清零及异项与平方和的关系。以 $X=65536,z=5$ 的指定和为例，原有 2101 个素数标记，$M=794$，$|\mathcal T|=1055$。这些小样本只检验构造步骤。

**适用边界。** 新构造保留真实 $q$、共用标记、窗口总数、上述整除信息和固定次幂试除，但仍允许合数入选。没有证明它同时满足式（5）的全部剩余类估计。两套模型的性质不能合并。单靠这一深度的试除和上述汇总量仍不足以得到所需上界。暂停这条分支，重开需要对通过试除的候选中两个 $p$ 同时为素数的比例给出独立约束。

## 7. 算术张量几何能否控制共用系数

[OpenAI 12 月 12 日发布的预印本](https://github.com/openai/math/blob/main/history.md#december-12-2026)中，《Arithmetic tensor geometry》的[共享标签相关性定理](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L2381-L2393)可直接检验第 4 节的 $J$。沿用[系数稿第 4 节](#4-排除零配对的两个充分条件)，取所有 $a\in\mathcal A$ 的公倍数 $D_0$，每个 $a$ 重复 $D_0/a$ 次。令 $Y$ 为这些标签上的单位矩阵，$Z$ 为对角元按此次数重复的 $x_a$。这只是精确表达权重，无需生成矩阵。

在相距 1 的两点上，定理给出的平方余弦上界就是矩阵的柯西不等式。若 $x_1=0$，记 $B=\sum_{a>1}x_a/a$、$P=\sum_{a>1}x_a^2/a=J+o_s(1)$，求和仍限 $\mathcal A$。则
$$
 \frac{B^2}{(W+1)P}
 =\frac{|\langle Y,Z\rangle|^2}{\|Y\|_F^2\|Z\|_F^2}
 \le\frac{\operatorname{rank} Z}{D_0(W+1)}
 \le\frac W{W+1}.
$$
由 $B\ge W+7/8$ 得 $J\ge W+7/4+49/(64W)-o_s(1)$。这只加强了零配对时的**必要下界**。在抽象行权中，令允许的 $a>1$ 各行取同一正常数，其他行取零，就能取到第一个不等式的等号。此处没有用到行权来自真实素数的条件。

[两类误差下的秩定理](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L457-L472)也容许恰好删去 $a=1$ 整块。其余对角元全为 1 时，相对 Frobenius 误差平方为 $1/(W+1)$，秩恰为 $D_0W$。这个例子只检验秩界。暂不扩展对角编码。若能像[同批扩展黎曼猜想稿的思路](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex#L366-L385)那样，从反例独立构造非零整数的整除下界与大小上界，再检验两者是否矛盾。这里仅核对定理与归约，未复核整套预印本证明。
