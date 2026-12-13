# 差 2 的符号估计需要同时检验多少个素因子

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [陈氏换位的两组样本](parity_switch.md#1-哪些量需要新估计) · [原对照模型](twin_composite_bound.md#2-把单端分布加强后再检验)　2026 年 12 月 13 日

**结论。** 固定差 2，令 $L=\log X,\ l=\log L$。把模数 $d$ 的不同素因子个数记作 $\omega(d)$。在同一组带符号的整除统计中得到两个范围。

| 检验范围 | 得到的结论 |
|---|---|
| $\omega(d)\le(2+\eta)l$，任意固定 $\eta>0$ | 若第 1 节的两组误差界成立，足以推出孪生素数正下界。误差界待证。 |
| $\omega(d)\le(1/\log 2-\eta)l$ | 即使这些误差都达到任意固定对数精度，仍有零配对模型。模型保留差 2 的同余约束，放松了精确等式。 |

两行没有确定最优分界，也没有证明真实素数满足第一行。[后续推导](twin_factor_threshold.md)将两行的首项系数都推进到 2，并放宽了误差要求。渐近推导依赖前稿普通分布估计，待独立复核。

## 1. 固定差 2 的充分条件

取 $X/2<p\le X-2,\ n=p+2$，$p$ 可为合数。令 $T$ 为两端都素的位置数，$V=(X/2-2)\mathfrak S(2)/L^2$。沿用[换位稿](parity_switch.md)，将固定类型的一端记为 $u$，另一端记为 $v$。令 $z=X^{0.1},y=X^{1/3}$。

| 样本 $i$ | 固定端 $u$ | 待筛端 $v$ | 奇平方自由模数 $1<d\le X^{0.49}$ |
|---|---|---|---|
| $P$ | $p$ 素 | $n$ | 素因子不超过 $z$，允许一个在 $(z,y]$ |
| $G$ | $n=rsq$，三因子均素，$z<r\le y<s\le q$ | $p$ | 素因子不超过 $X^{0.245}$ |

写 $A_i$ 为样本数，$M_i(d)=\sum_{i,\,d\mid v}\mu(v)$，$g(d)=1/\varphi(d)$。**待证条件**为两行各有
$$
 \sum_{\substack{d\ {\rm 如表}\\ \omega(d)\le(2+\eta)l}}
 |M_i(d)-g(d)M_i(1)|\le X/L^{10}. \tag{1}
$$
在无界尺度上两行同时成立就足够。与原稿相比，这里减少模数种类，同时提高误差精度。该条件蕴含
$$
 T\ge(0.038+o(1))V. \tag{2}
$$
因而若孪生素数有限，则在每个充分大的窗口，至少一行式（1）的左端大于 $X/L^{10}$。这给出了需要排除的具体偏差。

**先处理均值。** 所有固定奇平方自由 $d$ 最终都在范围内。由[换位稿第 5 节](parity_switch.md#5-均值与真正缺失的输入)，$\beta_i=M_i(1)/A_i=o(1)$。原理是 $\mu(v)\ne0$ 要求 $d\mid v$ 时 $(v/d,d)=1$，对固定 $d$ 用普通分布及容斥，得 $\limsup|\beta_i|\le\prod_{r\mid d}(1-1/r)$。以下 $r$ 表示素数。给样本加非负权 $(1-\mu(v))/2$，模型总量为 $B_i=(1-\beta_i)A_i/2$。

## 2. 用平方权处理最小的素因子

目标是让带权样本先通过 $Y=\exp(L/l^2)$ 的筛选，再对大于 $Y$ 的素数用原线性筛。可设 $0<\eta\le1$。令 $\mathcal P=\prod_{2<r\le Y}r$，$j=\lfloor(1+\eta/4)l\rfloor$，$h(r)=g(r)/(1-g(r))$，在平方自由数上乘法延拓。取
$$
 Z=\sum_{\substack{e\mid\mathcal P\\\omega(e)\le j}} h(e),\qquad
 Q(v)=\frac1Z\sum_{\substack{e\mid\mathcal P\\\omega(e)\le j}}
       \prod_{r\mid e}\frac{g(r)-\mathbf1_{r\mid v}}{1-g(r)} .
$$
若 $(v,\mathcal P)=1$，则 $Q(v)=1$，故 $Q^2$ 逐点盖住筛后指示。先在整除事件相互独立、概率为 $g(r)$ 的模型中计算。不同 $e$ 的乘积项正交，单项平方均值为 $h(e)$，因此
$$
 \mathbb E Q^2=1/Z,\qquad
 Z\Pi=\Pr\!\left(\sum_{r\mid\mathcal P}\xi_r\le j\right),
 \qquad \Pi=\prod_{r\mid\mathcal P}(1-g(r)),
$$
其中 $\xi_r$ 是这些独立指示。由梅滕斯估计，总均值为 $\log\log Y+O(1)=l-2\log l+O(1)$。用 $\mathbb E e^{t\sum\xi_r}\le\exp((e^t-1)\sum g(r))$，取充分小的固定 $t>0$，得 $1/Z=\Pi(1+O_\eta(L^{-c_\eta}))$，其中 $c_\eta>0$。

展开 $Q^2=\sum_e c_e\mathbf1_{e\mid v}$，有 $\omega(e)\le2j$ 且 $e\le Y^{2j}=X^{o(1)}$。$Q$ 中单个除数 $d$ 的系数绝对值至多 $\prod_{r\mid d}(1-g(r))^{-1}\le\Pi^{-1}\ll L$，因为含其余素因子的 $h$ 和至多 $Z$。两除数的最小公倍数等于 $e$ 的选择数至多 $3^{\omega(e)}$，故 $\max|c_e|\ll L^5$。

**转回真实样本。** 取 $\theta=0.4899$。让 $d\le X^\theta$ 满足第 1 节的素因子限制且 $(d,\mathcal P)=1$，并允许 $d=1$。记 $S_i(d)$ 为同时满足 $d\mid v$ 与 $(v,\mathcal P)=1$ 的带权样本量。下面证明
$$
 \sum_d |S_i(d)-B_i\Pi g(d)|=o(V). \tag{3}
$$

1. 先限 $\omega(d)\le \eta l/3$。用 $Q^2$ 代替过筛指示，所有 $de$ 最终都在式（1）范围内或等于 1，因为 $\theta<0.49$ 且 $\omega(de)\le (2+5\eta/6)l$。$de$ 的分拆由 $Y$ 唯一确定。由式（1）和[普通分布估计](parity_switch.md#3-普通分布与带符号分布的分工)，总误差 $\ll L^5 X/L^{10}=o(V)$，模型项为 $B_i g(d)/Z$。
2. 替换造成的非负损失至多为单位权下同一损失。单位权下 $Q^2$ 同样给 $A_i g(d)/Z$，过筛指示则给 $A_i g(d)\Pi$，均允许合计 $o(V)$ 误差。后一估计可直接用相邻奇偶阶容斥，截到 $\lfloor l^{3/2}\rfloor$ 附近。小素数的乘积至多 $Y^{O(l^{3/2})}=X^{o(1)}$，仍可用普通分布，每个模数分拆唯一。模型截断误差由 $(\sum g(r))^h/h!$ 控制，$h\sim l^{3/2}$，小于任意固定负对数幂。因 $\sum_d g(d)\ll(\log X)/\log Y=l^2$，$\Pi\ll l^2/L$，$A_i\ll X/L$，两模型项的差合计 $\ll_\eta V l^4 L^{-c_\eta}=o(V)$。
3. 剩余 $d$ 可直接舍去。对任意固定 $H>1$，
   $$
   \sum_{\omega(d)>\eta l/3}g(d)
   \le H^{-\eta l/3}\prod_{Y<r\le X}(1+Hg(r))
   \ll_H L^{-(\eta/3)\log H}l^{2H}.
   $$
   选足够大的固定 $H$，再用单位权普通分布上界即得这部分也为 $o(V)$。

**完成换位。** 在已通过 $Y$ 的样本上，对剩余素数使用[线性筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)。删去小素数不破坏筛积比的上界，$\Pi$ 与余下筛积相乘恢复原筛积。对 $P$ 行指定 $(z,y]$ 的一枚素数 $r$ 时，用水平 $X^\theta/r$，每个组合模数都只有这一个大于 $z$ 的素因子。$G$ 行的筛点改为 $X^{\theta/2}$。因此式（3）支付所有余项，[原逐点不等式](parity_switch.md#2-为什么要用两次符号)仍适用。沿用[原积分界](parity_switch.md#4-正余量的核算)，取 $a=0.1$ 得
$$
 \frac TV\ge
 \frac{\log(\theta/a-1)}{\theta}
 -\frac1{2\theta}\log\frac{\theta-a}{a(3\theta-1)}
 -\frac{(\theta-4a)^3}{24a^3(\theta-a)}
 -\frac{0.49117}{2\theta}+o(1).
$$
常数部分大于 $0.03859$，得到式（2）。

## 3. 一个真实的差 2 估计能排除什么

[Lichtman 预印本定理 1.2](https://arxiv.org/html/2611.28392#S1)给出 $\sum_{p\le X}\mu(p+2)\ll_\varepsilon X/L^{3/2-\varepsilon}$。按区间作差，在 $P$ 行得到 $M_P(1)=o(A_P)$。这里只采用该稿写明的结论，未复核其完整证明。它没有给出式（1）。

这条真实联合估计已能区分[上轮模型式（3）](twin_composite_bound.md#2-把单端分布加强后再检验)中的固定参数 $\delta$。沿用其权 $w_\delta=w_0(1+\delta\lambda(u)\lambda(v))$，$P$ 行有
$$
 \frac{\widetilde M_P(1)}{A_P}
 =-\delta\prod_{r>2}\left(1-\frac1{r(r-1)}\right)+o(1). \tag{4}
$$
因为 $u$ 素时 $\lambda(u)=-1$，而 $\mu(v)\lambda(v)=\mu^2(v)$。$w_0$ 下的莫比乌斯和趋零，证明见下节。平方自由比例用上稿式（4）对奇素数平方容斥。截断在固定素数 $R$ 时，可先固定只含 $r\le R$ 的平方乘积。再对 $R<r\le\sqrt X$ 用同一分布估计求和，尾部为 $O(A_P/R)+o(A_P)$。$v$ 必为奇数，故无因子 2。右边乘积严格为正。因此旧模型若符合该联合估计，必须有 $\delta=o(1)$。

## 4. 为什么少量素因子的符号估计仍不足

保留上稿所有窗口、互素和同余条件。具体地，每块长度 $H\asymp X/L^J$，首尾两端在相差 2 的对应块内，差模偶平方自由数 $m\le L^J$ 为 2，$J>0$ 固定。$P$ 行按原方向，$G$ 行交换两端，故按固定端 $u$ 看，待筛端 $v$ 分别满足 $v\equiv u\pm2\bmod m$。仍然**没有**强制真实差值为 2。

令 $Y_0=\exp(l^4)$，$Y_j=Y_0^{2^j}$，$k=\lfloor\log_2(L/l^6)\rfloor$。则 $Y_k\le Y$ 且 $k/l\to1/\log 2$。记 $R_Z(t)=\mathbf1_{P^-(t)>Z}$，取
$$
 F(t)=R_{Y_0}(t)\prod_{j=1}^k
 \left(2\mathbf1_{\text{没有 }(Y_{j-1},Y_j]\text{ 内的素数整除 }t}-1\right),
 \qquad
 w^*_\delta=w_0\big(1+\delta\,\lambda(u)F(u)\lambda(v)F(v)\big).
$$
$|\delta|\le1$ 时权非负。任何通过固定正次幂筛点的整数最终都有 $F=1$，故上稿的 $\widetilde T$ 与 $\widetilde C_C$ 完全不变。尤其 $\delta=-1$ 时，素数配对权为零，合数下界仍失败。

**模型估计。** 上稿普通分布式（4）继续成立。并且对 $P,G$ 两行、任意固定 $\epsilon,A>0$，
$$
 \sum_{\substack{d\le X^{1-\epsilon},\ d\ {\rm 奇且平方自由}\\\omega(d)<k}}
 |\widetilde M_i(d)|\ll_{\epsilon,A,J} X/L^A . \tag{5}
$$
这里包括 $d=1$，因而也可扣去 $g(d)\widetilde M_i(1)$，只损失一份对数。模型通过比第 3 节更强的总和检验，仍可删去全部素数对。

### 带一个乘法符号时

以下在一块内固定 $u$。因 $u$ 的最小素因子至少为固定正次幂，删去 $(u,v)=1$ 限制在模数和中只产生幂次小量，见[上稿式（4）的证明](twin_composite_bound.md#2-把单端分布加强后再检验)。需要两种消去。

* $w_0$ 下的 $\mu(v)$。如上稿将 $h_m(v)=\prod_{r\mid v,\ r\nmid m}(r-1)/(r-2)$ 展开为 $\sum_{e\mid v}c(e)$。$e>X^{\epsilon/2}$ 用上稿的绝对尾界。其余令 $D=[d,e]$，$v=Dt$，区间尺度为 $X/D\ge X^{\epsilon/2}$，同余化为模 $m/(D,m)$ 的一个类或无解。$D$ 非平方自由时为零，否则 $\mu(Dt)=\mu(D)\mu(t)\mathbf1_{(t,D)=1}$。
* 对普通分布的新增项，待求和的是 $\lambda(v)F(v)$。在 $F$ 的支撑上 $h_m(v)=1+O(L/Y_0)$，可直接换成 1。展开 $F$ 的乘积，系数绝对值和至多 $3^k=L^{O(1)}$。每项只要求避开某组不超过 $Y$ 的素数。写 $v=dt$，若 $d$ 未被排除，就在 $t$ 上保留同样的避开条件，乘上 $\lambda(d)$。这里不限制 $d$ 的素因子个数。

两种情况可统一成 $f(t)$ 避开素数集 $\mathcal S$，其中 $f=\mu$ 或 $\lambda$。用狄利克雷卷积展开成 $f*b$。前者 $b$ 是所有只含 $\mathcal S$ 素因子的数的指示，后者再限平方自由。这由逐素数的欧拉因子直接验证。第一种 $\mathcal S$ 由 $D$ 的素因子组成，第二种 $\mathcal S\subseteq[2,Y]$。取 $\sigma=1/\log Y$，两种都满足
$$
 \sum_{s\ge1}\frac{b(s)}{s^{1-\sigma}}
 \le\prod_{r\in\mathcal S}(1-r^{-1+\sigma})^{-1}\ll L^{O(1)} .
$$
对 $r\le Y$ 用 $r^\sigma\le e$ 和梅滕斯估计，对 $D$ 中大于 $Y$ 的素因子用个数 $O(L)$。因此卷积中 $s>X^{\epsilon/4}$ 的倒数和有因子 $\exp(-\epsilon l^2/4)$，小于任意固定负对数幂。其余对 $t/s$ 用[莫比乌斯函数的等差数列估计](https://openmaths.org/courses/NT-DIRL/NT-DIRL-11.html)，$\lambda$ 用上稿的平方因子展开。每次可保留任意固定对数精度。$m,X/H,\sum_{e\le X}c(e),\sum_{d\le X}1/d$ 都至多为固定对数幂，故可求和。

### 两个符号相乘后

式（5）的扰动项在 $v$ 端含 $\mu^2(v)F(v)$。可将 $h_m(v)$ 和 $\mu^2(v)$ 都换成 1。后者出错的 $v$ 有大于 $Y_0$ 的平方因子底数，至多 $O(X/Y_0)$ 个。计入模数重数后，用柯西和 $\sum_{v\le X}d_2(v)^2\ll XL^3$ 仍有任意对数精度，$d_2$ 为约数个数。

若 $d$ 有不超过 $Y_0$ 的素因子则贡献为零。否则 $v=dt$，$(d,m)=1$。$d$ 命中的区间在 $F(dt)$ 中给出固定的 $-1$，其余区间保留对 $t$ 的测试。因 $\omega(d)<k$，至少留下一段。展开乘积后对每个避开条件用第 2 节的相邻阶容斥。这里 $t$ 所在区间长度为 $H/d$，固定一个模 $m$ 的类，$r\mid m$ 的禁类直接检查。若该类与 $m$ 不互素则全为零。其余素数的密度是 $1/r$。容斥取整误差每个 $d$ 至多 $Y^{O(l^{3/2})}=X^{o(1)}$，对 $d\le X^{1-\epsilon}$ 可求和。模型主项中，每段未命中的区间都给出因子
$$
 2\prod_{Y_{j-1}<r\le Y_j}(1-1/r)-1\ll_A L^{-A}.
$$
这是因为 $Y_j=Y_{j-1}^2$，而[素数定理的经典误差](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)经偏和给梅滕斯乘积相对误差 $O(\exp(-c\sqrt{\log Y_{j-1}}))$。最小的 $\sqrt{\log Y_0}=l^2$，故任意固定的对数幂损失均可吸收。其余因子绝对值不超过 1。乘回 $w_0$ 的归一化因子、对 $u,d$ 及各块求和，得到式（5）。

## 5. 刚好命中所有区间时

取 $\mathcal D$ 为每段各选一枚素数的乘积集合，$d\in\mathcal D$ 满足 $d\le Y_k^2=X^{o(1)}$，所以最终甚至符合两行的原模数限制。此时所有区间都被命中，$F(dt)=(-1)^k R_{Y_0}(t)$。同一计算对素数首端给出
$$
 \sum_{d\in\mathcal D}\widetilde M_P(d)
 =\big((-1)^{k+1}\delta+o(1)\big)
 A_P\,\frac{\mathfrak S(2)e^{-\gamma}}{\log Y_0}(\log 2)^k . \tag{6}
$$
具体地，$u$ 素使 $\lambda(u)F(u)=-1$。$u+2$ 与 $m$ 互素的素数首端比例为 $D_m/\varphi(m)$，$D_m$ 为上稿中允许的有序类对数。避开 $Y_0$ 以下且不整除 $m$ 的素数给出 $(1+o(1))e^{-\gamma}m/(\varphi(m)\log Y_0)$。乘上 $S_m$ 后用 $mS_mD_m/\varphi(m)^2=\mathfrak S(2)$。每段素数倒数和为 $\log 2+O_A(L^{-A})$，各段独立求和。$w_0$ 的裸符号项已在第 4 节估计，那里对该项不需要 $\omega(d)<k$。

式（6）在模型中检出了符号扰动。对真实整数，相应的和是
$$
 \sum_{X/2<p\le X-2,\ p\ {\rm prime}}\mu(p+2)
 \prod_{j=1}^k\#\{r\mid p+2:Y_{j-1}<r\le Y_j,\ r\ {\rm prime}\}.
$$
所有孪生素数在此和里权为零。只证明这一项小还不满足式（1），不能把一个识别模型的统计量当成素数对下界。

**有限复算。** 对 $3,5,7,11,13,17$ 六枚筛素数的全部整除状态及 $0\le j\le6$，用有理数逐项检验平方权的覆盖性，按独立概率求和核对 $\mathbb E Q^2=1/Z$。另对 $1\le k\le8$ 的 510 种强制命中集合，令每段另有独立的二分之一命中概率，枚举验证符号乘积的均值仅在强制命中全部区间时非零。这只检查代数步骤。

**取舍。** 第 3 节的估计排除了旧模型中固定的非零扰动。新模型说明还要关注同时检验许多素因子的误差。停止单独加强总和或固定个数的因子检验。若继续，优先检验式（1）对两行的联合要求，尤其是如何控制因子个数随 $X$ 增长时的误差总量。
