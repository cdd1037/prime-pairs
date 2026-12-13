# 差 2 的真因子和 · 负贡献与充分门槛

[研究总纲](../../RESEARCH.md) · [真因子和的定义](twin_log_average.md#5-先用真实的除数恒等式) · [续稿的联合估计](twin_joint_balance.md) · [常数核验](../../checks/check_composite_pairs.py)

**研究推导，待独立复核。** 保持原来的筛权。除去可忽略的平方因子后，真因子和的负贡献全部来自 $p+2$ 为半素数的位置。重算普通主项后，为了得到相同的孪生对数下界，真因子和的充分下界可从 $-0.147V$ 放宽到 $-0.365V$。单独上估负贡献只能保证约 $-11.56V$。第 3 节给出一项检验，解释为什么旧门槛可能过严。没有证明新门槛成立。

## 1. 哪些位置需要扣减

取 $X/2<m\le X-2$，$n=m+2$。令 $L=\log X,\ l=\log L,\ Y=\exp(L/l^2)$，$V=(X/2-2)\mathfrak S(2)/L^2$，$T$ 为窗口内孪生对数。取
$$
 a=0.1,\qquad \theta=0.4899,\qquad z=X^a,\quad y=X^{1/3},\quad E=X^\theta .
$$
沿用[两组线性筛权](../archive/signs/twin_sifted_composites.md#4-只留下一个单向上界)。写 $L^\pm(v;D,c)$ 为水平 $D$、筛素数 $Y<r\le c$ 的上下权除数和，$R(v)=\mathbf1_{P^-(v)>Y}$。下式的 $r$ 取素数。

* $P$ 行固定 $m$ 为素数，$v=n$，取
$$
 w_P(v)=R(v)\left(L^-(v;E,z)-\frac12\sum_{z<r\le y,\ r\mid v} L^+(v;E/r,z)\right).
$$
* $G$ 行固定 $n=rsq$，三个因子均素，$z<r\le y<s\le q$，$v=m$，取 $w_G(v)=-R(v)L^+(v;E,\sqrt E)/2$。

在两行中分别求和，记
$$
 U=\sum_{i,v} w_i(v),\qquad
 D_\mu=\sum_{i,v}w_i(v)\sum_{e\mid v,\ 1<e<v}\mu(e),\qquad
 2T\ge 2U+D_\mu+o(V).
$$
最后的不等式来自[前稿第 5 节](twin_log_average.md#5-先用真实的除数恒等式)。非平方自由的 $v$ 若有贡献，必有大于 $Y$ 的素数平方整除它。这样的位置共 $O(X/Y)$ 个，权重由固定次约数函数控制，由柯西与约数矩界可忽略。

平方自由的 $v>1$ 上，真因子和在素因子个数为奇数时为零，为偶数时为 $-2$。$G$ 行权非正。$P$ 行有正权时，下筛性质要求 $P^-(v)>z$，此时各除数和都等于 1，故 $v$ 至多有一个素因子在 $(z,y]$。又因 $y^3=X$，至多两个素因子大于 $y$。若总数为偶数，只可能是两个。

令 $B$ 对 $m$ 素且 $n=rq,\ z<r<q$、$r,q$ 均素的位置计数，$r\le y$ 时计 $1/2$，否则计 1。令 $Q$ 为两行中 $v$ 平方自由、素因子数为偶数且 $w_i(v)<0$ 的 $-w_i(v)$ 之和。于是
$$
 D_\mu=2(Q-B)+o(V). \tag{1}
$$
这两个量都只计待筛端为合数的位置。

**直接下界。** 先不要求 $m$ 素。按素数定理对较小因子分部求和，在 $(X/2-2)/L$ 单位下，带权半素数质量为
$$
 b_*=\frac12\int_a^{1/3}\frac{du}{u(1-u)}
       +\int_{1/3}^{1/2}\frac{du}{u(1-u)}
     =\tfrac12\log(9/2)+\log2 .
$$
两因子均超过 $X^a$，由[乘积分盒与乘法大筛](mixed_terms.md#3-过筛合数的平均分布与短项)，可在 $X^{1/2-\epsilon}$ 水平上对 $m=n-2$ 使用线性上筛。两块尺度都至少是常数倍的 $X^a$，大导子两项分别节省 $X^{a/2}$ 和 $X^\epsilon$。筛参数取 2，令 $\epsilon\downarrow0$，得 $B\le(4b_*+o(1))V$。仅用 $Q\ge0$ 给出
$$
 D_\mu\ge(-8b_*+o(1))V,\qquad 8b_*\approx11.56149.
$$

## 2. 保留筛函数的积分修正

[原下界](../archive/signs/twin_sifted_composites.md#4-只留下一个单向上界)在下筛中舍去了一项正积分，在上筛中用二次式放大另一项。这里把两项合算。令 $s=\theta/a=4.899,\ h(t)=\log(t-1)/t$，并写
$$
 J=\int_2^{s-2}h(t)\log\frac{s-1}{t+1}\,dt,\qquad
 I=\int_a^{1/3}\frac{\log(2-3u)}{u(1-u)}\,du .
$$
下文得到
$$
 \boxed{\displaystyle
 \frac UV\ \ge\
 \frac{2\log(s-1)-\log\frac{\theta-a}{a(3\theta-1)}-2J-I}{\theta}
 +o(1)\ \ge\ 0.186+o(1).} \tag{2}
$$

**筛法输入。** 普通分布、指定一个标记素数时的唯一分拆及 $G$ 行的质量 $I$ 沿用[换位稿第 3 节](../archive/signs/parity_switch.md#3-普通分布与带符号分布的分工)。对 $Y$ 以下的预筛用相邻阶容斥，合并模数不超过 $X^{0.49}$。使用 [Rosser–Iwaniec 上下权的主项界，引理 14.7](https://www.suzuyu1729.com/notes/NagoyaSeminar2022/RosserIwaniec.pdf#page=97)与[一维筛函数](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)。这里小素数已预筛，局部密度 $1/(r-1)$ 限于 $r>Y$，区间筛积比的上界仍成立。也可直接将预筛权与从所有奇素数起筛的权比较。按递减素因子展开容斥，在首次违反水平条件的前缀停下，每项误差为该前缀的整除指示乘上没有更小筛素因子的指示。上权的误差同为正，下权同为负。先精确筛到 $Y$ 只删去末素因子不超过 $Y$ 的误差，故可沿用完整筛的同向界。

**下筛。** 令 $F,f$ 为上、下筛函数。记 $\widehat F(x)=xF(x)/(2e^\gamma)$，$\widehat f$ 同理。由延迟微分关系，
$$
 \widehat F(x)=1+\int_2^{\max(2,x-1)}h(t)\,dt\quad(1\le x\le 5),\qquad
 \widehat f(s)=\log(s-1)+J.
$$
后式来自将 $\widehat F(x-1)/(x-1)$ 从 2 积到 $s$ 并换序。因此 $P$ 行第一项除以 $V$ 至少为 $2(\log(s-1)+J)/\theta+o(1)$。

**带标记的上筛。** 对 $r=X^u$，参数为 $(\theta-u)/a$，始终在 $(1,4)$ 内。含 $1/2$ 的扣减项除以 $V$ 至多为
$$
 \begin{aligned}
 \int_a^{1/3}\frac{\widehat F((\theta-u)/a)}{u(\theta-u)}\,du
 &=\frac1\theta\log\frac{\theta-a}{a(3\theta-1)}
   +\frac{J+K}{\theta},\\
 K&=\int_2^{s-2}h(t)\log(s-1-t)\,dt .
 \end{aligned}
$$
上界略去 $o(1)$。换序时 $u$ 的积分区间为 $[a,\theta-a(t+1)]$，其右端始终小于 $1/3$。

**两项的关系。** 在 $x,y,z\ge1,\ x+y+z\le s-1$ 上积分 $dx\,dy\,dz/(xyz)$。先固定 $t=x+y$，积分为 $2K$。再按总和 $w=x+y+z$ 积分，用 $1=(x+y+z)/w$ 和对称性，积分为
$$
 3\int_3^{s-1}\frac{dw}{w}\int_2^{w-1}2h(t)\,dt=6J.
$$
所以 $K=3J$。两项修正合计 $(2J-4J)/\theta$。$G$ 行上筛参数为 2，扣减至多为 $I/\theta+o(1)$，得到式（2）。

**数值界。** [有理数复算](../../checks/check_composite_pairs.py)用 1024 等分，在每段上分别放大 $J$ 的两个对数、缩小分母。$I$ 用梯形上和。令 $x=1-3u$，被积函数正比于 $\log(1+x)g(x)$，其中 $g(x)=1/(1-x)+1/(2+x)$。由 $g''>0,\ g'/g=(1+2x)/((1-x)(2+x))\ge1/2$ 知乘积凸。对数用有理数上下界，每个积分小段向上舍入到 $10^{-12}$。式（2）中主系数的下界超过 $0.18607$。

## 3. 用独立计数检查旧门槛

作一个只去掉两端关联的对照。对 $P$ 行在 $X/2+2<v\le X$ 的所有整数上求和，乘 $\mathfrak S(2)/L$。对 $G$ 行在 $X/2<v\le X-2$ 上求和，乘 $I\mathfrak S(2)/L$。待筛端的 $R,w_i,\mu$ 与因子分解全部保留。用下标 0 表示这样定义的 $U_0,D_{\mu,0},B_0,Q_0$。这个对照不再强制另一端的真实素性或三因子条件。

**普通权不变到主项。** 有 $U_0=U+o(V)$。对每个筛模数 $d$，真实行和对照行的局部密度分别为 $1/\varphi(d)$ 和 $1/d$。因 $d$ 的素因子均超过 $Y$，二者之比为 $1+O(L/Y)$。预筛积之比为
$$
 \frac{\prod_{2<r\le Y}(1-1/(r-1))}{\prod_{r\le Y}(1-1/r)}
 =\mathfrak S(2)(1+O(1/Y)).
$$
分子分母的乘积均取素数。真实行的初始质量分别为 $(X/2-2)/L$ 和 $I(X/2-2)/L$，相对误差 $O(1/L)$，第二项由固定因子区间的素数定理和分部求和得到。按第 2 节处理真实行的余项，对照行的预筛容斥只需取整。因 $\sum_{d\le E,R(d)=1}1/\varphi(d)\ll l^2$，即使主项按模数取绝对值也只放大到 $O(Vl^4)$，上述相对误差可吸收。

**带符号和在对照中消失。** 令 $H_{\mu,0}$ 表示对照中 $w_i(v)\mu(v)$ 的和。有 $H_{\mu,0}=o(V)$。对固定 $d$ 写 $v=dh$，将 $\mu(v)R(v)$ 换成 $\mu(d)\mu(h)R(h)$。非互素时有大于 $Y$ 的素数平方整除 $v$，合计误差仍可忽略。设 $Z\asymp X/d$，则
$$
 \sum_{h\le Z}\mu(h)R(h)
 =\sum_{\substack{b\le Z\\P^+(b)\le Y}}\sum_{j\le Z/b}\mu(j)
 \ll_A Z/L^A.
$$
这里 1 也计入光滑数。恒等式由欧拉因子相消得到。$b\le\sqrt Z$ 用[莫比乌斯和的素数定理估计](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)，因 $Z\gg X^{1-\theta}$ 可取任意对数精度。其余 $b$ 的倒数和至多为
$$
 Z^{-1/(2\log Y)}\prod_{r\le Y,\ r\ {\rm prime}}
 (1-r^{-1+1/\log Y})^{-1}\ll e^{-c l^2} L^{O(1)}.
$$
按区间作差再对 $d$ 求和即得结论。

所以对照满足
$$
 D_{\mu,0}=-U+o(V)\le(-0.186+o(1))V. \tag{3}
$$
即使对照中的符号已经充分抵消，旧条件 $D_\mu/V\ge-0.147-o(1)$ 仍会失败。这说明旧条件还要求额外的有利偏差。式（3）没有给真实差 2 的 $D_\mu$ 定号。

## 4. 新门槛与两笔偏差

写 $\langle\cdot\rangle$ 为[连续二倍窗口的等权平均](twin_log_average.md#1-跨尺度需要怎样的精度)，每个窗口先除以自己的 $V$。由式（2）得到
$$
 \boxed{\displaystyle
 \langle D_\mu/V\rangle\ge-0.365-o(1)
 \quad\Longrightarrow\quad
 \langle T/V\rangle\ge0.0035-o(1).} \tag{4}
$$
这里 $2\times0.186-0.365=0.007$。若能沿无界尺度逐窗满足左侧的界，也足够。原门槛与新门槛都是充分条件。

还可以保留每个窗口的实际 $U$。由式（1）、（3）和 $B_0=(b_*+o(1))V$，有 $Q_0=b_*V-U/2+o(V)$，从而
$$
 T\ge U/2-(B-B_0)-(Q_0-Q)+o(V). \tag{5}
$$
同一组窗口上，以下两条合用即可推出正下界。
$$
 \left\langle\frac{B-B_0}V\right\rangle\le0.045+o(1),\qquad
 \left\langle\frac{Q_0-Q}V\right\rangle\le0.045+o(1).
$$
它们给出 $\langle T/V\rangle\ge0.003-o(1)$。反过来，若没有新孪生对，两个平均偏差中至少一个必须达到 $0.0465-o(1)$。这里不要求分别估到零，也允许一项的收益弥补另一项的损失。

**还差多少。** 单独用第 1 节的换位上筛，第一笔偏差只能压到 $3b_*+o(1)\approx4.336$。第二笔只用 $Q\ge0$ 和式（2），上界系数仍有 $b_*-0.093\approx1.352$。两条 $0.045$ 的估计都未证明。今后若研究半素数上界，应同时给出补偿项的来源，或直接限制两笔偏差之和。单独细算筛函数不足以弥合差距。

**有限核对。** 把 $Y$ 暂取为 2，逐行只保留平方自由的 $v$，按递减素因子枚举筛权和真因子。表中 $D_\mu$ 由真因子直接求和，$B,Q$ 按权的正负另计。

| $X$ | $B$ | $Q$ | $D_\mu$ | $2(Q-B)$ |
|---:|---:|---:|---:|---:|
| 100000 | 637 | 283.5 | −707 | −707 |
| 1000000 | 4734.5 | 2228 | −5013 | −5013 |

样本只检验式（1）的平方自由部分。[常数校验](../../checks/check_composite_pairs.py)另核对式（2）的积分和式（4）的算术，均不验证渐近推导。
