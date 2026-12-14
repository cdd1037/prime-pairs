# 差 2 的局部奇偶反例与大系数偏差

> [研究状态](../archive/README.md#筛法与窗口路线) · 保留作局部反例和条件性推导。第 6 节另假设预印本结果。后续见[因子交换](factor_swap.md)。

[研究总纲](../../RESEARCH.md) · [带符号相关和](signed_window_correlation.md) · [有限核对](../../checks/check_local_parity.py)

**研究推导，待独立复核。** 把奇偶偏差截在 $X^{0.23}$，仍能通过原来 $d\le X^{0.22}$ 的全部检验。对差 2 调整行的范围或系数上限后，短除数检验可以越过这个截点。只用 $a>1$ 就能排除这个局部数组，并给出一段素数系数与其大倍数之间的带符号上界。若目标全缺，还能定量说明偏差无法全部集中于 $a\le X^{0.23}$。没有得到大系数总能量的独立常数上界，孪生素数猜想仍未证明。

## 1. 哪些窗口可以使用

沿用[带符号稿](signed_window_correlation.md)的差侧。记 $L=\log X,\ l=\log L,\ Y=\exp(L/l^2)$，$R(a)=\mathbf1_{P^-(a)>Y}$，$R(1)=1$，$P_Y=\prod_{r\le Y}(1-1/r)$，$r$ 表示素数。第 $i$ 行取 $X_i=2^iX,\ I_i=(X_i/3,2X_i/3]$，长度 $H_i$。写

$$
 x_{ia}=\frac a{H_i\mathfrak S(2)}
   \sum_{\substack{aq\in I_i\\q,\ aq-2\ {\rm prime}}}(\log q)\log(aq-2),
 \qquad e_i(a)=x_{ia}-1.
$$

设 $A=X^\alpha,\ B=X^\beta,\ \beta=23/100$。以下系数均满足 $R(a)=1$。在所选 $m$ 行 $0\le i<m$ 上取算术平均 $\bar e(a)$，记

$$
 E(U)=\sum_{a\in U}\frac{\bar e(a)^2}a,\quad
 E_S=E((1,B]),\quad E_T=E((B,A]),\quad
 E_P=E(\{r\ {\rm prime}: X^{0.22}<r\le B\}).
$$

原行数 $m_0=1+\lfloor L/(20\log2)\rfloor$。下表的 $\delta$ 表示可对任意固定的充分小 $\varepsilon>0$ 检验全部 $d\le X^{\delta-\varepsilon}$。末列另假设所选行的差 2 配对全部缺失，下限均容许 $o(1)$ 误差。

| 行与系数上限 | $\alpha$ | $\delta$ | 分布输入 | $E_T$ 下限 |
|---|---:|---:|---|---:|
| 原 $m_0$ 行，原上限 | $3/4$ | $9/40$ | 经典 | 本文方法未给出 |
| 前 $1+\lfloor L/(l\log2)\rfloor$ 行，原上限 | $3/4$ | $1/4$ | 经典 | $2/51$ |
| 原 $m_0$ 行，扩大上限 | $61/80$ | $19/80$ | 经典 | $2/141$ |
| 原 $m_0$ 行，原上限 | $3/4$ | $1/4$ | 另假设第 6 节的预印本估计 | $2/51$ |

第二行只在充分大的 $X$ 时是原行的子集，须重新平均。第三行包含额外的 $X^{3/4}<a\le X^{61/80}$，不能将这些系数删掉。对每一行方案，若将 $E(U)$ 展开并只留 $|i-j|\ge m/l^3$ 的有序行对，分母仍为 $m^2$，变化是 $o(1)$。这是因为[单项上筛](repeated_coefficients.md#2-行宽改变后能否沿用单行估计)在 $X_i/a\ge X^{19/80}$ 时仍给 $x_{ia}=O(1)$，故近邻总贡献 $\ll(l^{-3}+1/m)l^2$。

**经典输入的范围。** 若 $X_i\le X^\kappa$，只需 $\delta\le\min(1-\alpha,\alpha-\kappa/2)$。在[短除数证明](signed_window_correlation.md#2-哪些上一行的信息能被消去)中，$q\ge X_i/(3A)>d$，预筛容斥后的模数至多

$$
 X^{\delta-\varepsilon}(X_i/A)X^{o(1)}
 \le X_i^{1/2} X^{-\varepsilon+o(1)} .
$$

因此可用[带端点最大值的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。前段行取 $\kappa=1+1/l$，只多 $X^{o(1)}$。保留原稿的移动端点、素数幂误差和约数权处理，得到对固定 $J,C>0$ 一致成立的估计

$$
 \sum_{\substack{1<d\le X^{\delta-\varepsilon}\\R(d)=1}}\tau(d)^J
 \left|\sum_{\substack{a\le A\\d\mid a}}\frac{e_i(a)}a\right|
 \ll_{J,C,\varepsilon} L^{-C}. \tag{1}
$$

这里特意去掉了 $d=1$。第 4 节的联合上界只用式（1）。第 5 节的必要下界另外使用原稿推导的目标缺失信号。

## 2. 局部数组通过什么检验

令 $\lambda(a)=(-1)^{\Omega(a)}$，各行同取 $x^\dagger_{ia}=1-\lambda(a)\mathbf1_{a\le B}$。它在 1 处为零，各项介于 0 与 2 之间。差侧预筛已保证 $a$ 为奇数。对 $R(d)=1$，其偏差满足精确恒等式

$$
 \sum_{\substack{a\le A\\d\mid a}}\frac{e_i^\dagger(a)}a
 =-\frac{\lambda(d)}d\sum_{h\le B/d}\frac{\lambda(h)R(h)}h .
$$

只要 $d\le X^{\beta-\eta}$，$\eta>0$ 固定，右侧内和就节省任意对数幂。具体地，在粗数上以 $\mu$ 替换 $\lambda$ 只损失 $O(L/Y)$。用 $\mu R=\mu*\mathbf1_{P^+\le Y}$，光滑因子不超过 $\sqrt{B/d}$ 时用莫比乌斯和估计，超过时以 $1/\log Y$ 作 Rankin 截断，倒数和至多 $e^{-\eta l^2/2}L^{O(1)}$，详见[原稿第 5 节](signed_window_correlation.md#5-短整除估计还允许多大的相关)。对 $d$ 求和只多付固定对数幂。这验证了原检验，包括 $d=1$，甚至允许原全行经典范围的 $9/40$。该数组 $E_T=0$，而 $E_P=\log(23/22)+o(1)$。

一旦可检验到 $B$，取 $B/2<d\le B$ 为素数，内和就等于 $1/d$，合计 $\asymp1/L$，违反式（1）。这是最短的排除证明。下一步要防止少量尾部偏差补掉这个矛盾，所以还需要常数量级的估计。

**原两段常数。** 在 $\alpha=3/4$ 的原行中，目标全缺时，原稿截在 $X^{0.11}$ 的 $Q$ 给出 $\sum_{a>1} Q(a)\bar e(a)/a=1+o(1)$。计算平方和的模数至多 $X^{0.22}$，故即使只加到 $B$，剩余长度仍至少为 $X^{0.01}$。原平方和公式给两段范数平方 $35/22+o(1)$ 和 $104/22+o(1)$，分别为 $23/11-1/2$ 和 $(75-23)/11$。于是

$$
 \sqrt{35E_S/22}+\sqrt{104E_T/22}\ge1-o(1).
$$

若能量不有界，不等式已自动成立。下文替换除数权，使小段的贡献消失。

## 3. 用一段除数消去小系数

本节假设 $\delta>\beta$。取 $0<2\eta<\delta-\beta$，令 $b=\beta+\eta,\ u=\delta-\eta,\ w=u-b$。参数 $s$ 可取 1 或第 1 节素数带中的一枚素数。记

$$
 J_s=\{X^b/s<n\le X^u/s:R(n)=\mu^2(n)=1\},\quad
 Z_s=\sum_{n\in J_s}\frac1{\varphi(n)},\quad
 G_s(h)=\frac1{Z_s}\sum_{n\in J_s}
       \prod_{r\mid n}\frac{1-r\mathbf1_{r\mid h}}{r-1}.
$$

与原稿的区别是正交展开只保留一段 $n$。写 $G_s(h)=\sum_{d\mid h}c_s(d)$，则 $c_s(1)=1$，在平方自由的粗数上

$$
 c_s(d)=\frac{\mu(d)d}{Z_s}\sum_{\substack{n\in J_s\\d\mid n}}\frac1{\varphi(n)}.
$$

其余系数为零。以下对 $s$ 一致成立。

* $Z_s=P_Y Lw+O_C(L^{-C})$，$c_s(d)=O_\eta(1)$，支持于 $d\le X^u/s$。
* $d\le B/s$ 且 $R(d)=1$ 时，$c_s(d)=\mu(d)+O_{\eta,C}(L^{-C})$，任意 $C>0$。故 $1<h\le B/s$ 的粗数满足 $G_s(h)\ll_{\eta,C}\tau(h)L^{-C}$。

验证时，在各段以 $1/n$ 换掉 $1/\varphi(n)$，因粗数的 $n/\varphi(n)=1+O(L/Y)$，大平方及与 $d$ 共享素因子的倒数和也至多 $L^{O(1)}/Y$。写 $n=dk$ 后，小 $d$ 情形的下端 $X^b/(sd)\ge X^\eta$，可对两端应用原稿的粗数调和和公式，常数项相消。任意 $d$ 的上界则用到 $X^u$ 的粗数倒数和 $O(P_Y L)$ 即可。

**二阶矩。** 对下文需要的整个区间有

$$
 \sum_{\substack{B/s<h\le A/s\\R(h)=1}}\frac{G_s(h)^2}h
 =K_\eta+o(1),\qquad
 K_\eta=\frac{\alpha-(b+u)/2}{u-b}.
 \tag{2}
$$

为核对截去小 $n$ 后的交叉项，写 $G_s(h)^2=\sum_{k\mid h}v_k$，$|v_k|\ll_\eta\tau(k)^2$。仿照[原平方和推导](signed_window_correlation.md#4-用一个短除数和保留目标缺失的信号)，对每个素数独立以 $1/r$ 的概率选中，正交性给 $\sum v_k/k=1/Z_s$。固定 $r$ 被选中时，不含 $r$ 的基项 $n$ 的系数变成 $(\mathbf1_{n\in J_s}-\mathbf1_{nr\in J_s})/Z_s$。无条件均值减去条件均值再除以 $r-1$，得

$$
 -\sum_{r\mid k}\frac{v_k}{k}=
 \frac1{Z_s^2}\sum_{\substack{m\in J_s\\r\mid m}}
 \frac{2\mathbf1_{m/r\in J_s}-1+1/(r-1)}{\varphi(m)} .
$$

此处对固定 $r$ 求和于 $k$。设 $\xi=\log s/L$。乘以 $\log r$ 再对 $r$ 求和，负的一项在分子贡献 $-Z_sL((b+u)/2-\xi+o(1))$，由前述调和和及分部求和得到。交叉项置 $m=nr$，分子变为

$$
 2\sum_{n\in J_s}\frac1{\varphi(n)}
 \sum_{\substack{Y<r\le X^u/(sn)\\r\nmid n}}
 \frac{\log r}{r-1}
 = Z_sL(w+o(1)).
$$

内和等于 $\log(X^u/(sn))+O(\log Y+1+L/Y)$，上限低于 $Y$ 时该误差仍成立。剩余 $1/(r-1)$ 修正为 $O(Z_sL/Y)$。

因 $k\le(X^u/s)^2$，故 $A/(sk)\ge X^{\alpha-2u}$。对 $h$ 的调和和换序后，从 1 加到 $A/s$ 的二阶矩为

$$
 \frac{P_Y\log(A/s)+O(1)}{Z_s}
 -P_Y\sum_k\frac{v_k\log k}{k}+o(1)
 =\frac{\alpha-\xi+w-(b+u)/2+\xi}{w}+o(1).
$$

$h=1$ 恰占 1，余下小段为 $o(1)$，得式（2）。$s$ 的两项相消是后面逐素数使用同一常数的原因。

## 4. 仅用 a > 1 的联合上界

两行的 $p_j=aq_j-2$ 满足

$$
 p_1q_2-p_2q_1=2(q_1-q_2).
$$

反过来，若 $q_1,q_2$ 是不同素数，由 $(p_1+2)q_2=(p_2+2)q_1$ 知两边有公共整数系数 $a$。相隔窗口中若 $q_1=q_2$，方程迫使 $p_1=p_2$，与窗口不交矛盾。故在施加同一 $a$ 范围、预筛和窗口条件后，这个方程精确重现共用系数的乘积。仅写出方程没有额外节省。在素数带内，$e_i(a)e_j(a)/a$展开后，双计数项正是这些四素数解的带权和。逐系数的乘积权为 $a(\log p_1)(\log q_1)(\log p_2)(\log q_2)/(H_iH_j\mathfrak S(2)^2)$，另须保留 $(-x_{ia}-x_{ja}+1)/a$。

记 $\mathcal P=\{r\ {\rm prime}:X^{0.22}<r\le B\}$。对 $r\in\mathcal P$，在 $a=rh$ 上使用 $G_r(h)$。把式（1）中的模数取为 $rd$，则 $1<rd\le X^u$，即使 $r\mid d$ 也成立。按 $r$ 合计的重数至多为约数函数。结合小段消去得到

$$
 \sum_{r\in\mathcal P}\left|
 \frac{e_j(r)}r+
 \sum_{\substack{B<a\le A\\r\mid a}}\frac{G_r(a/r)e_j(a)}a
 \right|\ll_{\eta,C}L^{-C} . \tag{3}
$$

定义 $F_i(a)=\sum_{r\in\mathcal P,\ r\mid a}e_i(r)G_r(a/r)$。将式（3）乘上另一行的有界偏差再平均，得

$$
 \boxed{\frac1{m^2}\sum_{|i-j|\ge m/l^3}
 \sum_{B<a\le A}\frac{F_i(a)e_j(a)}a=-E_P+o(1)\le o(1).} \tag{4}
$$

只须对素数带补回近邻，因为式（3）对每对行都成立。式（4）是素数系数与其大倍数的混合相关上界。它不要求目标缺失，未使用 $a=1$，也没有把普通的同系数相关和估为非正。

再将式（3）先对行平均，对每个 $r$ 用式（2）和柯西。记 $T_r=\sum_{B<a\le A,\ r\mid a}\bar e(a)^2/a$，则 $|\bar e(r)|/r\le\sqrt{(K_\eta+o(1))T_r/r}+\epsilon_r$，其中 $\sum_r|\epsilon_r|\ll_{\eta,C}L^{-C}$。两边乘 $|\bar e(r)|$ 后合计，再用柯西。因 $a\le X^{61/80}$ 最多含三枚带内不同素数，$\sum_rT_r\le3E_T$，于是

$$
 \boxed{E_P\le3K E_T+o(1),\qquad K=\frac{\alpha-\beta}{\delta-\beta}-\frac12.} \tag{5}
$$

先固定 $\eta$ 再令其趋零。因为 $E_P=O(1)$，仅需在 $E_T$ 有界的子列上取极限。前段行取 $3K=153/2$。局部数组的 $E_P>0$ 与 $E_T=0$ 在这一范围内不相容。

## 5. 目标全缺时的尾部下限

这里才加入目标全缺的假设。取[带符号稿式（5）](signed_window_correlation.md#4-用一个短除数和保留目标缺失的信号)的 $Q$，截断 $X^{0.22}$。原必要条件为 $\sum_{1<a\le A}Q(a)\bar e(a)/a=1+o(1)$。扩大上限时，同一证明仍成立，因为第 1 节的模数条件在 $d=1$ 也成立。$G_1-Q$ 展开后常数项为零，故式（1）允许把这个信号从 $Q$ 转到 $G_1$。由小段消去及式（2），

$$
 1+o(1)=\sum_{B<a\le A}\frac{G_1(a)\bar e(a)}a
 \le\sqrt{(K_\eta+o(1))E_T}.
$$

令 $\eta\downarrow0$ 得 $E_T\ge 1/K-o(1)$，即第 1 节表中的常数。这里的 $G_1$ 是按 $s=1$ 选取的普通除数权，求和只在 $a>B$。本节只传递已有必要条件，不用它倒推独立上界。

**能否关闭差距。** 只用相隔窗口、完整乘积方程和上述整除检验，尚未得到与此下限冲突的上界。把第 2 节数组的截点换成 $X^{0.26}$，它便通过本文 $d\le X^{1/4}$ 的短检验，而 $E_T$ 至少含有 $(X^{0.23},X^{0.26}]$ 的粗数倒数和，达到 $(0.03+o(1))LP_Y\to\infty$。这只是检验系数数组的反例，没有构造出满足真实素性和乘积方程的整数集合。式（4）给出的非正号允许这些偏差转移。若把式（5）中的相对上界当成 $E_T$ 的绝对上界，不等号方向就错了。

取前段行，在无界尺度上独立证明 $E_T\le c+o(1)$、$c<2/51$ 即足够。把尾部一次和改写成完整行减去目标配对数只会复述必要条件，至此停止。

## 6. 原行和原上限的条件性延伸

**本节单独假设** [Runbo Li 预印本 v2 的 Theorem 1.1 (IV)](https://arxiv.org/pdf/2611.29075v2#page=3)，未独立审核该预印本的证明。前段行及扩大上限的两项经典结果均不依赖它。这里只用差侧固定余类 $-2$。

对原 $m_0$ 行取 $\alpha=3/4$，$d\le X^{1/4-\varepsilon}$，仍有 $q>d$。短除数证明中只有乘上额外素数 $r<X_i/A$ 时模数可能超出平方根。为证明式（1），先给每个 $d$ 乘任意实符号和 $\tau(d)^J$，最后选择内和符号。预筛容斥模数记为 $h\le Y^{\lfloor l^{3/2}\rfloor+1}=X^{o(1)}$，其素因子均不超过 $Y$。对 $r>Y$，若 $r\nmid d$，模数为 $rdh$。可先对全部 $r,d$ 使用这个乘积，再将 $r\mid d$ 的部分从 $rdh$ 改为 $dh$，这两项均在 $X^{1/2-2\varepsilon+o(1)}$ 以内（取 $\varepsilon<1/100$），用经典分布估计处理。

预印本所需两组变量取 $q_1=r,\ q_2=dh$，奇模数才需处理，偶模数上的大素数项为空。去掉移动端点后权重确实分离，$dh$ 中的大小素因子拆分唯一。上界为

$$
 Q_1=X_i/X^{3/4},\qquad Q_2=X^{1/4-\varepsilon+o(1)}.
$$

写 $X_i=X^\kappa$，$1\le\kappa\le1.05$。对 $x\asymp X_i$，$Q_2\le x^{1/4-\varepsilon/2}$，且
$6(\kappa-3/4)+1/4-2\kappa=4\kappa-4.25\le-0.05$，所以 $Q_1^6Q_2\le x^{2-c}$，某个固定 $c>0$。这正是该条的两个范围条件。不能仅凭总模数指数应用预印本。

具体处理 $v>Ar$ 时，把 $I_i$ 切成 $O(L^M)$ 个等长小区间。每段用左端点取代 $v$ 决定 $r$ 的截断，于是 $r$ 权重与 $dh$ 权重分离。对给定 $r$ 只会错过一个小区间。按模数 $rdh$ 逐项数整数，误差累计 $\ll L^{O_J(1)}(X_i L^{-M}+Q_1Q_2)$，主项的区间替换满足同一界。$r\mid d$ 的修正可直接保留移动端点。选足够大的 $M$，再在预印本估计中选更高对数精度，支付区间数和分部求和的代价。$r$ 上的 $\log r$ 先除以 $O(L)$ 化为有界权。相邻阶容斥对正负的 $d$ 权重分别实施，主项与原稿相同。这就条件性地给出式（1）在 $\delta=1/4$ 的版本。

## 7. 有限核对

运行 `python -B checks/check_local_parity.py`。脚本用有理数检查三组除数区间的展开、平方和与逐素数对数矩，保留截断奇偶和的有限余项。另在 $(2^{k-1},2^k]$、$k=12,14,16$ 的三个样本中，取 $1<a\le55,\ (a,6)=1$，共计 15,103 对跨行共用系数的分解。以两端不同的整数权检查乘积方程和计数乘法，并保留式（3）的有限小段与整除余项。样本不检验渐近估计或预印本。
