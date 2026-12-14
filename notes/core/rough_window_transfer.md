# 试除到固定幂次后，合数还能占多少权重

> [研究状态](../archive/README.md#筛法与窗口路线) · 保留合数误收估计。暂停通过加深试除或补回未知配对数来压低 $T_*$。

[研究总纲](../../RESEARCH.md) · [统一整数标记](../models/shared_integer_labels.md) · [带符号相关和](signed_window_correlation.md) · [有限核对](../../checks/check_product_lines.py)

**研究推导，待独立复核。** 在上轮替代集合用到的大系数区间，保留真素数 $q$，对 $p$ 试除到立方根。即使收下所有通过的合数，它们的对数权重也只有原来真配对权重的 $\log 2+o(1)$。这排除了整批替换。下文还估计两端一起放宽时的误差，并说明为什么这些结果仍允许 $a=1$ 没有真配对。

## 1. 计数和结论

沿用[窗口定义](repeated_coefficients.md#1-共用系数分开窗口)和[带符号稿第 1 节](signed_window_correlation.md#1-改用带符号的偏差)。写 $v=aq\in I_i,\ p=t+\sigma v$。差侧为 $p=aq-2$，和侧为 $p=N-aq$。记
$$
 L=\log X,\quad l=\log L,\quad Y=\exp(L/l^2),\quad
 P_Y=\prod_{r\le Y,\ r\ {\rm prime}}(1-1/r),\quad R(a)=\mathbf1_{P^-(a)>Y},
$$
$$
 A=X^{3/4},\quad D=X^{0.22},\quad
 \mathcal A=\{a\le A:R(a)=1\},\quad \mathcal B=\{a\in\mathcal A:a>X^{0.55}\}.
$$
约定 $R(1)=1$。取 $1/3\le\alpha\le1/2$，允许随 $X$ 变化。对 $n>1$ 定义
$$
 T(n)=\mathbf1_{P^-(n)>n^\alpha},\quad
 b=\log\frac{1-\alpha}{\alpha},\quad
 F(n)=(T(n)-\mathbf1_{n\ {\rm prime}})\log n.
$$
通过试除的合数恰为 $n=rs$，其中 $r,s$ 是素数，$n^\alpha<r\le s$。这包括满足条件的平方，排除了素数立方。

下表各项均为 $\frac a{H_i S}\sum_{aq\in I_i}\log p\log q$，只改变求和条件。$H_i=|I_i|$，$S=\mathfrak S(|t|)$。

| 记号 | 对 $p$ 的要求 | 对 $q$ 的要求 |
|---|---|---|
| $x_{ia}$ | 素数 | 素数 |
| $u_{ia}$ | $T(p)=1$ | 素数 |
| $y_{ia}$ | $T(p)=1$ | $T(q)=1$ |

对 $\mathcal E=\mathcal A,\mathcal B$，记 $M_{\mathcal E}=\sum_{a\in\mathcal E}1/a$。由[粗数调和和](signed_window_correlation.md#4-用一个短除数和保留目标缺失的信号)，两者依次为 $(0.75+o(1))LP_Y$ 和 $(0.20+o(1))LP_Y$。对每行一致有
$$
 \sum_{a\in\mathcal E}\frac{x_{ia}}a=M_{\mathcal E}+o(1),\qquad
 \boxed{\sum_{a\in\mathcal E}\frac{u_{ia}-x_{ia}}a=bM_{\mathcal E}+o(1)},\qquad
 0\le\sum_{a\in\mathcal E}\frac{y_{ia}-x_{ia}}a\le19bM_{\mathcal E}+o(1). \tag{1}
$$

例如从 $u$ 中任选一部分，保持原来的权重定义，总量至少为 $(1-o(1))M_{\mathcal B}$，则其中真配对的权重占比至少为 $1-b-o(1)$。取 $\alpha=1/3$，至少保留约 $30.69\%$。[上轮模型第 5 节](../models/shared_integer_labels.md#5-一个能区分两者的额外检验)在 $\mathcal B$ 上保留真 $q$，却把 $p$ 全换成合数，无法通过这一关。即使另选合数也受同一限制。若从 $y$ 中选，取 $\alpha=0.499$，真配对占比至少为 $1-19\log(501/499)-o(1)>92.39\%$（充分大时）。这两个百分比都针对整段系数的加权和。

## 2. 通过试除的合数在等差数列中的分布

令 $J$ 是 $n\asymp Z$ 内任意子区间，$Z$ 介于 $X^{1/4}$ 与 $X^{21/20}$ 之间。对任意固定 $\theta<1/2,\ C>0$，有
$$
 \sum_{k\le Z^\theta}\ \max_{(c,k)=1}\ \sup_J
 \left|\sum_{\substack{n\in J\\n\equiv c\bmod k}}F(n)
             -\frac{b|J|}{\varphi(k)}\right|
 \ll_{\theta,C} ZL^{-C}. \tag{2}
$$

这里给出[乘积拆分与乘法大筛](mixed_terms.md#3-过筛合数的平均分布与短项)需要的改动。用公比 $1+L^{-K}$ 给 $r,s$ 分盒，先处理完整落在 $rs\in J,\ (rs)^\alpha<r\le s$ 内的盒子。两尺度均在 $\gg Z^{1/3}$ 和 $\ll Z^{2/3}$ 之间。权重 $\log r+\log s$ 分成两项。素数定理把总权换成积分，误差可取任意负对数幂。令 $n=rs,\ w=\log r/\log n$，则
$$
 \iint\frac{\log(rs)}{\log r\log s}\,dr\,ds
 =\int_J dn\int_\alpha^{1/2}\frac{dw}{w(1-w)}=b|J|.
$$
这里积分取完整区域。主特征去掉整除模数的素因子，每模至多损失 $O(Z^{2/3}L^2)$ 再除以 $\varphi(k)$。小导子用 Siegel–Walfisz 定理，大导子 $f\asymp U$ 用[乘法大筛](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。如上引证明，每盒每段导子的界除固定对数幂外为
$$
 Z/U+Z^{5/6}+U\sqrt Z .
$$
先固定 $K$，再把小导子的对数截断取足够高，可支付全部盒子。对每个模数先合计所有盒子的绝对误差，故允许余类和区间随模数变化。

**边界也要在模数求和内控制。** $J$ 两端各有宽 $O(ZL^{-K})$ 的余量，每模每余类至多 $O(ZL^{-K}/k+1)$ 个整数。另两条边界为 $s=r$ 和 $s=r^{(1-\alpha)/\alpha}$，后一个指数介于 1 和 2。固定 $r\ll\sqrt Z$ 时，每条边界盒中 $s$ 的总跨度为 $O(ZL^{-K}/r)$。若 $(r,k)=1$，则 $s$ 落在一个余类，若不互素则无贡献。逐模合计两条边界的带权误差至多
$$
 O\big(ZL^{3-K}+Z^{1/2+\theta}L\big).
$$
积分边界按面积及 $\sum_{k\le Z^\theta}1/\varphi(k)\ll L^2$ 估计，也可吸收。取 $K$ 足够大即得式（2），包括 $\alpha$ 靠近 $1/2$ 时没有完整盒子的情形。若另乘 $\tau(k)^B$，用单模平凡界 $O((Z/k+1)L^2)$、柯西和固定次约数矩，仍有任意对数精度。

## 3. 从单端分布到系数求和

对任意固定 $B,C>0$，有
$$
 \sum_{\substack{d\le D\\R(d)=1}}\tau(d)^B
 \left|\sum_{\substack{a\in\mathcal A\\d\mid a}}
       \frac{u_{ia}-x_{ia}-b}a\right|\ll_{B,C} L^{-C}. \tag{3}
$$
在[带符号稿第 2 节](signed_window_correlation.md#2-哪些上一行的信息能被消去)中把 $b(v)$ 换成 $F(t+\sigma v)/S-b$。具体地，先用素数定理将常数 $b$ 写成 $(ab/H_i)\sum_{aq\in I_i,\ q\ {\rm prime}}\log q$，误差可取任意对数精度。换序后，除新权和 $R(v)\mathbf1_{d\mid v}$ 外，剩下
$$
 \sum_{\substack{q\mid v,\ q\ {\rm prime}\\q\ge v/A}}\log q
 =\log v-\sum_{\substack{r\mid v,\ r\ {\rm prime}\\Y<r<v/A}}\log r
       -\sum_{\substack{r^\nu\mid v,\ r\ {\rm prime}\\\nu\ge2}}\log r .
$$
这里 $R(v)=1$，且 $q>D$，故 $d\mid v/q$ 等价于 $d\mid v$。大素数平方项仅涉及 $O(X_i/Y)$ 个位置。其余两项用模数 $k=d$ 或 $[d,r]$，保留子区间条件 $v>Ar$，重数由约数幂控制。

对 $R(v)$ 取 $h=\lfloor l^{3/2}\rfloor$ 和 $h+1$ 阶相邻容斥，分别夹住两个非负项。总模数至多 $D(X_i/A)Y^{h+1}\le X_i^{52/105+o(1)}$，可在式（2）中取 $\theta=0.498$。小素因子与 $k$ 分拆唯一，阶乘尾与上引稿相同。若 $(k,t)=1$，小素数整除 $t$ 时不能整除通过试除的 $p$，其余给出局部因子。单位长度主项分别为
$$
 \frac b{S\varphi(k)}\prod_{\substack{r\le Y,\ r\ {\rm prime}\\r\nmid t}}
 (1-1/(r-1))=\frac{bP_Y}k(1+O(L/Y)),\qquad \frac{bP_Y}k .
$$

若 $(k,t)>1$，此时不能直接把合数项置零。但有贡献时，必有素数 $r\mid(t,p)$ 且 $r\gg X_i^{1/3}$。所有这类 $p$ 至多 $O(X_i^{2/3}L)$ 个，每个位置按 $k\mid v$ 合计只付 $X_i^{o(1)}$。整数项由 $k$ 含有整除 $t$ 的某个 $r>Y$，合计至多 $X_i L^{O_B(1)}/Y$。这部分在容斥前直接估计。除以 $H_i\gg X_i/L$ 后得到式（3）。

取 $d=1$ 得到式（1）的单端合数项。另取截断 $A'=X^{0.55}$，只做 $d=1$，此时 $X_i/A'\le X_i^{10/21}$，仍可用式（2）。两次相减得到 $\mathcal B$ 版本。真素数项由带符号稿对应估计同理得到。

## 4. 两端都只做试除

对 $(a,t)=1$，令 $Z=X_i/a\ge X^{1/4}$。在 $q$ 上分别给权 $\mathbf1_{q\ {\rm prime}}\log q$ 和 $F(q)$，在 $p$ 上只筛到 $z=Z^{9/40}$，放宽了 $T(p)=1$。两种 $q$ 都没有小于等于 $z$ 的素因子。奇素数 $r\le z$ 不整除 $at$ 时，$r\mid p$ 对应 $q$ 的一个既约类，密度为 $1/(r-1)$。整除 $at$ 的素数不会整除 $p$。

按[单项上筛](repeated_coefficients.md#2-行宽改变后能否沿用单行估计)，取水平 $z^2$、参数 2。两种余项分别由 Bombieri–Vinogradov 定理和式（2）控制，允许余类依赖 $a$。按[补齐局部密度](mixed_terms.md#4-单端线性筛与两端的比较)处理整除 $at$ 的奇素数。$a$ 的素因子均大于 $Y$，对筛积的相对影响只有 $O(L/Y)$。由[线性上筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，乘回 $\log p$ 并归一化后，两项分别至多
$$
 \left(\frac{40}9+o(1)\right)\frac{\log X_i}{\log Z}\,\beta
   +O_C(L^{-C}),\qquad \beta=1,\ b .
$$
由于 $\log X_i/\log Z\le4$ 且 $160/9<18$，充分大时
$$
 0\le x_{ia}\le u_{ia}\le18,\qquad
 0\le y_{ia}-u_{ia}\le18b+O_C(L^{-C}),\qquad y_{ia}\le32. \tag{4}
$$
余项写成绝对误差，允许 $b$ 很小。对 $(a,t)>1$ 只用 $y_{ia}\ll L^2$。这些 $a$ 的倒数和即使另乘固定次约数幂也只有 $L^{O(1)}/Y$。将式（4）与式（3）合并即得式（1）。

## 5. 对相隔窗口的影响

令 $\mathcal C(w)$ 为[原相关和](signed_window_correlation.md#1-改用带符号的偏差)用数组 $w$ 计算的值，计有序行对，分母为 $m^2$，只用 $a>1$。写 $\Delta_{ia}=y_{ia}-x_{ia}$。每个乘积的变化为
$$
 \Delta_{ia}(y_{ja}-1)+(x_{ia}-1)\Delta_{ja}.
$$
在 $(a,t)=1$ 时介于 $-(\Delta_{ia}+\Delta_{ja})$ 与 $32(\Delta_{ia}+\Delta_{ja})$ 之间。其余系数总影响可忽略。故
$$
 -38bM_{\mathcal A}-o(1)\le\mathcal C(y)-\mathcal C(x)
 \le1216bM_{\mathcal A}+o(1). \tag{5}
$$
取 $\alpha=1/2-l^{-3}$，则 $b=O(l^{-3})$，$M_{\mathcal A}\asymp l^2$。此时两种相关和相差 $o(1)$。原稿的充分条件可改成 $\mathcal C(y)\le1/3+o(1)$。固定 $\alpha<1/2$ 时式（5）不给出这一精度。

**固定幂次的另一种检验。** 取[带符号稿第 4 节](signed_window_correlation.md#4-用一个短除数和保留目标缺失的信号)的 $Q$，只将构造 $Q$ 的截断改成 $X^{0.11}$。令 $\omega_a=Q(a)^2/a$。平方展开只用 $d\le D$，系数由 $\tau(d)^2$ 控制。上引平方和公式及两种短除数估计给出
$$
 M_0=\sum_{\mathcal A}\omega_a=\frac{75}{11}+\frac12+o(1)=\frac{161}{22}+o(1),
 \qquad \sum_{\mathcal A}\omega_a(x_{ia}-1)=o(1),\qquad
 0\le\sum_{\mathcal A}\omega_a\Delta_{ia}\le19bM_0+o(1).
$$
由于 $\omega_1=1$，只读 $a>1$ 的量
$$
 T_*=\frac1m\sum_i\sum_{\substack{a\in\mathcal A\\a>1}}\omega_a(y_{ia}-1)
$$
等于 $1-\bar x_1$ 加上 $a>1$ 的加权误收。可单独扣掉 $a=1$，得到更窄的区间。

- 放宽 $p$ 时，式（3）给出的全部误收为 $bM_0+o(1)$。其中 $a=1$ 的误收至多 $(40/9)b+o(1)$。确实，在这一项上 $p,q$ 尺度相同，从 $F(p)$ 出发筛 $q$，把第 4 节的两端交换即可。变换 $q=\sigma(p-t)$ 保持区间长度，局部因子不变。
- 再放宽 $q$ 时，对 $a>1$ 用式（4）合计至多 $18b(M_0-1)+o(1)$。

于是
$$
 \boxed{(M_0-40/9)b-o(1)\le T_*-(1-\bar x_1)
       \le(19M_0-18)b+o(1).} \tag{6}
$$
取 $\alpha=0.499$，充分大时新增权重介于 $0.011$ 与 $0.485$ 之间。若目标全缺，必有 $T_*>1.011$。所以独立证明 $T_*\le1+o(1)$ 就足够，若能做到 $T_*\le 3/4+o(1)$ 则有 $\bar x_1\ge1/4-o(1)$。只为这个目的，估计一次和就够了。

若希望只比较分开的窗口，定义
$$
 \mathcal K(y)=\frac1{m^2}\sum_{|i-j|\ge m/l^3}
 \sum_{\substack{a\in\mathcal A\\a>1}}\omega_a(y_{ia}-1)(y_{ja}-1).
$$
补回近邻行对由式（4）只损失 $o(1)$。对全部行对用柯西，得
$\mathcal K(y)\ge T_*^2/(M_0-1)-o(1)$。目标全缺时至少为 $22/139-o(1)$，故独立上界 $1/8+o(1)$ 也足够。

**剩下的障碍。** 两端试除能让合数误收很小，但式（6）也说明，试除越深，$T_*$ 越接近原来的目标缺额。仅仅继续加深试除没有给出上界。所缺的是不补回 $a=1$ 的独立上界。若估计只能通过完整行总和再减去未知目标，就停在这里。差侧需沿无界尺度成立，和侧需对每个充分大的偶数成立并另核实有限范围。

## 6. 有限核对

[脚本](../../checks/check_product_lines.py)沿用 $N=X=49152$ 的中央窗口，取 $1\le a\le55,\ (a,30)=1$，用最小素因子的立方与原数作严格比较。下表计分解次数，含 $a=1$，不加对数权。

| 目标 | 两端均为素数 | 只放宽 $p$ 新增 | 再放宽 $q$ 新增 |
|---|---:|---:|---:|
| 差 2 | 414 | 267 | 428 |
| 和 49152 | 835 | 536 | 825 |

脚本另查上轮两张表的合数候选均被立方根试除拦下，用有理数界核对式（6）的常数。有限计数不验证渐近分布或所需上界。
