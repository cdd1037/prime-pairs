# 周期标记能否避开两种乘积方程

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [跨行反例](shared_labels.md) · [有限复算](../../../checks/check_product_lines.py)　2026 年 12 月 13 日

**结论。** 在下述周期和目标范围内，若单侧总量与真实次数对齐，重合数与基准量之比趋于零，当且仅当几乎所有标记质量集中在某一个素数的倍数上。这个素数可以随尺度变化。若每个素数最多占 $60\%$，则至少保留基准量的 $48\%-o(1)$，且这个比例可达到。两个方程分别成立。这个推导使用真实素数 $r,p$，只对大因子 $s,q$ 的标记限定模型。解析部分尚待独立复核。

## 1. 模型与结论

沿用[乘积直线稿](../../core/product_lines.md)。令 $m=rs,\ n=pq=\epsilon m+t$，两端都落在 $(X/2,X]$，允许 $m$ 的区间长度为 $H$。取 $X=2^k$ 或 $X=4P$（$P$ 为趋于无穷的素数），取 $(\epsilon,t)=(1,2)$ 或 $(-1,3X/2)$。写
$$
 L=\log X,\quad z=X^{1/3},\quad b=L/(\log L)^{3/2},\quad
 W_u=\prod_{\ell\le u}\ell,\quad W=W_{L/(\log L)^2}.
$$
$\ell$ 均指素数。取固定 $1/3<\alpha\le1/2$，令 $Y=\min(X^\alpha,X^{1/2-1/\log L})$。遍历不同素数 $z<r,p\le Y$ 的有序对。两种目标均有 $(rp,t)=1$。仍只保留 $(sq,W)=1$ 的位置。

令 $F$ 为模 $M$ 的 $[0,1]$ 值函数，若 $(v,W_b)>1$ 则 $F(v)=0$。周期可以随 $X$ 变化，但须满足
$$
 W_b\mid M,\qquad M\le X/(Y^2L^6),\qquad (M,t)\le L.
$$
例如平方自由周期在两列尺度上都满足最后一条。$X=4P$ 时无需限制 2 的幂次。对固定 $\alpha<1/2$，周期可以达到 $X^{1-2\alpha}/L^6$。在完整的 $\alpha=1/2$ 范围，[原反例](shared_labels.md#6-分块均方精度仍允许两题同时零重合)的周期也在界内。

两端用同一个权 $x_v=F(v)h(v)$。可选 $h(v)=1$ 或 $h(v)=L/\log v$，后者要求 $F\le1/2$，因 $v>Y$ 且 $v>X/(2Y)>\sqrt X$，均有 $x_v\le1$。记
$$
 \delta=\frac1M\sum_{v\bmod M}F(v),\quad
 \rho_\ell=\frac1{M\delta}\sum_{\substack{v\bmod M\\\ell\mid v}}F(v)
 \quad(\ell\mid M,\ \ell>b),\qquad \rho_*=\max_\ell\rho_\ell .
$$
空集的最大值和空和都记零。若 $\ell\nmid M$，在模 $\ell M$ 的完整周期上该份额恰为 $1/\ell$，一致趋零。假设 $\delta\gg1/L$。定义 $c_h=\int_{1/3}^{\alpha}h(X^{1-u})\,du/u$。单位权时 $c_1=\log(3\alpha)$，对数修正时 $c_h=\log(2\alpha/(1-\alpha))$。

在所有保留位置上汇总 $T_x=\sum x_s x_q$，每个有序位置计一次。记 $\mathfrak S(t)$ 为[奇异级数](../../core/unified_pairs.md)。则
$$
 \boxed{\frac{T_x}{H\mathfrak S(t)(\delta c_h)^2}
 =1-\sum_{\ell\mid M,\ \ell>b}\rho_\ell^2+o(1)
 \ \ge\ 1-\rho_*-o(1).} \tag{1}
$$
这也给出反方向的检验。若 $\rho_*\to1$，左端趋零。若两个不同素数各占一半且其余平方和可忽略，则左端趋于一半。这里的分母随标记密度而变，第 4 节将它与真实单侧总量对齐。

## 2. 怎样对两个真实小素因子求平均

对模 $M$ 函数 $F,G$，定义一个完整周期的平均
$$
 K_{r,p}(F,G)=\frac1M\sum_{a\bmod M} F(r^{-1}a)G(p^{-1}(\epsilon a+t)).
$$
$M<z$，两个逆元都存在。沿整数直线的参数 $j$，$m$ 每次增加 $rp$，模 $M$ 遍历全部余类。两端取 $F$ 时，位置筛已由支撑保证。把 $h(s),h(q)$ 分别换成 $h(X/r),h(X/p)$，相对误差一致为 $O(1/L)$。每行的残缺周期及端点误差为 $O(M)$。设
$$
 a_r=h(X/r)/r,\qquad C_h=\sum_{z<r\le Y,\ r\ {\rm prime}}a_r=c_h+o(1).
$$
最后一步用素数倒数和与偏和。将 $r,p$ 独立按 $a_r/C_h$ 抽取，记期望为 $\mathbb E_{\rm pr}$。补入对角的费用至多 $O(H/z)$，于是
$$
 T_x=(1+O(1/L))H C_h^2\mathbb E_{\rm pr}K_{r,p}(F,F)
       +O(Y^2M+H/z).
$$

**换成均匀单位的误差。** 记 $\mathbb E_U$ 为 $r,p$ 独立均匀取模 $M$ 单位时的期望。下式也允许两个乘子分别使用不同的上述抽取权，且 $F,G$ 可为任意 $[0,1]$ 值函数。
$$
 \mathbb E_{\rm pr}K_{r,p}(F,G)=\mathbb E_U K_{r,p}(F,G)+O(L^{-5}). \tag{2}
$$
关键是只在小分母上使用素数的余类等分布。大分母由目标 $t$ 带来的相位抵消处理。

写 $e(x)=\exp(2\pi i x)$，$\widehat F(\xi)=M^{-1}\sum_{v\bmod M}F(v)e(-v\xi)$。将 $\xi$ 约成 $a/d$，$d\mid M$，$a\in U_d=(\mathbb Z/d\mathbb Z)^\times$。展开并对位置求和，分母 $d$ 的贡献为
$$
 D_d=\sum_{a\in U_d} e(at/d)
 \underbrace{\mathbb E_r\widehat F(-\epsilon ra/d)}_{A(a)}
 \underbrace{\mathbb E_p\widehat G(pa/d)}_{B(a)} .
$$
常数频率单独相等。对 $d\le L^{16}$，由 [Siegel–Walfisz 估计](https://icmu.ua/f/240358/x/2a4eb35b21/numbers-in-the-universe-tao-course-notes.pdf#page=8)和偏和，每个单位类的抽取概率与 $1/\varphi(d)$ 相差 $O_A(L^{-A})$，$A$ 任意固定。因区间下端为 $X^{1/3}$，可吸收权重及求和损失。每个频率的两项均有界，取 $A=60$ 足以支付至多 $L^{16}$ 个单位类和 $O(L^{32})$ 个频率。

对大分母令 $E_F(d)=\sum_{a\in U_d}|\widehat F(a/d)|^2$。设 $\nu$ 是 $r$ 模 $d$ 的概率分布，$B_\nu=\varphi(d)\sum_u\nu(u)^2$。只按整数计，单类中 $1/r$ 的和为 $O(1/z+L/d)$，故 $B_\nu\ll L$。均匀分布时 $B_\nu=1$。对 $p$ 记相应量为 $B_\mu$。

现在在乘法群 $U_d$ 上展开 $A(a)$，特征系数用群平均归一化。其系数绝对值之和至多
$$
 \sqrt{B_\nu E_F(d)/\varphi(d)}.
$$
事实上，乘子平均把原函数 $a\mapsto\widehat F(-\epsilon a/d)$ 的每个特征系数乘以 $\sum_u\nu(u)\chi(u)$ 或其共轭。两组系数平方和分别为 $E_F(d)/\varphi(d)$ 与 $B_\nu$，用 Cauchy 即得。$B(a)$ 同理。

对任意特征 $\chi$，和 $\sum_{a\in U_d}\chi(a)e(at/d)$ 的绝对值在 $t$ 的单位轨道上相同。轨道大小为 $\varphi(d/(d,t))$，对所有模 $d$ 的频率用加法 Parseval，平方和为 $d\varphi(d)$。因此
$$
 |D_d|\le
 \sqrt{\frac{d}{\varphi(d)\varphi(d/(d,t))}}\,
 \sqrt{B_\nu B_\mu E_F(d) E_G(d)}. \tag{3}
$$
由 $(d,t)\le L$ 和 $\varphi(n)\gg n/\log(2n)$，能量前的因子至多 $O(L^{5/2}/\sqrt d)$。在 $d>L^{16}$ 上这为 $O(L^{-11/2})$。又 $\sum_{d\mid M} E_F(d)\le1$，$G$ 同样成立，对 $d$ 用 Cauchy 后不损失约数个数。两种分布的大分母部分都可舍去，式（2）得证。

## 3. 共同素因子造成的损失

固定两个余类 $s,q\bmod M$，均通过 $b$ 筛选。均匀单位平均下，它们在 $K_{r,p}$ 中的贡献系数为 $M^{-2}$ 乘以各素数幂的局部因子。具体地，对 $\ell^a\parallel M$，局部因子是 $\ell^a$ 乘以 $pq-\epsilon rs\equiv t\bmod\ell^a$ 成立的概率。

| 条件 | 局部因子 |
|---|---:|
| $\ell\nmid sq$ | $\ell(\ell-2+\mathbf1_{\ell\mid t})/(\ell-1)^2$ |
| $\ell$ 恰整除一端 | $\ell/(\ell-1)$ |
| $\ell$ 同时整除两端 | $0$ |

后两行只涉及 $\ell>b$，此时 $\ell\nmid t$。第一行可先选 $r$，再检查唯一解 $p$ 是否为单位。第二行先选系数被 $\ell$ 整除的那一端的乘子，另一乘子有唯一单位解。第三行直接矛盾。中国剩余定理给出乘积。

设两个余类独立按 $F(v)/(M\delta)$ 抽取。若没有共同的模数素因子，局部因子之积一致为 $(1+o(1))\mathfrak S(t)$。这是因为 $W_b\mid M$，奇异级数中遗漏的素数只贡献 $O(\sum_{\ell>b}\ell^{-2}+X^{-1})$ 的相对误差（$X=4P$ 时另计 $P\mid t$），第二行替换第一行的对数代价至多
$$
 O\left(\sum_{\ell\mid M,\ \ell>b}1/\ell\right)=o(1).
$$
其中到 $L$ 为止用[素数倒数和](https://mathworld.wolfram.com/MertensTheorem.html)及 $\log b\sim\log L$，超过 $L$ 的素因子至多 $O(L/\log L)$ 个。当前两种目标的奇异级数均有正的常数上下界。

**重复计数可控。** 以下只考虑 $\ell\mid M,\ell>b$。对不同的 $\ell,j$，记单个余类同时被两者整除的概率为 $\rho_{\ell j}$。由 $F\le1$ 得 $\rho_{\ell j}\le1/(\delta\ell j)$。设 $k(v)$ 是这些素数中整除 $v$ 的个数。按均匀余类计算 $2^{k(v)}$ 的均值为 $\prod(1+1/\ell)$，故按 $F$ 抽取时均值至多 $O(1/\delta)$。由 Jensen 得 $\sum_\ell\rho_\ell\ll\log L$。

将 $\rho_\ell\ge(\log L)^{-2}$ 的素数放入集合 $D$，至多 $O((\log L)^3)$ 个。其余素数贡献的平方和为 $O(1/\log L)$，可以忽略。在 $D$ 中，单次抽取同时命中两个不同素数的总交集误差至多
$$
 \sum_{\ell<j,\ \ell,j\in D}\rho_{\ell j}
 \ll\frac{(\log L)^6}{\delta b^2}\ll\frac{(\log L)^9}{L}=o(1).
$$
所以 $\sum_{\ell\in D}\rho_\ell\le1+o(1)$。两次独立抽取都命中同一素数的概率为 $\rho_\ell^2$，命中两组的交集概率为 $\rho_{\ell j}^2\le\rho_{\ell j}$。两项容斥给出至少一个共同模数素因子的概率为
$$
 S+o(1),\qquad S=\sum_\ell\rho_\ell^2\le\rho_*+o(1).
$$
代入第 2 节即得式（1）。因 $\delta\gg1/L$，周期截断和换均匀单位的误差均可吸收。

**给定集中度上限的最优比例。** 固定 $0<\theta\le1$，令 $a=\lfloor1/\theta\rfloor$。若 $\rho_*\le\theta$，式（1）的左端至少为
$$
 1-a\theta^2-(1-a\theta)^2-o(1). \tag{4}
$$
事实上，$D$ 中的总质量至多 $1+o(1)$，超出 1 的部分删去只影响平方和 $o(1)$，不足 1 可用新份额补足。将两个未达上限的正数中较小者的质量移给较大者，直到一项归零或另一项达到上限，平方和只增不减。故极端分配为 $a$ 份 $\theta$ 加剩余一份。例如上限 $3/5$ 时，最多损失 $(3/5)^2+(2/5)^2=13/25$。

**达到式（4）的构造。** 将上述非零份额记为 $u_i$，在 $(b,2b]$ 选同样多个不同素数 $\ell_i$，令 $M=W_b\prod_i\ell_i$。取 $E_i$ 为通过 $b$ 筛选且在所选素数中仅被 $\ell_i$ 整除的余类，密度为
$$
 d_i=\frac{\varphi(W_b)}{W_b\ell_i}\prod_{j\ne i}(1-1/\ell_j).
$$
在 $E_i$ 上令 $F=u_i/(Ld_i)$，其余取零，选 $h(v)=L/\log v$。由 Mertens 估计，$F=O(1/\sqrt{\log L})$，且 $\log M=O(b)$，满足第 1 节的限制。此时 $\delta=1/L$、$\rho_{\ell_i}=u_i$，故极限正好达到式（4）。$\theta=1$ 就是原来的单一倍数类。

这组权还满足[跨行稿第 6 节](shared_labels.md#6-分块均方精度仍允许两题同时零重合)的单侧分块精度。以左侧为例，固定 $r,p$，每个完整周期内，$s\in E_i$ 的位置比例为 $d_i$。在其中再要求 $(q,W)=1$，由中国剩余定理，比例再乘 $Vg$，其中 $V$ 是位置筛允许比例、$g=W/\varphi(W)$。因此逐行对 $L/\log s$ 作偏和，各类左侧计数的主项合计为
$$
 \sum_i\frac{u_i}{Ld_i}\,d_i Vg\,\frac1p\int_{J/r}\frac{L\,dv}{\log v}
 =\frac{Vg}p\int_{J/r}\frac{dv}{\log v},
$$
其中 $J$ 为 $m$ 的区间，误差为 $O(M)$。右侧同理。$M$ 与最短行长之比小于任意固定负对数幂，余下对真实次数的比较沿用跨行稿的平均分布推导。

## 4. 与真实次数和二值标记对齐

只要求左侧次数在全部普通行上的合计与真实合计相差相对 $o(1)$。记 $V$ 为位置筛的允许比例，$g=W/\varphi(W)$。在式（2）中取 $G(q)=\mathbf1_{(q,W)=1}$，右端乘子的抽取权取 $1/p$。均匀单位平均给出 $\delta Vg$。因为对固定通过筛选的 $s$，$rs\bmod W$ 均匀分布在单位群，$\epsilon rs+t$ 仍为单位的概率恰为 $Vg$。从而
$$
 \sum_{r,p} A_{rp}(x)=(1+o(1)) H c_h c_1\,\delta Vg.
$$
[乘积直线稿式（3）](../../core/product_lines.md)对真实素数给出同一结果，唯独 $\delta c_h$ 换成 $\log(2\alpha/(1-\alpha))/L$。具体地，按块用 Cauchy 后误差为每块 $O_D(XL^{-D/2})$，可支付 $O(L^2)$ 块，主项按第 2 节偏和。相同计算表明[跨行稿式（1）](shared_labels.md#6-分块均方精度仍允许两题同时零重合)已足以对齐这个总量。这里沿用前稿的平均分布输入。

取 $\alpha=1/2$，式（1）成为
$$
 \frac{L^2T_x}{H\mathfrak S(t)}
 =(\log 2)^2\left(1-\sum_\ell\rho_\ell^2\right)+o(1).
$$
式（4）的权和原反例都采用这个归一化。

**独立抽样。** 若 $F$ 是二值且 $h=1$，式（1）直接适用于确定的标记。一般情形也可以每个整数独立按 $x_v$ 抽一次，两题共用。保留位置的 $s=q$ 会迫使 $s\mid t$，但 $Y<s<X^{2/3}$ 且 $(s,6)=1$，不可能。因此抽样后重合数的期望为 $T_x$。固定 $s$ 和 $r$ 后，$n\le X$ 至多有两个大于 $z$ 的不同素因子 $p$，反向同理。改变一个标记至多影响 $4Y$ 个位置。只有 $O(X^{2/3})$ 个可能标记，按共享端点的项计协方差，重合数及单侧总数的方差均为 $O(X^{2/3}Y^2)=O(X^{5/3})$。故两题同时以趋于 1 的概率只有 $o(X/L^2)$ 的抽样误差。此结论针对独立抽样，不能排除刻意选择的罕见赋值。

## 5. 换回真实素数时还差哪一项

取 $\alpha=1/2$，记 $g_b=W_b/\varphi(W_b)$，定义
$$
 P_v=\mathbf1_{v\ {\rm prime}},\qquad
 x_v=\frac{g_b}{\log v}\mathbf1_{(v,W_b)=1},\qquad d_v=P_v-x_v .
$$
此时 $M=W_b$，$F$ 在单位上等于 $g_b/L$，$\delta=1/L$，式（1）的集中度平方和为空。把 $\sum f_s g_q$ 乘以 $L^2/(H\mathfrak S(t))$ 记作 $\mathcal T(f,g)$，求和范围与第 1 节相同。则
$$
 \mathcal T(P,P)=(\log 2)^2+\mathcal T(d,d)+o(1). \tag{5}
$$
这里 $d_v$ 仅由整数 $v$ 决定，在两题和各行共用，不依赖行内的真实次数。

为核对混合项，把[乘积直线稿第 3 节](../../core/product_lines.md)中的 $W$ 换成 $W_b$，允许比例记作 $V_b$。因 $\log W_b=O(b)=o(L/\log L)$，仍有 $W_b=(X/r)^{o(1)}$，且 $W_b L^2(X^{-1/3}+Y^2/X)$ 小于任意固定负对数幂。故主特征和大筛的两项估计仍成立。写 $L_p=\log(X/p)$，$L_r$ 同理。固定一行，$P_s x_q$ 的和就是将新筛下左侧真实次数乘以 $g_b/L_p$，相对误差 $O(1/L)$。由该稿式（3）按块用 Cauchy，所有行合计得到
$$
 \sum P_s x_q
 = H V_b g_b^2 \sum_{r,p}\frac{1}{rp L_rL_p}+o(X/L^2).
$$
交换两端同理。因 $V_b g_b^2\sim\mathfrak S(t)$，两个混合项归一化后都与 $\mathcal T(x,x)$ 相差 $o(1)$，展开即得式（5）。

所以要在这些普通行得到正比例的真实半素数配对，只需对相应目标证明 $\liminf\mathcal T(d,d)>-(\log 2)^2$。第 3 节的下界只控制周期权，不能代入这个带正负号的真实偏差。[后续推导](residual_pairs.md)提高筛点，算出偏差相关的变化，并控制剩余偏差与短周期函数的相关。即使得到半素数配对的正下界，还要与[同窗口扣减量](../../core/composite_pairs.md)独立比较。

## 6. 有限复算及边界

[脚本](../../../checks/check_product_lines.py)在 $M=420$ 上用偏向模 4 特定余类的权，分别核对两题的局部因子表、单侧位置筛和非均匀乘子下的式（3）。局部因子用分数比较，24 个频率分组使用浮点容差 $10^{-12}$。另取第 3 节的两个互斥集合，分别对应 5、7，筛掉 2、3。在 5 上的质量份额取 $u=1,3/5,1/2$，其余给 7。直接求得 $\mathbb E_U K/\delta^2$ 均等于 $2u(1-u)\,\sigma_6(5/4)(7/6)$，其中 $\sigma_6$ 是 2、3 的局部因子之积。这里保留了小模数的修正因子。

另在真实普通行取 $W=6,\ Y=3X^{1/3}/2$，只看 5 和 7 的倍数。单独选其中任一类时两题都零重合。选两类的并集后，下表分别计 $5\mid s,7\mid q$ 与 $7\mid s,5\mid q$ 的有序位置。两类不重叠，因为 $5,7\nmid t$。在每行的完整周期里，每种方向占保留位置的 $1/35$。

| $X$ | 目标 | 保留位置 | 5 到 7 | 7 到 5 |
|---|---|---:|---:|---:|
| $2^{24}$ | 差 2 | 6549 | 172 | 188 |
| | 指定和 | 13114 | 362 | 362 |
| $2^{27}$ | 差 2 | 39041 | 1146 | 1131 |
| | 指定和 | 78088 | 2239 | 2239 |
| $2^{30}$ | 差 2 | 272403 | 7823 | 7765 |
| | 指定和 | 544842 | 15620 | 15620 |

这个小模数实验检查交叉位置及截断，未按真实单侧总量配权，也不验证式（5）中的偏差下界。
