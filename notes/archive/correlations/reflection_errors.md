# 反演中的正负抵消与差 2 的例外

2026 年 12 月 13 日 · [研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [反演公式及上筛细节](reflection_transfer.md) · [有限核验](../../../checks/check_reflection_transfer.py)

**要检验的问题。** 从窗口哥德巴赫表示数恢复孪生计数时，正负权重都很大。若利用各个表示数之间的联系，能否证明这些权重下出现抵消？

**结论。** 可以证明三项。小模数模型的正、负贡献各自比预期主项大，合并后给出 $12C_2M/\log^2 M$ 的渐近值。两项只含单端波动的贡献小于任意固定的对数精度。剩下一项含两端波动，对几乎所有选定的邻近差可以处理，对差 2 仍无所需下界。第 5 节构造了能保留这些近似、却完全避开差 2 的非负权。本文为内部推导，未核定新颖性，未经独立评审。

## 1. 固定反演权重，平移表示数

沿用[前稿 §1](reflection_transfer.md#1-一类和给出相位另一类和给出待恢复的数据)。令 $I=\{M+1,\ldots,2M\}$，$a_i,b_i$ 是 $6i-1,6i+1$ 的素数指示，在 $I$ 外取零。记 $L=\log M$，$w=\log L$，$D=2M-1$，$\mathcal S=\{2M+2,\ldots,4M\}$。用 $e(t)=\exp(2\pi it)$，$\widehat x_j=\sum_i x_i e(ij/D)$。对 $P=a*a$，令 $u_j=\overline{\widehat P_j}/|\widehat P_j|$，分母为零时取 1，$K_s=D^{-1}\sum_{j=0}^{D-1}u_je(sj/D)$。

用 $[s+h]$ 表示模 $D$ 落回 $\mathcal S$ 的唯一代表。对支撑在 $I$ 的实序列，定义
$$
F_h(x,y)=\sum_{s\in\mathcal S}K_s(x*y)_{[s+h]}
=\frac1D\sum_{j=0}^{D-1}u_j e(-hj/D)\widehat x_j\widehat y_j,
\qquad
C_h(x,y)=\sum_i x_i y_{i+h}.
$$
因 $u_j\widehat a_j=\overline{\widehat a_j}$，且 $I-I$ 恰有每个模 $D$ 的代表各一个，故
$$
F_h(a,y)=C_h(a,y)\qquad (|h|\le M-1). \tag{1}
$$
因此平移同一列 $Q=a*b$ 的读数就可得到 $T_h=C_h(a,b)$，素数差为 $6h+2$。特别是 $T_0$ 数孪生对。下文所有关于 $h$ 的一致估计都在这个取值范围。

## 2. 两个混合项的独立估计

令 $W=\prod_{5\le p\le w}p$，乘积均遍历素数。由素数定理 $W\le L^2$ 对充分大的 $M$ 成立。在 $I$ 上取
$$
a_i^0=\frac{3W}{\varphi(W)}
\frac{\mathbf1_{(6i-1,W)=1}}{\log(6i-1)},\qquad
b_i^0=\frac{3W}{\varphi(W)}
\frac{\mathbf1_{(6i+1,W)=1}}{\log(6i+1)}.
$$
记 $\Delta x=x-x^0$，$x=a,b$，窗口外均补零。把 $Q$ 展开为四项
$$
Q=a^0*b^0+\Delta a*b^0+a^0*\Delta b+\Delta a*\Delta b.
$$

**混合项界。** 对任意固定 $N>0$ 和 $x,y\in\{a,b\}$，
$$
\frac1D\sum_j |\widehat{x^0}_j\widehat{\Delta y}_j|
\ll_N ML^{-N}. \tag{2}
$$
所以无论取 $F_h$ 或 $C_h$，两个混合项的绝对值均为 $O_N(ML^{-N})$。这一步不需要知道 $T_0$，也不需要利用 $u_j$ 的相位。

**证明。** 用 [Siegel–Walfisz 定理（Tao 讲义，习题 64）](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) 于模 $6W$，扣去高次素数幂并分部求和去掉对数权。对每个 $r\bmod W$ 和任意前缀 $I_t=I\cap(-\infty,t]$，有
$$
\sum_{\substack{i\in I_t\\i\equiv r\bmod W}}\Delta y_i
\ll_B ML^{-B}\qquad (B>0\text{ 固定}). \tag{3}
$$
若 $6r\pm1$ 与 $W$ 不互素，两个计数均为零。其余类上的素数主项为相应对数积分差除以 $\varphi(6W)$。离散化步长为 $6W$，故系数为 $6W/\varphi(6W)=3W/\varphi(W)$，端点误差 $O(W)$ 足够。这也是保留逐点对数分母的理由。

固定大常数 $U$，取各 $r/W$ 周围半径 $L^U/M$ 的圆周弧。在这些弧上，按余类分开，由（3）和分部求和得到
$$
|\widehat{\Delta y}_j|\ll_B W(1+L^U)ML^{-B}.
$$
另一方面，$x^0$ 的周期系数展开成 $W$ 个 Fourier 项，每个系数的绝对值至多为周期均值 3。逐项用几何级数和单调分部求和，以 $\|\cdot\|$ 记到最近整数的距离，有
$$
|\widehat{x^0}_j|\ll L^{-1}\sum_{r\bmod W}
 \min(M,\|j/D-r/W\|^{-1}).
$$
每个峰在网格上的归一化一范数为 $O(\log M)$（未计 $L^{-1}$）。去掉半径 $L^U/M$ 后，其归一化平方和为 $O(M/L^U)$，由按网格距离求和 $\sum_{k\gg L^U}D/k^2$ 即得。故全域上 $D^{-1}\sum|\widehat{x^0}_j|\ll W$，弧外的归一化二范数至多 $O(W\sqrt{M/L^U})$。由 Mertens 乘积 $W/\varphi(W)\ll\log w$，故 $\Delta y$ 有界，Parseval 给出相应二范数 $O(\sqrt M)$。弧外用 Cauchy 不等式，先取 $U>2N+6$，弧内再取 $B>N+U+6$，即得（2）。

由（1）先将 $F_h(a,b^0)$ 换为 $C_h(a,b^0)$，再在两边去掉混合项。同理处理 $F_h(a,\Delta b)$。于是
$$
\begin{aligned}
 F_h(a^0,b^0)&=C_h(a^0,b^0)+O_N(ML^{-N}),\\
 F_h(\Delta a,\Delta b)&=C_h(\Delta a,\Delta b)+O_N(ML^{-N}),\\
 T_h&=C_h(a^0,b^0)+C_h(\Delta a,\Delta b)+O_N(ML^{-N}).
\end{aligned} \tag{4}
$$
最后一行也可直接展开 $C_h$。前两行说明正负权反演分别如何作用于这两个部分。

## 3. 小模数项内确实有大幅抵消

取 $C_2=\prod_{p>2}(1-1/(p-1)^2)$。在 $h=0$ 时，中国剩余定理给出
$$
C_0(a^0,b^0)=9\prod_{5\le p\le w}\left(1-\frac1{(p-1)^2}\right)
 \sum_{i\in I}\frac1{\log(6i-1)\log(6i+1)}
 +O_N(ML^{-N})
=(12C_2+o(1))M/L^2. \tag{5}
$$
两个禁用余类各为 $\pm1/6$。每个素数的因子是 $p(p-2)/(p-1)^2$。无限乘积补上 $p=3$ 时多出 $3/4$，故常数为 $9/(3/4)$ 乘 $C_2$。**任意对数精度只用于有限乘积与离散对数和**，换成极限常数时只主张相对 $o(1)$。

具体看 $Q_{00}=a^0*b^0$。固定 $s$ 时两个禁用余类为 $1/6$ 和 $s+1/6$，每个 $p$ 的因子变成 $p(p-\nu_p)/(p-1)^2$，其中 $p\mid s$ 时 $\nu_p=1$，其余为 2。这些因子的乘积有一致正下界。上述两次周期平均中，周期部分扣去均值后的任意前缀和至多 $O(W(W/\varphi(W))^2)$，对数分母的倒数乘积总变差为 $O(L^{-2})$，故不完整周期误差可吸收。对距 $\mathcal S$ 两端至少 $M/8-O(1)$ 的 $s$，卷积长度 $\gg M$，所以 $Q_{00,s}\gg M/L^2$。

记 $K_s^\pm=\max(\pm K_s,0)$。有
$$
 \sum_s K_s^+ Q_{00,s}\gg \frac{M}{Lw},\qquad
 \sum_s K_s^- Q_{00,s}\gg \frac{M}{Lw},\qquad
 \sum_s K_s Q_{00,s}=(12C_2+o(1))\frac M{L^2}. \tag{6}
$$

**证明前两个下界。** 取 $I_0$ 为 $I$ 中间一半。由（1），
$$
 \sum_s K_s\, ((a\mathbf1_{I_0})*a)_s
 =\sum_{I_0}a_i\asymp M/L.
$$
卷积仅支撑在距两端至少 $M/4-O(1)$ 的区间内，且由[前稿 §3 的上筛](reflection_transfer.md#3-真素数子集中的删点检验)至多为 $O(Mw/L^2)$，故此区间的正权总和 $\gg L/w$。为把负权也限制在中央，取 $I_1$ 为 $I$ 中间的 $7/8$，令 $V=(\mathbf1_{I_1}*\mathbf1_{I_1})/M$。它支撑在距两端至少 $M/8-O(1)$ 的区间，$0\le V_s\le1$，且在刚才的正权区间有一致正下界。另一方面
$$
 \left|\sum_s K_s V_s\right|
 \le\frac1{MD}\sum_j|\widehat{\mathbf1_{I_1}}_j|^2
 =\frac{|I_1|}{M}\le1.
$$
于是 $\sum_s K_s^- V_s\gg L/w$。在 $V$ 的支撑上使用 $Q_{00,s}$ 的下界即证。最后一个渐近式由（4）（5）给出。

**剩余精度。** 令 $\rho=C_0(\Delta a,\Delta b)/(\|\Delta a\|_2\|\Delta b\|_2)$。由素数定理和 $\|x^0\|_2^2\ll M\log w/L^2$，分母为 $(3+o(1))M/L$。又 $0\le T_0\ll M/L^2$，故
$$
 \rho=O(1/L),\qquad L\rho=\frac{L^2T_0}{3M}-4C_2+o(1). \tag{7}
$$
即使没有一对孪生，$\rho$ 也趋于零。若能沿无界的 $M$ 独立得到 $L\rho\ge-4C_2+\epsilon$，其中 $\epsilon>0$ 固定，就有正比例余量。式（7）只是精度换算，未提供这个余量。

## 4. 同一套权重能处理多少个邻近的差

令 $H=\lfloor\sqrt M\rfloor$，考察
$$
 \mathcal H=\{h:1\le h\le H,\ W\mid h\}.
$$
选这些 $h$ 是因为差 $6h+2$ 与差 2 在模 $6W$ 下完全相同。对其中除 $o(|\mathcal H|)$ 个以外的全部 $h$，
$$
 T_h=(12C_2+o(1))M/L^2,\qquad
 F_h(\Delta a,\Delta b)=o(M/L^2). \tag{8}
$$

**依据。** 使用 [Matomäki、Radziwiłł、Tao 定理 1.3(i)](https://arxiv.org/pdf/1707.01315#page=8)，取其 $X=6M$、中心为 0、半径 $6H+2$、$\epsilon=1/10$、$A=8$。半径处在 $X^{8/33+\epsilon}$ 与 $X^{1-\epsilon}$ 之间。除 $O(H/L^8)$ 个差以外，$\sum_{6M<n\le12M}\Lambda(n)\Lambda(n+d)$ 等于 $6M\mathfrak S(d)+O(M/L^8)$。因 $W\le L^2$，即便全部例外落在选出的差里，比例仍趋零。

取 $d=6h+2$。真素数对按模 6 必有 $n=6i-1$，$n+d=6(i+h)+1$。去掉高次素数幂和窗口右端越界项的总误差为 $O((\sqrt M+H)L^3)$。素数对的权重一致为 $L^2(1+O(1/L))$。对这些偶差，
$$
 \mathfrak S(d)=2C_2\prod_{p>3,\ p\mid3h+1}\frac{p-1}{p-2}.
$$
令 $K_0=\lfloor H/W\rfloor$，写 $h=Wk$。乘积中只有 $p>w$。因 $3Wk+1\equiv0\bmod p$ 至多给一个余类，
$$
 \sum_{k\le K_0}\ \sum_{\substack{p>w\\p\mid3Wk+1}}\frac1p
 \le\sum_{w<p\le3H+1}\left(\frac{K_0}{p^2}+\frac1p\right)
 \ll K_0/w+\log\log M=o(K_0).
$$
乘积的对数至多为内和的常数倍。由 Markov 不等式，除 $o(K_0)$ 个 $k$ 外，乘积为 $1+o(1)$。这就得到（8）的第一式。由于 $W\mid h$，$C_h(a^0,b^0)$ 的禁用余类与（5）相同，区间长度为 $M-h\sim M$，于是由（4）得到第二式。

此处用了已有的**平均素数差定理**。没有从哥德巴赫猜想本身推出（8），也没有理由将零移位包括在良好目标中。

## 5. 同时保持分段总量和全部非零移位的主项精度

保留 $a$，只在 $b$ 的真素数支撑上改变权重。以下构造对每个充分大的 $M$ 分别进行，允许幸存的素数权重大于 1。

把 $I$ 尽量等分为 $J=\lfloor\exp(w^2)\rfloor$ 个连续段，再按 $i\bmod W$ 细分。每段长度 $Y\asymp M/J=M^{1-o(1)}$。对每一格 $E$ 记 $B_E=\sum_E b_i$，$D_E=\sum_E a_i b_i$。取
$$
 b_i^*=\begin{cases}
 b_i(1-a_i)\dfrac{B_E}{B_E-D_E},& i\in E,\ B_E>0,\\
 0,&i\in E,\ B_E=0 .
 \end{cases} \tag{9}
$$
于是 $\sum_E b_i^*=B_E$，$T_0^*=C_0(a,b^*)=0$。

**分母与误差。** 在 $b$ 允许的每一格，由第 2 节的 Siegel–Walfisz 定理，使用误差 $O(M\exp(-c\sqrt L))$ 的形式，有 $B_E\sim3Y/(\varphi(W)L)$，因为 $w^2+\log W+\log L=o(\sqrt L)$。若 $a$ 也允许，写 $i=r+Wt$，对长度约 $Y/W$ 的 $t$ 区间作[二式 Selberg 上筛](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)。除去 $2,3$ 和整除 $W$ 的素数，两个根始终不同。按[前稿 §3](reflection_transfer.md#3-真素数子集中的删点检验)以 $Y/W$ 为尺度选筛点，去掉 $p\mid W$ 的因子损失至多常数倍的 $(W/\varphi(W))^2$。故
$$
 D_E\ll\frac{Y}{WL^2}\left(\frac W{\varphi(W)}\right)^2,\qquad
 D_E/B_E\ll\frac{\log w}{L}=o(1).
$$
若 $a$ 禁用，$D_E=0$。因此补权系数一致为 $1+O(\log w/L)$。对每个模 $W$ 余类，任意前缀最多留下一个未完成段，差异至多 $O(Y)=O_B(ML^{-B})$，对每个固定 $B$ 都成立。于是 $b^*-b^0$ 同样满足（3），（2）（4）仍成立。特别地，
$$
 F_0(\Delta a,b^*-b^0)=-(12C_2+o(1))M/L^2.
$$
所以这个对照在混合项上达到任意固定的对数精度，同时能将小模数主项全部抵消。

**所有和与所有非零移位。** 令 $Q^*=a*b^*$，$T_h^*=C_h(a,b^*)$。有一致界
$$
 \max_s |Q_s^*-Q_s|
 +\max_s |(b^* \ast b^*)_s-(b*b)_s|
 +\max_{1\le |h|\le M-1}|T_h^*-T_h|
 \ll Mw^2/L^3=o(M/L^2). \tag{10}
$$
这里第二项表示两份 $b^*$ 的卷积。前两项的纯删点变化已由前稿式（5）控制。补权至多再带来原二式计数的 $O(\log w/L)$ 倍，统一上界为 $O(Mw/L^2)$。非零移位的补权同理，二式的例外素数只需考虑 $p\mid 3h+1$。

非零移位删点时要同时有三个素数
$$
 6i-1,\qquad 6(i+h)-1,\qquad 6(i+h)+1 .
$$
对 $p>3$，后两根永不重合。第一根只可能在 $p\mid h(3h+1)$ 时与其中一根重合。若 $h\ne0$，这个整数非零，绝对值 $O(M^2)$，故前稿同一三式上筛给出 $O(Mw/L^3)$。这就证明（10）。**在 $h=0$ 时，前两式完全相同**，只剩两个不同素数条件，三式上筛的额外对数节省随之消失。

因此（8）的两个渐近结论对补权数据仍然成立。式（10）给的是以 $M/L^2$ 为单位的绝对误差，不保证对短重叠或零计数目标有小相对误差，也没有保留平均定理原文的任意对数精度。构造保留真素数支撑的子集，改变了单位权，不能据此断言全体素数在差 2 上会例外。

## 6. 有限复算与下一步

运行 `python checks/check_reflection_transfer.py`。有限样本固定 $W=5$、分四段，单元总量用有理数核对。程序对每个 $|h|\le M-1$ 核验循环移位的还原式及混合项与其余两项之间的精确关系。下表列出 $h=0$ 的带符号贡献，使用浮点容差。

| 行数 | 第二端 | 小模数项 | 两个混合项之和 | 双端波动项 | 合计 |
|---:|---|---:|---:|---:|---:|
| 256 | 原始 | 35.64191 | −1.79827 | −1.84364 | 32 |
| 256 | 补权 | 35.64191 | −3.52964 | −32.11227 | 0 |
| 512 | 原始 | 61.12115 | 0.35766 | 1.52119 | 63 |
| 512 | 补权 | 61.12115 | −1.75648 | −59.36467 | 0 |
| 1024 | 原始 | 101.44600 | −1.25795 | −4.18805 | 96 |
| 1024 | 补权 | 101.44600 | −3.41182 | −98.03418 | 0 |

最后一组的小模数项由 $1116.13920-1014.69320$ 得到。小样本用于检查符号、索引及补权，不验证渐近结论。

**补权至少要改变多少平方和？** 对任意非负权 $y$，若只用 $b$ 的真素数、避开 $a$ 并保持各格总量，则每格至多有 $B_E-D_E$ 个可用位置。Cauchy 不等式给出
$$
 \sum_i(y_i^2-y_i)
 \ge\sum_{E:B_E>0}\left(\frac{B_E^2}{B_E-D_E}-B_E\right)
 =\sum_{E:B_E>0}\frac{B_ED_E}{B_E-D_E}
 \ge T_0 .
$$
式（9）恰好达到第一个下界。原始单位权的左边为零。若事先知道某格 $D_E>0$，当然可以区分两者，但这已经找到了孪生对。纯删点仍是单位权，又会改变分段总量。

因此下一步应检验能否从**单位权与算术支撑**独立约束双端波动，例如在展开一个平方和时，先保留精确的对角项，再判断剩余项能否用不含 $D_E$ 的量控制。只靠上面的平方和下界仍允许所有 $D_E=0$。
