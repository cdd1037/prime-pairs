# 跨行求和增加了多少整除重数

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [结式与逐行多项式](pair_resultant.md)　2026 年 12 月 13 日

**结论。** 下述行列式在求和后确实多出整除因子。但相对原结式，每个排列也要删掉一些因子。两者对数除以 $m^2$ 后都是 $\log\log X+O(1)$，相差 $o(1)$。更直接的限制是行列式绝对值完全不依赖目标。暂停这一构造。第 2 节的大模数估计可独立使用，推导待复核。

沿用[结式稿第 1、2 节](pair_resultant.md#1-一个整数同时记录所有模数)。令 $H=X/3$，$L=\log X$，$P=\{x_1,\ldots,x_m\}$ 为 $I=(H,2H)$ 内的素数，$y_j=f(x_j)=\sigma x_j+t$。差 2 取 $(\sigma,t)=(1,2)$，指定偶数和取 $(-1,X)$。记 $T=|P\cap f(P)|$，$R_*=\prod_{x_i\ne y_j}|x_i-y_j|$。

## 1. 按素数逐个计算增益与损失

取整数矩阵和排列项的最大公因数
$$
 M_{ij}=\prod_{h\ne j}(x_i-y_h),\qquad
 g=\gcd_{\pi\in S_m}\left|\prod_i M_{i,\pi(i)}\right|.
$$
令 $\Delta(x)=\prod_{i<j}(x_j-x_i)$。把各列的多项式按 $1,z,\ldots,z^{m-1}$ 展开，求值矩阵等于范德蒙德矩阵乘系数矩阵。在 $y_i$ 处求值时得到对角阵，行列式绝对值为 $|\Delta(y)|^2$，故系数矩阵行列式绝对值为 $|\Delta(y)|$。回到 $x_i$ 处得到
$$
 D_*:=|\det M|=|\Delta(x)\Delta(y)|=|\Delta(x)|^2>0.
$$
这也处理了 $T>0$ 时直接用倒数会遇到的零分母。

记 $A_b,B_b$ 为两列节点模 $d$ 落在类 $b$ 内的个数，省去下标 $d$。分别统计同余对、能同时匹配的同余对和每类剩余节点中的无序对
$$
 C_d=\sum_b A_b B_b,\quad U_d=\sum_b\min(A_b,B_b),\quad
 G_d=\sum_b\binom{|A_b-B_b|}{2}.
$$
对每枚素数 $\ell$ 有精确等式
$$
 v_\ell(g)=\sum_{j\ge1}(C_{\ell^j}-U_{\ell^j}),\qquad
 v_\ell(D_*/g)=\sum_{j\ge1}G_{\ell^j}. \tag{1}
$$

每个非零项恰好删去一个完美匹配，其中必须含全部相等节点对。在模 $d=\ell^j$ 这一层，删去的同余对至多 $U_d$ 个。固定 $\ell$，先配相等节点，再从不超过 $H+2$ 的最高幂逐层往下，在每个类中将剩余两侧尽可能配满，最后任意配完。较细的匹配都在较粗的类内，故每层同时达到 $U_d$。更高幂只有相等节点。不同素数可用不同排列取最小赋值，得到第一式。两列范德蒙德在这一层合计贡献
$$
 \sum_b\left(\binom{A_b}2+\binom{B_b}2\right)=C_d-U_d+G_d,
$$
相减得第二式。

因此，交错求和相对各项公因数增加的对数为 $\sum_d\Lambda(d)G_d$，而从原乘积到公因数损失的对数为
$$
 \log(R_*/g)=\sum_{d\le H+2}\Lambda(d)(U_d-T). \tag{2}
$$
由[结式稿式（2）](pair_resultant.md#2-大小上界与小模数贡献)及其对 $f(r)=r$ 的同一证明，
$$
 \frac{\log(D_*/g)-\log(R_*/g)}{m^2}
 =\frac{\log D_*-\log R_*}{m^2}=o(1). \tag{3}
$$
只看小模数会误判。以 $D=H/L^3$ 为界，内部同余贡献等于恒等映射的 $C_d$ 减 $m$。因 $0\le U_d\le m$ 且 $m\psi(D)=o(m^2)$，由结式稿式（3）分别取恒等映射和原目标得
$$
 \frac1{m^2}\sum_{d\le D}\Lambda(d)G_d
 =K(0)-K(t)+o(1)=\sum_{\ell\nmid t}\frac{\ell\log\ell}{(\ell-1)^3}+o(1).
$$
这里每枚素数都整除 0。固定差时这给出正常数，但式（3）已计入所有模数的损失。

**有限复算。** 遍历 $24\le X\le120$ 的偶数，限 $m\le8$，两种目标共 84 组。枚举所有排列直接计算有符号和及最大公因数，逐组核对式（1）、（2）的整数形式。72 组有 $D_*/g>1$。另取 $X=90$ 的子集 $\{31,37,41\}$，两题均有 $T=0$，所得 $(g,D_*/g,R_*/g)$ 分别为 $(768,75,384)$ 和 $(2304,25,35126784)$，两者 $D_*$ 同为 57600。子集只检验代数。

## 2. 大素数模数上的非零差

取 $m\le Q\le H$，$u=H/Q$。若 $u\to\infty$，则对两种目标一致有
$$
 \frac1{m^2}\sum_{Q<\ell\le H+2}(\log\ell)(C_\ell-T)
 =\log u+\gamma-\frac32-K(t)+o(1). \tag{4}
$$
关键是 $\ell$ 也在求和。非零差可写成 $\pm k\ell$，其中 $1\le k\le(H+2)/Q\ll L$，从而可以用三个素数的圆法。相等节点对应 $k=0$，以下估计不含这一项。

### 每个倍数的贡献

令 $e(z)=e^{2\pi i z}$，$c_q(a)=\sum_{b\bmod q,\ (b,q)=1}e(ab/q)$。先给出也适用于有界 $u$ 的公式，式（4）左端为
$$
 \sum_{1\le k\le u}\frac{(1-k/u)^2}{k}\mathfrak S_k(t)+o(1),\qquad
 \mathfrak S_k(t)=\sum_{q\ge1}\frac{\mu(q)^2 c_q(t)c_q(k)}{\varphi(q)^3}. \tag{5}
$$

给三个素数都加对数权，写 $S_J(\alpha)=\sum_{p\in J}(\log p)e(p\alpha)$，只对素数求和。对每个 $k$ 和符号，在单位圆上积分
$$
 S_I(\alpha)S_I(-\sigma\alpha)S_{(Q,H+2]}(\mp k\alpha)e(-t\alpha).
$$

* 令 $B=L^A$，$A$ 充分大且固定。主弧为既约分数 $b/q$ 周围 $|\beta|=|\alpha-b/q|\le B/X$，$q\le B$。其余处由[次弧估计，命题 18](https://terrytao.wordpress.com/2015/03/30/254a-notes-8-the-hardy-littlewood-circle-method-and-vinogradovs-theorem/)得第一因子 $\ll X/L^{12}$，去掉高次素数幂至多花 $O(\sqrt X L^2)$。另两因子用柯西与 Parseval，非零整数乘频不改变平方积分，每个平方积分为 $O(XL)$。次弧总误差对每个 $k$ 为 $O(X^2/L^{11})$。
* 主弧上对 $j=1,-\sigma,\mp k$，由 [Siegel–Walfisz 定理](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)和分部求和，
  $$
  S_J(j\alpha)=\frac{c_q(j)}{\varphi(q)}\int_J e(j\beta v)\,dv+O_A(X/L^{5A+20}).
  $$
  模数、类数和 $1+X|j\beta|$ 都至多为 $L$ 的固定次幂，可在使用定理时预留精度。对 $b$ 求和，两个单位系数给出 $\mu(q)^2$，另两项给出 $c_q(k)c_q(t)$。由 $|c_q(t)|\le\varphi(q)$、$|c_q(k)|\le(q,k)\le k$ 和 $\varphi(q)^{-2}\ll q^{-3/2}$，级数在 $q>B$ 的绝对尾和为 $O(k/\sqrt B)$。三个积分的乘积至多为 $O(\min(X,|\beta|^{-1})^3)$，延伸到实轴的积分尾部为 $O(X^2/B^2)$。取 $A$ 足够大，各项误差合计每个 $k$ 为 $O(X^2/L^8)$。
* 实积分按两种符号相加，由傅里叶反演等于 $I^2$ 内 $|x-\sigma y-t|>kQ$ 的面积除以 $k$，上限 $k(H+2)$ 自动满足。反射保持窗口，平移 2 至多改变 $O(H)$ 的面积，故结果为 $(H-kQ)_+^2/k+O(H/k)$。这也处理了 $u<k\le(H+2)/Q$ 的端点。

由上述绝对收敛界，$\mathfrak S_k(t)\ll k$，故面积误差求和后可忽略。下面证明式（5）的和为 $O(1+\log u)$。因 $\log p,\log r=L+O(1)$ 且 $m=(H/L)(1+O(1/L))$，由计数非负，撤去前两个对数权并归一化只带来 $O((1+\log u)/L)=o(1)$ 的误差。

### 对倍数求和

令 $h(v)=\sum_{1\le j\le v}(1-j/v)^2/j$。当 $v<1$ 时为零，$v\ge1$ 时展开得 $h(v)=\log v+\gamma-3/2+O(1/v)$。用 $c_q(k)=\sum_{d\mid(q,k)}d\mu(q/d)$ 得
$$
 \sum_{k\le u}c_q(k)\frac{(1-k/u)^2}{k}=\sum_{d\mid q}\mu(q/d)h(u/d).
$$
$q=1$ 给出 $h(u)$。对 $q>1$，将右侧每个 $h(u/d)$ 减去 $h(u)$ 不改变和。差值为 $O(\log(2d))$，故右端为 $O(\tau(q)\log(2q))$，其中 $\tau$ 是约数个数。乘上剩余系数后可用可求和的 $\tau(q)\log(2q)/\varphi(q)^2$ 控制，与 $t$ 无关。这给出所需总界。当 $u\to\infty$，逐个 $q>1$ 的内和趋于 $-\sum_{d\mid q}\mu(q/d)\log d=-\Lambda(q)$。因 $\mu(q)^2$ 排除高次幂，修正为 $-\sum_\ell c_\ell(t)\log\ell/(\ell-1)^3=-K(t)$，得式（4）。

**有限复算。** 对 $1\le q\le120$ 及 $u=1,1.5,2,3.75,7,18.25,50,100.5$，从单位根求和取最近整数计算 $c_q(k)$，再用有理数运算核对上式两边，960 组均相等。这只检查有限求和变换。

### 可以把截点推到哪里

高次素数幂 $d>Q$ 由[结式稿第 2 节](pair_resultant.md#2-大小上界与小模数贡献)的估计可忽略。从 $\log R_*$ 中扣除式（4）并补回相等节点，得
$$
 \frac1{m^2}\sum_{d\le Q}\Lambda(d)C_d
 =\log Q-\gamma+K(t)+\frac{T\psi(Q)}{m^2}+o(1). \tag{6}
$$
由[系数稿的上筛](exceptional_coefficients.md)取 $a=1$，有 $T\ll X\log L/L^2$，差 2 时可去掉 $\log L$。故取 $Q=H/(\log L)^2$ 时，式（6）的配对项为 $O(1/\log L)$。此时距离 $\log R_*/m^2$ 的基准差额由原截点 $H/L^3$ 的 $3\log L+O(1)$ 缩为 $2\log\log L+O(1)$。差 2 还可取任意趋于无穷且不超过 $H/m$ 的 $u$。

**这只移动了截点。** 当 $Q$ 与 $H$ 同阶，式（5）仍能估计非零差，但 $T\psi(Q)/m^2$ 在预期配对规模 $T\asymp H/L^2$ 下已有常数量级。不能把它并入趋零的误差，也没有从中得到 $T$ 的正下界。

## 3. 增益与损失的共同主项

式（2）中 $d\le m$ 的贡献至多 $m\psi(m)=O(m^2)$，较大的高次素数幂可忽略。式（4）取 $Q=m$ 给出 $m^2(\log L+O(1))$。要将其中的 $C_\ell$ 换成 $U_\ell$，只需证
$$
 \sum_{m<\ell\le H+2}(\log\ell)(C_\ell-U_\ell)\ll m^2. \tag{7}
$$

在一个剩余类中，若 $A_bB_b-\min(A_b,B_b)>0$，两侧合计至少有三个节点，且相等对至多 $\min(A_b,B_b)$ 个。故可用带第三个节点的非相等跨列对数作上界。节点按列区分，允许第三个节点与另一列节点数值相等。

在 $V<\ell\le2V$，$m\le V\le H+2$，令 $R=\lceil(H+2)/V\rceil\ll L$。把三个节点写成 $x,x+a\ell,x+b\ell$，其中 $0<|a|\le R$，$|b|\le R$，前两者分别来自第一、二列。于是矩形 $I\times(V,2V]$ 内以下四个线性式都要取素数值
$$
 \ell,\quad x,\quad f^{-1}(x+a\ell),\quad
 \text{以及 }x+b\ell\ \text{或}\ f^{-1}(x+b\ell).
$$
最后一项若 $b=0$ 只能取第二列，若 $b=a$ 只能取第一列。只统计各原像确在窗口内的解，因而这些素数都大于 $X^{1/100}$。

令 $w(n)=\prod_{h\mid n,\ h\ {\rm prime}}(1+C/h)$，$C$ 为足够大的绝对常数。固定 $a,b$ 及第三个节点的来源，解数至多
$$
 \ll \frac{XV}{L^4}
 \begin{cases}
 w(ab(a-b)),& b\ne0,a,\\
 w(at),& b=0\ \text{或}\ b=a .
 \end{cases}
$$
确实，除所列参数的素因子外，模素数 $h$ 的四条零直线互异，并集密度为 $4/h+O(1/h^2)$。平行情形的两条直线靠 $h\nmid t$ 保持互异。所有素数上的密度至多 $4/h$，若覆盖全平面则无解。用[筛法基本引理，推论 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)在整个矩形上以水平 $X^{1/10}$ 筛到 $X^{1/100}$。梅滕斯乘积给出 $L^{-4}$，例外素数的损失由 $w$ 控制。对平方自由 $d$，中国剩余定理给出至多 $4^{\omega(d)}d$ 个需同时命中各素因子禁集的二维剩余类，矩形计数总误差为 $O(4^{\omega(d)}(X+d))$。对水平内的 $d$ 求和为 $O(X^{11/10+o(1)})$，可吸收。

展开为非负约数和，得 $\sum_{1\le n\le 2R} w(n)^3\ll R$，因为 $\prod_h(1+((1+C/h)^3-1)/h)$ 收敛。故对 $a,b,a-b$ 用 Hölder 不等式，非平行部分的权重和为 $O(R^2)$。平行部分用 $w(at)\ll(\log L)^C$，只需将素因子按 $h\le L$ 和 $h>L$ 拆开。计入 $\log\ell$，每段至多
$$
 \ll XV L^{-3}\big(R^2+R(\log L)^C\big).
$$
取 $V=m,2m,4m,\ldots$，第一项合计 $O(X^3/(mL^3))$，第二项合计 $O(X^2(\log L)^{C+1}/L^3)$，得式（7）。结合式（2）、（3）即得
$$
 \frac{\log(R_*/g)}{m^2}=\log L+O(1),\qquad
 \frac{\log(D_*/g)}{m^2}=\log L+O(1).
$$

**停止条件。** 式（1）已算尽这一行列式的整除重数。即使完全掌握这些重数，行列式的绝对值仍等于同一列节点的范德蒙德平方。若要重开，先给出能区分目标的新构造或独立控制含相等节点的同余计数。上述限制不涉及其他张量构造。
