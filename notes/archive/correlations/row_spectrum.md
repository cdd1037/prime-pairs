# 乘积直线上的组内相关与小分母频率

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [素性偏差](residual_pairs.md) · [有限复算](../../../checks/check_product_lines.py)　2026 年 12 月 13 日

**进展。** 前稿只能按一端的余类扣除均值。这里先固定每条直线，再按两端余类对分组。推导表明，在下述范围内，各组均值乘积的加权和可忽略。更进一步，可以从真实相关积分中去掉一批有正宽度的有理数邻域。差 2 覆盖范围内的全部分母，指定和须留意与目标有大公因数的分母。其余频率的贡献仍缺下界。以下是内部推导，尚待独立复核。

## 1. 在一条线上同时观察两端

沿用[前稿第 1 节](residual_pairs.md)。$L=\log X$，$z=X^{1/3}$，$Y=X^{1/2-1/\log L}$。取不同素数 $z<r,p\le Y$，$(rp,t)=1$。写
$$
 m=rs,\qquad n=pq=\epsilon m+t,\qquad m,n\in(X/2,X] .
$$
差 2 取 $(\epsilon,t)=(1,2)$，指定和取 $(-1,N)$，$N=3X/2$ 为偶数。允许的 $m,n$ 区间分别记为 $J,J'$，长度为 $H$。每行用[直线参数](../../core/product_lines.md) $s=s_0+pj,\ q=q_0+\epsilon rj$，**保留全部整数位置**，行长与 $T_{rp}=H/(rp)$ 相差至多 1。令
$$
 a(s)=d_u(s)=\mathbf1_{s\ {\rm prime}}
 -\frac{g_u}{\log s}\mathbf1_{s\ {\rm 无不超过}\ u\ {\rm 的素因子}},
 \quad u=\exp(L/(\log L)^3),\quad g_u=\prod_{\ell\le u,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}.
$$
另一端允许任意跨行共用的实函数 $|b(q)|\le1$。目标情形是 $b=d_u$。固定 $C>0$，取
$$
 D_*=\exp\!\left(\frac{L}{\log L}-(\log L)^2\right),\quad
 M\le D_*,\qquad (M,t)\le L^C .
$$
在每行按 $(s\bmod M,q\bmod M)$ 分组。因 $p,r$ 是模 $M$ 的单位，这等价于按 $j\bmod M$ 分组。对每个非空组 $G$ 记两端均值为 $\bar a_G,\bar b_G$。对每个固定 $A>0$，
$$
 \boxed{\sum_G |G|\bar a_G\bar b_G=O_{A,C}(XL^{-A}).} \tag{1}
$$
这里先跨行求和再取绝对值。故 $\sum' a(s)b(q)$ 与 $\sum_G\sum_{j\in G}(a(s)-\bar a_G)(b(q)-\bar b_G)$ 只差这个量。若在同一行和同一组内独立均匀重排右端，式（1）就是重排后总相关的期望。$b$ 可以是真实素性偏差，但不能逐行随意指定。

## 2. 从组均值到有理数附近的积分

令 $e(v)=\exp(2\pi i v)$，行内定义
$$
 A_{rp}(\theta)=\sum_j a(s_0+pj)e(j\theta),\qquad
 B_{rp}(\theta)=\sum_j b(q_0+\epsilon rj)e(j\theta),\qquad
 F_{rp}=A_{rp}\overline{B_{rp}}.
$$
正交性给出 $\sum' a(s)b(q)=\sum_{r,p}\int_0^1F_{rp}(\theta)\,d\theta$。为估计其中一部分，取 $r\asymp R,\ p\asymp Q$ 的一个二进块，取块的下端点为 $R,Q$。写
$$
 D=\frac{\sqrt X}{\max(R,Q)}\exp(-(\log L)^2)\ge D_* .
$$
固定 $B>0$，对实数 $|\xi|\le L^B$ 定义
$$
 Z_d(\xi)=\sum_{\rm block}\frac1{T_{rp}}\sum_{k\in U_d}
 F_{rp}\left(\frac{k}{d}+\frac{\xi}{T_{rp}}\right),\qquad
 U_d=(\mathbb Z/d\mathbb Z)^\times .
$$
$d=1$ 取 $k=0$。本稿的核心估计是
$$
 \boxed{\sum_{\substack{d\le D\\(d,t)\le L^C}} |Z_d(\xi)|
 \ll_{A,B,C} XL^{-A}.} \tag{2}
$$
绝对值在每个分母的所有分子、所有行相加之后。每行不同既约分数的圆周间距至少 $1/D^2$，而 $L^B D^2/T_{rp}\ll L^B\exp(-2(\log L)^2)=o(1)$，故半径 $L^B/T_{rp}$ 的弧互不相交。对 $\xi$ 积分就是这些弧的贡献，任意负对数幂的精度足以支付积分长度与 $O(L^2)$ 个块。差 2 时所有 $d$ 最终都满足公因数限制。指定和时，即使分母未入选，若 $d\le L^K$ 且 $K$ 固定，也能由第 4 节的小分母估计单独处理。

每行所选弧的总长度也趋于零。仅靠长度无法推出式（2），因为 $|F_{rp}|$ 的平凡上界为 $O(T_{rp}^2)$，在宽度 $1/T_{rp}$ 的单个弧上就可能积出行长量级的贡献。

**推出式（1）。** 固定一行，写 $T=T_{rp}$。离散正交给出
$$
 \frac1T\sum_{k=0}^{M-1}F_{rp}(k/M)
 =\frac MT\sum_{G\ {\rm 在本行}}
 \left(\sum_{j\in G}a(s)\right)\left(\sum_{j\in G}b(q)\right).
$$
每个组的大小为 $T/M+O(1)$，将 $M/T$ 换成 $1/|G|$，每组成本 $O(1)$。总成本 $O(Y^2M)\ll_A XL^{-A}$。左端按既约分母拆成 $d\mid M$ 的部分，式（2）取 $\xi=0$ 即可。

## 3. 同时去掉所有分母上的行同余条件

固定 $d$ 后按 $k\equiv rp\,h\bmod d$ 重排分子，写 $\lambda=h/d+\xi/H$。由 $m=m_0+rpj$ 和 $m=\epsilon(n-t)$，两个起点相位消去，得到精确恒等式
$$
 F_{rp}(k/d+\xi/T_{rp})=e(\epsilon t\lambda)
 \left(\sum_{s\in J/r,\ s\equiv-\epsilon t/r\bmod p}
        a(s)e(\lambda rs)\right)
 \left(\sum_{q\in J'/p,\ q\equiv t/p\bmod r}
        b(q)e(-\epsilon\lambda pq)\right). \tag{3}
$$
同余中的除法指模逆。将第一括号换成 $S_r(h/d)/p$，第二括号换成 $V_p(h/d)/r$，其中 $S_r,V_p$ 是各自去掉同余后的和，仍含 $\xi$。下面证明在式（2）中，这两次替换的总误差小于任意固定负对数幂乘 $X$。

设 $U=X/R$，在本块所有 $J/r$ 的并集外把 $a$ 补零，$b$ 同理。记第一括号的替换误差为 $E_{rp}(h/d)$。有
$$
 \frac{\displaystyle\sum_{\rm block}\sum_{d\le D}\sum_{h\in U_d}
          |E_{rp}(h/d)|^2}{RQ(U/Q)^2}
 \ll (1+|\xi|)^2 L^2
 \left(\frac1R+\frac1Q+\frac{D^2(Q^2+RQ)}X\right). \tag{4}
$$
关键是把所有频率放进同一次[加法大筛，命题 6](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)。具体如下。

1. 固定 $p$，对每个 $d$ 把 $rh\bmod d$ 重排为 $c\in U_d$。余下的光滑相位 $e(\xi rs/H)$ 在 $s\asymp U$ 的总变差为 $O(|\xi|)$。偏和后只需对区间和取最大值，平方代价为 $O((1+|\xi|)^2)$。
2. 每个目标类 $v=-\epsilon t/r\bmod p$ 出现至多 $O(1+R/Q)$ 次。任一区间可由 $O(L)$ 个二进标准段组成。先用 Cauchy 放宽到所有标准段的平方和，再把 $v$ 放宽到全部模 $p$ 余类。对标准段 $K$ 写 $W_K(\theta)=\sum_{s\in K}a(s)e(s\theta)$。加法正交给出
$$
 \sum_{v\bmod p}\left|\sum_{s\in K}a(s)e(cs/d)
       (\mathbf1_{s\equiv v\bmod p}-1/p)\right|^2
 =\frac1p\sum_{\nu=1}^{p-1}|W_K(c/d+\nu/p)|^2.
$$
3. 因 $D<z<p$，$c/d+\nu/p$ 的既约分母恰为 $dp$。其中唯一大于 $D$ 的素因子为 $p$，所以不同四元组 $(p,d,c,\nu)$ 给出不同频率，间距 $\gg(QD)^{-2}$。用大筛，每层合计至多 $O((U+Q^2D^2)U)$。计入层数、Cauchy 和前两步的因子，分子至多
$$
 O\left((1+|\xi|)^2 L^2(1+R/Q)(U+Q^2D^2)U/Q\right),
$$
即式（4）。右端一致为 $O_{A,B}(L^{-A})$。第二括号交换两边即可。

对去同余后的 $S_r$，频率 $rh/d$ 同样是无重复的既约分数。大筛给出 $\sum_{d,h}|S_r(h/d)|^2\ll (U+D^2)U\ll U^2$，此处直接将光滑相位并入系数。$V_p$ 同理。所以展开乘积，用 Cauchy 将式（4）与主项的平方和界配对，乘 $1/T_{rp}\asymp RQ/X$ 后，误差总和为 $O_{A,B}(XL^{-A})$。这里允许先对每一行、每个频率的替换误差取绝对值。

## 4. 去掉行同余后怎样求和

因 $1/(T_{rp}rp)=1/H$，现在要估计的是
$$
 \frac{e(\epsilon t\xi/H)}H\sum_{h\in U_d} e(\epsilon th/d)
 \left(\sum_r S_r(h/d)\right)\left(\sum_p V_p(h/d)\right). \tag{5}
$$
这里补入了 $r=p$，仅补去掉同余后的表达式。由上节末尾的大筛界，所有分母合计的对角成本 $\ll H^{-1}\sum_{r>z}(X/r)^2\ll X/z$。两侧仍各自要求与 $t$ 互素。

**小分母。** 对任意固定 $K$，若 $d\le L^K$，将 $S_r$ 按 $s\bmod d$ 拆开，用[前稿式（6）](residual_pairs.md)及偏和，得到 $S_r\ll_{A,B,K} U L^{-A}$。这允许支付 $O(L^{2K})$ 个频率，另一端用平凡界即可。只有这一步用到了 $a$ 的真实素性信息。

**大分母。** 为分开 $r$ 和 $s$，将 $r$ 划成相对宽度至多 $\delta=L^{-F}$ 的 $O(L^F)$ 段，段内选一个代表值 $r_0$，只在区间 $J/r$ 和光滑相位 $e(\xi rs/H)$ 中把 $r$ 换成 $r_0$。对固定 $r$，系数变化的平方和为
$$
 O(\delta U+1+|\xi|^2\delta^2 U).
$$
首两项来自端点，末项来自相位。大筛再给出所有 $d,h$ 上 $S_r$ 变化的二范数至多 $O(U(\sqrt\delta+U^{-1/2}+|\xi|\delta))$。对 $p$ 端同样处理。由三角不等式先合计每一端，再对两端用 Cauchy，式（5）在全部分母上的总变化为
$$
 O\big(X(\sqrt\delta+X^{-1/4}+|\xi|\delta)\big).
$$
取足够大的固定 $F$ 即可。这里先算整个块的替换误差，未乘分段数。

固定一对小段，记 $V=X/Q$，并写
$$
 f(y)=\frac1U\sum_{s\in J/r_0}a(s)e(\xi r_0s/H)e(sy),\quad
 g(y)=\frac1V\sum_{q\in J'/p_0}b(q)e(-\epsilon\xi p_0q/H)e(qy).
$$
分别记 $E_f(d)=\sum_{h\in U_d}|f(h/d)|^2$ 和 $E_g(d)$。由大筛，$\sum_{d\le D}(E_f(d)+E_g(d))\ll1$。将式（5）中这一对小段的贡献除以 $X^2/H$，略去模长为 1 的常数后为
$$
 \sum_{h\in U_d} e(\epsilon th/d)
 \left(\frac1R\sum_r f(rh/d)\right)
 \left(\frac1Q\sum_p g(-\epsilon ph/d)\right).
$$
因 $d\le D\ll z$，两个乘子的权在模 $d$ 每个单位类上均 $\ll1/d$。由[周期标记稿式（3）的乘法特征估计](periodic_labels.md)，上式绝对值至多
$$
 O\left(\sqrt{\frac d{\varphi(d)\varphi(d/(d,t))}}\,
 \sqrt{E_f(d)E_g(d)}\right)
 \ll \frac{L^{1+C/2}}{\sqrt d}\sqrt{E_f(d)E_g(d)}.
$$
最后一步用 $(d,t)\le L^C$ 和 $\varphi(n)\gg n/\log(2n)$。对 $d>L^K$ 用 Cauchy，恢复因子并合计全部小段，得到 $O(XL^{2F+1+C/2-K/2})$。在 $F$ 之后选足够大的 $K$，式（2）得证。

## 5. 有限复算及边界

[脚本](../../../checks/check_product_lines.py)取 $X=2^{24}$、$256<r,p\le384$、两端均用 $d_7$。逐行保留所有整数位置，余类分组取 $M=5$。积分取所有分母不超过 6 的既约分数，每个弧的半径为 $1/(2T_{rp})$。每行 $T_{rp}>30$，各弧不相交。下表用原始总和，未作奇异级数归一化。

| 目标 | 全部相关 | 组均值贡献 | 所选弧积分 | 弧外积分 |
|---|---:|---:|---:|---:|
| 差 2 | −29.396399 | −2.152830 | −3.260778 | −26.135621 |
| 指定和 | 28.468370 | 1.144222 | 14.118988 | 14.349382 |

组均值与所选弧是两种拆分，不能相加。组均值按实际组大小计算。弧积分按位置差 $h=j-k$ 展开，每个 $a(s_j)b(q_k)$ 乘
$$
 \left(\sum_{d\le6}\sum_{c\in U_d}e(ch/d)\right)
 \begin{cases}
 1/T_{rp},&h=0,\\
 \sin(\pi h/T_{rp})/(\pi h),&h\ne0 .
 \end{cases}
$$
另以式（3）左右两端分别求指数和，用每弧 12 点 Gauss–Legendre 求积复算，两题与上表均相符。这里的截断参数为有限实验选取，不能检验渐近误差。

**剩下的估计。** 令 $\mathfrak m_{rp}$ 为每行去掉第 2 节所选弧后的圆周部分，块按互不重叠的二进区间划分。取 $b=d_u$，则[前稿式（2）](residual_pairs.md)化为
$$
 \mathcal T(P,P)= B_X+
 \frac{L^2}{H\mathfrak S(t)}\sum_{r,p}
 \int_{\mathfrak m_{rp}} F_{rp}(\theta)\,d\theta+O_{A,B,C}(L^{-A}).
$$
$B_X\to(\log2)^2$。要得到普通行的正比例下界，仍需证明归一化后的弧外项下极限大于 $-(\log2)^2$。式（2）控制的是小分母附近带符号的总贡献，未给出弧外项的符号，也未覆盖指定和中所有大公因数的频段。即便得到所需下界，仍须比较[同窗口扣减量](../../core/composite_pairs.md)。
