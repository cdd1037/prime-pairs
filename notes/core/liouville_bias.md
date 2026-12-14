# 素数上的负号能约束多少差 2 相关

> [研究状态](../archive/multiplication.md) · 保留条件性符号估计。该平均无法分离真素数和所有奇数个素因子的合数。

[研究总纲](../../RESEARCH.md) · [完全积性符号的自由度](shift_ratios.md) · [Hughes 比较的适用范围](../phases/hughes_window.md) · [有限校验](../../checks/check_liouville_bias.py)

**研究推导，待独立复核。** 本文关于真实素数平均的渐近结论，以 [Hughes 预印本 v1 定理 3](https://arxiv.org/html/2612.15815v1#S1) 为外部输入。未复核该定理的证明或重建其形式化工程。下面的卷积、有限计数和递归构造本身不依赖该预印本。

## 1. 结论

令 $f:\mathbb N\to\{-1,1\}$ 完全积性。把它看成从 $\lambda(n)=(-1)^{\Omega(n)}$ 出发，在一部分素数上改为正号，然后按完全积性延拓。记

$$
E=\{q\in\mathbb P:f(q)=1\},\quad
d_f(X)=\frac{\#(E\cap[1,X])}{\pi(X)},\quad
H_f(N)=\sum_{\substack{q\in E\\q\le N}}\frac1q .
$$

所有平均都用真正的素数 $p$ 作起点。区分两个量

$$
B_f(X)=\frac1{\pi(X)}\sum_{p\le X} f(p+2),\qquad
C_f(X)=\frac1{\pi(X)}\sum_{p\le X} f(p)f(p+2).
$$

**主结论。** 对 $0\le\delta<1/2$，若 $\limsup d_f(X)\le\delta$，则

$$
B_f(X)=o(1),\qquad \limsup |C_f(X)|\le 2\delta .
\tag{1}
$$

并且对每个 $0\le\delta\le1/2$，固定极限 $d_f(X)\to\delta$ 时，所有可能的 $C_f(X)$ 极限恰好组成

$$
\boxed{[-2\delta,\,2\delta]}.
\tag{2}
$$

端点 $\delta=1/2$ 的上界来自 $|C_f|\le1$。此时并非所有函数都满足 $B_f=o(1)$，见第 4 节。公式（2）说每个极限都有一张固定符号表实现，不假定任意函数都有相关极限。

例如，改动比例趋零就足以排除[上稿第 4 节](shift_ratios.md#4-加入非拟态条件后仍能指定几乎全部符号)中的极端相关。比例为 $1/10$ 时，极限范围为 $[-1/5,1/5]$。即使改动比例没有极限，若 $C_f(X)\to-1$，也必须有 $\limsup d_f(X)\ge1/2$。

## 2. 从统一负号得到独立估计

令 $N=X+2$，$L=\log N$，固定 $0<\epsilon<1/2$。对全部上述 $f$ 一致有

$$
 |B_f(X)|\ll_\epsilon L^{-1/2+\epsilon}
     + L^{-1+\epsilon}\exp(2H_f(N)).
\tag{3}
$$

下面证明（3）。需要一致性，因为第 4 节会先定精度再构造一张无限符号表。

### 2.1 哪些素数改了符号

用 $*$ 表示 Dirichlet 卷积。定义乘法函数 $h(1)=1$，对 $a\ge1$ 置
$$
 h(q^a)=2\,\mathbf1_{q\in E}.
$$
则 $f=\lambda*h$。未改动处两者相同，改动处局部生成函数满足
$(1+z)^{-1}(1+2z+2z^2+\cdots)=(1-z)^{-1}$。这是证明中使用统一负号的关键一步。令 $R=\exp(2H_f(N))$，对 $2\le u\le N$ 有

$$
 \sum_{d\le u}\frac{h(d)}d\le
 \prod_{\substack{q\le u\\q\in E}}\left(1+\frac2{q-1}\right)
 \ll R,\qquad
 \sum_{d\le u}h(d)\ll \frac{uR}{\log u}.
\tag{4}
$$

第一个界利用 $2/(q-1)=2/q+O(q^{-2})$。第二个界由 $h(q^a v)\le2h(v)$ 和切比雪夫估计得到
$$
 \sum_{d\le u}h(d)\log d
 \le 2\sum_{v\le u}h(v)\sum_{q^a\le u/v}\log q
 \ll uR.
$$
对 $d>\sqrt u$ 除以 $(\log u)/2$，较小的 $d$ 用第一个界。由 [Mertens 估计](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)，总有 $R\ll L^2$。

### 2.2 转到整数和

令 $w=L^b$，其中 $b$ 大于 Hughes 定理 3 的常数 $B_0$ 且固定。记
$$
 W=\prod_{q\le w}q,\qquad c_w=\prod_{q\le w}(1-1/q)^{-1}\ll_b\log L.
$$
取该定理的 $\mathfrak a=1,\nu=2,\eta=\epsilon$。充分大时 $w$ 在允许范围内，得到

$$
 \sum_{p\le X}(\log p) f(p+2)
 = c_w\sum_{d\le N} h(d)
 \sum_{\substack{3\le dm\le N\\(dm-2,W)=1}}\lambda(m)
 +O_\epsilon(XL^{-1/2+\epsilon}).
\tag{5}
$$

这里 $W$ 只用于估计外部比较定理的模型项。没有在经过额外筛选的素数子集上使用（5）。令 $M_0=\exp(L^{\epsilon/2})$。对 $d>N/M_0$，取绝对值、换序，用（4）得

$$
 c_w\sum_{m\le M_0}\sum_{d\le N/m}h(d)
 \ll_\epsilon (\log L) \frac{NR}{L}(1+\log M_0)
 \ll_\epsilon NR L^{-1+\epsilon}.
\tag{6}
$$

### 2.3 剩余内和的消去

用到 Liouville 函数的经典平均分布估计。对任意固定 $A>0$，
$$
 \sum_{s\le M^{1/8}}\max_{(a,s)=1}
 \left|\sum_{\substack{m\le M\\m\equiv a\bmod s}}\lambda(m)\right|
 \ll_A M(\log M)^{-A}.
\tag{7}
$$
参见 [Shao 引言第 1 页](https://arxiv.org/pdf/1607.01814#page=1) 的 Liouville 版 Bombieri–Vinogradov。说明如何由该处的例外模数表述得到（7）。在 $Q/2<s\le Q$ 上取精度 $A+5$。好模数误差逐个为 $O_A(M/(Q\log^{A+5}M))$，坏模数至多 $Q/\log^{A+5}M$ 个，逐个用 $O(M/Q)$ 的原和上界。对 $O(\log M)$ 段求和即可，模 1 可单独处理。

若采用扣除既约类均值的表述，可先对好模数加回均值。由完全积性和容斥，
$$
 \sum_{\substack{m\le M\\(m,s)=1}}\lambda(m)
 =\sum_{r\mid s}\mu^2(r)\sum_{v\le M/r}\lambda(v).
$$
用经典零自由区给出的 $\sum_{v\le u}\lambda(v)\ll_D u/(\log u)^D$（也由 Möbius 的相应界和 $\lambda(v)=\sum_{a^2\mid v}\mu(v/a^2)$ 得到），这里 $M/r\ge M^{7/8}$。除以 $\varphi(s)$ 再求和只损失对数幂，因为 $\sum_{r\mid s}1/r\le 1+\log s$ 且 $s/\varphi(s)\ll 1+\log s$。取 $D=A+5$ 足够。

对 $d\le N/M_0$ 置 $M=N/d$。偶数 $d$ 无贡献。奇数 $d$ 时 $m$ 必须为奇数，以下先放回可能遗漏的 $dm=1$，其总影响至多 $c_w$。展开 $dm-2$ 对 $W/2$ 的互素指示，按不同素因子数截到 $k-1$，其中 $k=\lceil\log L\rceil$。每个奇平方自由模数 $r$ 若与 $d$ 不互素则无解，否则
$$
 m\equiv 2d^{-1}\pmod r,\quad m\equiv1\pmod2
$$
合成模 $2r$ 的一个既约类。截断误差逐点至多为命中禁类个数的 $k$ 阶二项式系数，故绝对和至多

$$
 \frac{M}{k!}\left(\sum_{q\le w}\frac1q\right)^k+w^k
 \ll_{b,J,\epsilon} M L^{-J}
$$
对每个固定 $J>0$ 成立。确实，素数倒数和为 $O_b(1+\log\log L)$，而 $\log(w^k)=O_b((\log L)^2)$，$\log M\ge L^{\epsilon/2}$。保留的模数互不重复且 $2r\le2w^k\le M^{1/8}$。在（7）中取 $A>2J/\epsilon$ 即得同一上界。由（4）加总，计入 $c_w$ 及 $R\ll L^2$ 后取 $J=6$，这部分至多 $O_\epsilon(NL^{-3})$。

结合（5）、（6）并除以 $X$。由素数定理及偏和，$\sum_{p\le X}\log(X/p)=O(X/\log X)$，故换回普通平均只需用 $\pi(X)\log X\asymp X$ 和 $O(1/L)$ 误差。（3）得证。

### 2.4 从单端到双端

若 $\limsup d_f(X)\le\delta$，分部求和给出 $H_f(N)\le(\delta+o(1))\log\log N$。当 $\delta<1/2$ 取 $\epsilon<\min(1/2,1-2\delta)$，则（3）趋零。由恒等式

$$
 C_f(X)+B_f(X)
 =\frac2{\pi(X)}\sum_{\substack{p\le X\\p\in E}} f(p+2)
\tag{8}
$$

得到（1）。特别地，若 $E$ 的相对密度为零，则 $B_f(X)\ll_\epsilon L^{-1/2+\epsilon}$，但 $C_f$ 还要另付最多 $2d_f(X)$。以上均没有使用孪生素数的数量。

## 3. 两端和所有中间值都能达到

固定 $0\le\delta<1/2$ 和 $|c|\le2\delta$，设

$$
 u_+=\delta/2+c/4,\qquad u_-=\delta/2-c/4 .
$$

二者非负，和为 $\delta$，各自小于 $1/2$。目标是把正号分别放在 $f(p+2)=+1,-1$ 的两类中，各占全体素数的 $u_+,u_-$。

**构造顺序。** 取 $f(2)=f(3)=-1$。将从 5 开始的素数递增列出，把每一对相差 2 的相邻素数交换次序。模 3 保证这些对互不重叠。处理到 $p$ 时 $s=f(p+2)$ 已确定。若 $p+2$ 是素数，已先处理它。若为合数，所有素因子都不超过 $(p+2)/3<p-2$。这只需逐点判断和分解，不要求任何素数配对数的下界。

**分配正号。** 在这个顺序的第 $k$ 步，若此前在类别 $s$ 中已给的正号数小于 $\lfloor u_s k\rfloor$，就令 $f(p)=1$，否则令 $f(p)=-1$。完全积性将结果唯一延拓到全部整数。没有循环定义。

令 $A_s(k)$ 为前 $k$ 项中遇到类别 $s$ 的次数，$P_s(k)$ 为其中分配的正号数。因为 $P_s(k)\le\lfloor u_s k\rfloor$ 且交换次序只改变前缀中的至多一个元素，故 $\limsup d_f\le\delta$。先对构造完的函数应用（1）中的 $B_f=o(1)$，可得 $A_s(k)=k/2+o(k)$。这一步只使用配额上界，不假定配额已经用完。

设 $Q_s(k)=\lfloor u_s k\rfloor$。递推 $P_s(k)=\min(Q_s(k),P_s(k-1)+A_s(k)-A_s(k-1))$ 给出
$$
 P_s(k)=A_s(k)-\max_{0\le j\le k}\{A_s(j)-Q_s(j)\}.
\tag{9}
$$
因 $A_s(j)-Q_s(j)=(1/2-u_s)j+o(j)$，最大值为 $(1/2-u_s)k+o(k)$。这也适用于斜率为零的情形。故 $P_s(k)=u_s k+o(k)$。换回原顺序得到 $d_f\to\delta$，由（8）得 $C_f\to2(u_+-u_-)=c$。

## 4. 边界为何要另证

### 4.1 达到改动比例一半

对 $\delta=1/2$ 沿用上述 $u_s$，只把配额换成 $Q_s(k)=\lfloor a_k u_s k\rfloor$，$a_k$ 分阶段从下方递增至 1。下面给出不需要预知所构造函数的选法。

对每个固定整数 $j\ge2$，若某个截止点 $X$ 之前所有 $2\le z\le X$ 都有
$$
 \#(E\cap[1,z])\le (1-1/j)\pi(z)/2+2,
\tag{10}
$$
则分部求和给出 $H_f(X+2)\le (1-1/j)(\log\log(X+2))/2+O(1)$，额外两点无碍。在（3）取 $\epsilon=1/(2j)$，故存在只依赖 $j$ 的 $X_j$，对所有 $X\ge X_j$，只要满足（10）就有 $|B_f(X)|\le1/j$。可取 $X_j$ 严格递增且趋于无穷。

取严格递增整数 $K_j>\pi(X_j)+2$。$k<K_2$ 时 $a_k=0$，在 $K_j\le k<K_{j+1}$ 取 $a_k=1-1/j$。若 $\pi(X)-2$ 落在第 $j$ 段，则 $X\ge X_j$，所有更早配额不大于按当前比例计算的配额。交换边界的一对至多增加一个正号，故（10）成立。于是 $B_f(X)\to0$。由于配额单调且 $Q_s(k)=u_s k+o(k)$，式（9）仍给出所需极限。这里证明的是存在性，未给出阶段起点的有效数值。

### 4.2 单端消去可能失败

另取完全积性函数 $g$，令 $g(3)=1$，其余素数上取模 3 的非主实特征。按[固定模数的素数定理](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf)，$d_g\to1/2$。对 $p\equiv2\bmod3$，$g(p+2)=1$。对 $p\equiv1\bmod3$，固定 $v_3(p+2)=a\ge1$ 后，$(p+2)/3^a$ 模 3 的两个非零类对应模 $3^{a+1}$ 的两个既约类，贡献相消。先固定截断 $A$，余下 $3^A\mid p+2$ 的相对密度为 $1/\varphi(3^A)$，再令 $A\to\infty$。故
$$
 B_g(X)\to 1/2,\qquad C_g(X)\to-1/2.
$$
这说明（1）的单端结论要求严格小于一半。

## 5. 返回 Liouville 函数时在哪里停止

取 $f=\lambda$，此时 $E$ 为空，$C_\lambda=-B_\lambda$。式（3）给出 $O_\epsilon(L^{-1/2+\epsilon})$ 的消去，这个特例已由 [Hughes 推论 10](https://arxiv.org/html/2612.15815v1#S1) 陈述。这里的扩展在于允许改动一部分素数符号，并刻画（2）的可达范围。

设 $T$ 计 $p\le X$ 中 $p+2$ 为素数的个数，$J$ 计 $p+2$ 为合数且 $\Omega(p+2)$ 为奇数的个数。精确地有

$$
 T+J=\frac{\pi(X)}2(1-B_\lambda(X)).
\tag{11}
$$

当 $T$ 有界，（11）只要求 $J$ 约占一半。$p=43$ 时 $p+2=45=3^2\cdot5$，与 $p=41$ 时的 $p+2=43$ 都给出相同的 $\lambda(p)\lambda(p+2)=1$。从（11）移项估计 $J$ 会重新用到 $T$。本稿没有得到排除这些素因子总数为奇数的合数的独立上界，故停止用这个平均推孪生下界。这里没有排除其他利用具体因子结构的论证。

## 6. 有限复核

运行 `python -B checks/check_liouville_bias.py`。脚本核对 64 组小素数符号的卷积、奇偶和截断换序，穷举长度 9 的类别序列检查（9），再从 5 开始按交换后的次序构造符号。以下为 $X=100000$，从 5 起共 9590 个素数的原始和。

| $u_+$ | $u_-$ | 正号数 | $\sum f(p+2)$ | $\sum f(p)f(p+2)$ |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | -18 | 18 |
| 0.1 | 0 | 958 | -36 | 1952 |
| 0 | 0.1 | 959 | -106 | -1812 |
| 0.2 | 0.2 | 3835 | 250 | -252 |

有限样本只检查恒等式和分配顺序，不证明极限、外部估计或第 4 节的阶段选择。
