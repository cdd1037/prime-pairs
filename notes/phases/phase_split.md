# 固定差 2 上的 Möbius 相位与中间素因子

> [项目首页](../../README.md) · [研究总纲](../../RESEARCH.md)　式（11）的后续进展见[大约数与分层](large_divisor_phase.md)。完整协方差仍待证。

2026 年 12 月 12 日 · [上次判据](hughes_window.md) · [反模型及整除估计](../models/joint_obstruction.md) · [独立核验程序](../../checks/check_phase_split.py)

## 1. 结果及其边界

取 $I=(X/2,X]$，$L=\log X$，$\ell=\log L$，$U=\ell^3$，$B=\log U$，$P=X/L$。令
$$
w=e^{\sqrt L/2},\qquad y=X^{1/U},\qquad
V=128B,\qquad z=X^{1/V},\qquad J=\lceil24B\rceil.
$$
以下针对充分大的 $X$，使 $3<w<y<z$。令 $R_s(k)=\mathbf1_{P^-(k)>s}$，
$$
A(k)=\mathbf1_{k-2\ {\rm prime}}\log(k-2),\qquad
M(k)=R_w(k-2)\prod_{p\le w}(1-1/p)^{-1}.
$$
$A$ 使用真实素数，$M$ 仅使用预筛。对 $D=A,M$，定义
$$
\langle g\rangle_D=\sum_{k\in I}D(k)\mu^2(k)R_y(k)g(k),\qquad
W_D=\langle1\rangle_D,\qquad
W=\frac X2\prod_{2<p\le y}(1-1/(p-1)).
$$
由[前稿式（2）](hughes_window.md)，$W_D=W+O_N(XL^{-N})$ 对任意固定 $N$ 成立，且 $W\sim e^{-\gamma} C_2PU$，$C_2=\prod_{p>2}(1-1/(p-1)^2)$。粗筛后令
$$
S(k)=\{p:y<p\le z,\ p\mid k\},\quad a=|S(k)|,\quad b=\#\{p>z:p\mid k\}.
$$
这里所有 $p$ 均指素数。$\mu(k)=(-1)^{a+b}$ 在计数支撑上成立。

**本稿所得。**

1. 中间因子集合 $S(k)$ 的分布可以在真实素数上以总变差控制。任意有界函数 $g(S)$ 的加权总和在 $A,M$ 两侧之差都是 $O(WU^{-10})=o(P)$，见式（1）。这包括中间段 Möbius 符号 $(-1)^a$。
2. 对完整复数相位 $E(\theta)=\langle e^{i\theta(a+b)}\rangle_A-\langle e^{i\theta(a+b)}\rangle_M$，在 $H\asymp\log U$ 个等距相位上有均方节省。均方根为 $O(W/(\log U)^{1/4})$。因此对比例趋于 1 的相位有 $o(W)$ 的抵消。这个量级尚不足以达到前稿要求的 $O(P)$。
3. 完整 Möbius 点 $\theta=\pi$ 仍待证。此处的 $o(W)$ 问题可归约到两个奇偶变量的协方差。中间段有抵消、全部相位平均有节省，仍允许这个点的偏差为 $W$。第 6 节给出一个同时满足两种估计的替代权。

[Hughes，推论 10](https://arxiv.org/html/2612.15815v1#S1) 的粗筛奇偶结论要求 $\log Z_0\le L^{1/2-2\eta}$。这里 $\log y=L/\ell^3$ 大于该范围。以下只用经典分布和筛法输入，不把该推论延伸到 $y$。

## 2. 中间因子集合的联合分布

设 $\mathcal S$ 是独立选取的随机素数集合，每个 $p\in(y,z]$ 以 $1/(p-1)$ 的概率被选。则对 $D=A,M$ 有
$$
\boxed{\displaystyle
\sup_{|g|\le1}\left|\langle g(S(k))\rangle_D-W\,\mathbb E g(\mathcal S)\right|
\ll WU^{-10}.}
\tag{1}
$$
函数可依赖 $X$，可为复值，亦可在看到两侧统计后再选择。它只读取 $S$，不能读取剩余大因子的分解。超出固定窗口或改变粗筛点时需重新检查参数。

### 2.1 允许的整除检验

对中间带的子集 $T$ 写 $d_T=\prod_{p\in T}p$。$|T|\le J$ 时 $d_T\le z^J\le X^{1/5}$ 最终成立。对任意固定 $N$，
$$
\sum_{|T|\le J}\left|
\langle\mathbf1_{T\subseteq S(k)}\rangle_D-
W\prod_{p\in T}\frac1{p-1}
\right|\ll_N XL^{-N}.
\tag{2}
$$
这里子集包含空集。

先去掉 $\mu^2$。在粗筛条件下含平方因子的 $k$ 至多 $O(X/y)$ 个，每个 $k$ 至多有 $2^U$ 个相关子集。总损失 $\ll LX2^U/y$，比任意固定负对数幂乘 $X$ 小。对 $R_y$ 用相邻 Bonferroni 截断至 $h=\lceil C\ell\rceil$ 和相邻阶。对 $D=A$，除 2 外，截断项要求 $d_T e\mid k$，$e$ 仅含不超过 $y$ 的小素数。$p=k-2$ 落入模 $d_T e$ 的唯一既约类 $-2$。分解成 $d_T,e$ 唯一，$d_T e\le X^{1/5+o(1)}$。由[素数的 Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)在两个端点分别求和，所有误差的绝对值和有任意固定对数节省。用 $\Lambda$ 代替只计素数的对数权时，高次素数幂误差至多 $X^{7/10+o(1)}$。

$D=M$ 时直接在整数上同时展开 $k-2$ 和 $k$ 的小素数禁类。对每个 $d_T$，中间带在 $M$ 一侧的自然密度为 $1/d_T$。所用模数和每个模数的禁类总数给出的取整损失至多 $X^{1/5+o(1)}$。归一化后小素数的乘积与 $2W/X$ 相对误差 $O(1/w)$，见[前稿第 3 节](hughes_window.md)。将 $1/d_T$ 换成 $1/\varphi(d_T)$ 的相对误差至多 $O(J/y)$。

两侧相邻主项的差可用
$$
O\left(X\sqrt L\ \frac{(C_1\ell)^h}{h!}
\prod_{y<p\le z}(1+1/(p-1))\right)
$$
控制。这里 $\lambda=\sum_{y<p\le z}1/(p-1)=\log(U/V)+o(1)\le B+o(1)$，故末乘积 $\le e^\lambda\ll U$。取足够大的固定 $C$，即得（2）。

### 2.2 不要求逐一枚举集合的证明

对任意 $|g|\le1$ 写 $\widehat g(T)=\sum_{Q\subseteq T}(-1)^{|T|-|Q|}g(Q)$，则 $|\widehat g(T)|\le2^{|T|}$。用 $\sum_{T\subseteq S,\ |T|<J}\widehat g(T)$ 逼近 $g(S)$。当 $|S|<J$ 时精确。其余情形的误差至多
$$
1+\sum_{d<J}2^d\binom{|S|}{d}
\le (1+3^J)\binom{|S|}J
$$
因为 $\binom{|S|}d\le\binom{|S|}J\binom Jd$。式（2）既可处理截断内的项，又能以第 $J$ 个阶乘矩控制尾项。独立模型的相应矩为 $\mathbb E\binom{|\mathcal S|}J\le\lambda^J/J!$。于是总误差至多
$$
O\left(W(1+3^J)\frac{\lambda^J}{J!}+(1+3^J)XL^{-N}\right).
$$
第一项中 $(3e\lambda/J)^J\le U^{-20}$ 最终成立。第二项中 $3^J$ 仅为 $U$ 的固定幂，取 $N$ 充分大，得到（1）。

### 2.3 对 Möbius 及任意复相位的直接推论

取 $g(S)=e^{i\theta |S|}$，得到一致公式
$$
\langle e^{i\theta a}\rangle_D
=W\prod_{y<p\le z}\left(1+\frac{e^{i\theta}-1}{p-1}\right)+O(WU^{-10}).
$$
特别地，
$$
\boxed{\displaystyle
\langle(-1)^a\rangle_A
=(1+o(1))W(V/U)^2=o(P).}
\tag{3}
$$
乘积对数等于 $-2\lambda+O(1/y)$。最后一步用 $W\asymp PU$ 和 $V=128\log U$。本式已经使用真实的 $k-2$ 素性，并且保留了原有 $R_y$。它没有把 $(-1)^b$ 放进权中。

中间带占粗筛后全部候选素因子倒数和的比例为 $1-\log V/\log U+o(1)$，趋于 1。这个比例不能用来忽略奇偶符号中剩下的部分。

## 3. 保留全部因子的复数权

本节需要改进[前稿式（5）](hughes_window.md)中的 $r^2$ 损失。思想与 [Ford 的筛集 Hardy–Ramanujan 上界](https://arxiv.org/abs/2101.03440)相关。下面从本项目的最大素因子上筛直接推导，不假定一般定理自动包含这个粗筛窗口。

令 $W_{D,r}=\langle\mathbf1_{a+b=r}\rangle_D$。存在绝对常数 $C$，对所有 $r\ge1$ 同时有
$$
W_{D,r}\ll P\frac{(B+C)^{r-1}}{(r-1)!}.
\tag{4}
$$
写 $k=dq$，$q$ 是最大素因子。按 $X^{s/2}<q\le X^s$、$s=1,1/2,1/4,\ldots$ 分块。只需 $s\ge1/U$。固定 $d$，$Y=X/d$ 满足 $\log Y\ge sL/2$。由[前稿第 4 节对 $q,dq-2$ 的二线性式上筛](hughes_window.md)，每个 $d$ 的真实对数权总量 $\ll XL/(d\log^2 Y)\ll P/(ds^2)$。$M$ 侧用 $q$ 为素数时预筛 $dq-2$ 的上界 $O(Y/\log Y)$ 也足够。所有 $d$ 都是 $y$ 粗数，旧稿的局部因子一致有界。

因为 $d>X^{1-s}/2$，
$$
1/d\le 2e^{1-1/s}d^{-1+1/(sL)} .
$$
其余素因子均在 $(y,X^s]$，且
$$
\sum_{y<p\le X^s}p^{-1+1/(sL)}
\le B+O(1)
$$
由 $p^{1/(sL)}-1\le e(\log p)/(sL)$ 和 $\sum_{p\le t}(\log p)/p\ll\log t$ 即可。对 $r-1$ 个不同素因子去掉大小乘积限制并除以 $(r-1)!$。最后 $\sum_s s^{-2} e^{-1/s}<\infty$，得到（4）。

因此由 Stirling 公式和 $W\asymp P e^B$，
$$
\max_r W_{D,r}\ll W/\sqrt B.
$$
令 $H=2\lceil3B/2\rceil$，这样 $H$ 为偶数，完整 Möbius 点在网格上。由（4），$r>H$ 的总量 $\ll P\,3^{-H}\exp(3B+O(1))=o(P)$。每个模 $H$ 的因子个数类总量仍 $\ll W/\sqrt B$。令 $\Delta_j=\sum_{r\equiv j\bmod H}(W_{A,r}-W_{M,r})$。有限 Parseval 给出
$$
\boxed{\displaystyle
\frac1H\sum_{h=0}^{H-1}|E(2\pi h/H)|^2
=\sum_{j\bmod H}|\Delta_j|^2
\ll \frac{W^2}{\sqrt B}.}
\tag{5}
$$
最后一步利用 $\sum|\Delta_j|\le W_A+W_M$。例如除 $O(H B^{-1/4})$ 个点外，其余点的模都至多 $W B^{-1/8}$。对包含 $\pi$ 的任意 $J_0$ 个网格点，只要 $J_0/\sqrt B\to\infty$，局部均方根也为 $o(W)$。这仍不能控制单独的 $\pi$。前稿要的是 $P\asymp W/U$ 这个更小的尺度。

## 4. 剩余因子通常有多少个

粗略地，$b\le V$。可将主要质量定位得更精细。对 $1/2\le t\le2$，有
$$
\langle t^b\rangle_D\ll W V^{t-1}.
\tag{6}
$$
继续用第 3 节最大素因子分块。最大因子 $q$ 的额外权至多为 2。其余因子在倒数和中乘上 $g_t(p)=t$（$p>z$）或 1（$p\le z$）。取消 $r$ 限制后上界中出现的乘积至多为
$$
\exp\left(\sum_{y<p\le X^s}g_t(p)p^{-1+1/(sL)}\right)
\le\exp(B+(t-1)\log V+O(1)).
$$
为了使 $t<1$ 时不等号方向明确，先用 $g_t\le2$ 去掉指数中的 $1/(sL)$ 增量，损失 $O(1)$，再把非负的倒数和延至 $X$。这就证明（6）。

写 $b_0=\log V$。对（6）使用 $t=\exp(\pm b_0^{-1/3}/2)$，由指数型 Markov 不等式得
$$
\left\langle\mathbf1_{|b-b_0|>b_0^{2/3}}\right\rangle_D
\ll W\exp(-c b_0^{1/3})=o(W)
\tag{7}
$$
其中 $c>0$ 为绝对常数。因此对于初步门槛 $o(W)$，只需控制大因子个数约为 $\log(128\log U)$ 的区域。这个数目也随 $X$ 增长。注意 $b=1$ 的真孪生位置在这个归约中最终被舍去，故这一步不能用于 $O(P)$ 门槛。

对 $b=0$ 可以进一步估计。最大素因子不超过 $z$，只需第 3 节中 $s<2/V$ 的分块，故这部分至多 $\ll W e^{-V/4}=o(P)$。

对完整的低频相位还可得到逐点估计。由（6）和 Jensen 不等式，$\langle b\rangle_D\ll W\log V$。将 $e^{i\theta b}$ 换成 1，再用式（1），有
$$
|E(\theta)|\ll W\big(U^{-10}+\mathrm{dist}(\theta,2\pi\mathbb Z)\log V\big).
\tag{8}
$$
故接近 0 且角距 $o(1/\log V)$ 的点均有 $o(W)$ 抵消。$\pi$ 不在这个范围内。

## 5. 完整 Möbius 点具体还差什么

定义 $\sigma=(-1)^a$、$\tau=(-1)^b$，在 $\langle\cdot\rangle_A/W_A$ 的概率测度下计算协方差。模型侧
$$
\langle\sigma\tau\rangle_M
=\sum_{k\in I} M(k)\mu(k)R_y(k)\ll_N XL^{-N}.
$$
这里使用[原联合稿 §3](../models/joint_obstruction.md)在 $d=1,t=y$ 的估计及[审稿补证式（R1）](../models/joint_obstruction_review.md)。简言之，先去掉预筛中冗余的 2，以 $\mu R_y=\mu*\mathbf1_{P^+\le y}$ 分解。光滑因子超过 $X^{1/4}$ 的尾有 $\exp(-cU)$ 乘对数幂的节省，余下预筛只需 $X^{o(1)}$ 模数上的 [Möbius 平均分布](https://arxiv.org/pdf/1607.01814#page=1)。

由式（3）和 $|\mathbb E_A\tau|\le1$ 得
$$
\boxed{\displaystyle E(\pi)=W_A\,\operatorname{Cov}_A(\sigma,\tau)+o(P).}
\tag{9}
$$
完整 Möbius 点的初步目标 $E(\pi)=o(W)$ 等价于该协方差趋零。压到 $o(P)$ 还需协方差为 $o(1/U)$。这是缺口的定位，不能把等价改写当作已经获得抵消。

### 把协方差化为可单独检验的计数

设 $W_\pm=\langle\mathbf1_{\sigma=\pm1}\rangle_A$，$p_\pm$ 是在两组中 $b$ 为奇数的条件概率。式（3）给 $W_\pm=W_A/2+o(P)$。于是
$$
E(\pi)=W_A(p_--p_+)+o(P).
\tag{10}
$$
因此比较两组的**大因子个数为奇数的比例**就得到一个带方向和精度的指标。四个格子的样本量须按 $\log(k-2)$ 加权。式（7）允许在检验 $o(W)$ 时先只保留 $b$ 的中心范围。

还可把门槛写成一个具体的带符号和。令 $d=\prod_{p\in S(k)}p$。由式（2）的第 $J$ 阶矩和 $J!$ 分母，$a\ge J$ 的真实质量为 $O(WU^{-10})$。删去它后 $d\le z^J\le X^{1/5}$，$k=dn$，$P^-(n)>z$，分解唯一。结合（7）与 $\sigma\tau=\sigma-2\sigma\mathbf1_{b\ {\rm odd}}$，
$$
E(\pi)= -2
\sum_{\substack{d\ {\rm squarefree},\ \omega(d)<J\\ p\mid d\Rightarrow y<p\le z}}
\mu(d)\!\!\!
\sum_{\substack{dn\in I,\ P^-(n)>z,\ \mu(n)=-1\\
|\omega(n)-b_0|\le b_0^{2/3}}}
A(dn)+o(W).
\tag{11}
$$
$d=1$ 也包括在内。内层筛出的 $n$ 只含大因子且个数为奇数。若去掉奇偶条件，上面的主障碍就消失了，因为对这时只依赖 $S$ 的符号可用式（1），中心范围的限制可按（7）处理。保留奇偶条件时却不能把内层约束降成一个模 $d$ 的同余。没有在这个条件下得到所需的符号节省。

## 6. 为什么这些估计还不能推出单点抵消

在原来的整数窗口上取非负替代权
$$
A^\sharp(k)=M(k)(1+\mu(k)R_y(k)).
$$
该权允许 $k-2$ 为合数。对粗筛平方自由位置，$\sigma\tau$ 只能在 $+1$ 处留下正质量。因此恰有
$$
E^\sharp(\pi)=W_M,\qquad
E^\sharp(\pi+\theta)=\langle e^{i\theta(a+b)}\rangle_M .
\tag{12}
$$

它仍满足式（1）。为核实这一点，对每个 $|T|\le J$ 考察扰动的整除测试，恰为 $\sum_{k\in I,\ d_T\mid k}M(k)\mu(k)R_y(k)$。由[原联合稿 §3](../models/joint_obstruction.md)和[审稿补证](../models/joint_obstruction_review.md)，这类和对所有平方自由奇 $d\le X^{1/5}$ 的绝对值总和有任意固定对数节省。于是式（2）成立，第 2.2 节的有限展开照旧。又 $A^\sharp\le2M$，故所有非负层上界、式（5）的均方节省和式（7）的中心范围都保留。它不能通过原联合稿另外要求的完整 $D_y$ 测试，本节只检验本稿已得到的部分信息。

甚至可以定位坏点的宽度。由式（4），
$$
\langle(\omega(k)-B)^2\rangle_M\ll WB.
$$
将 $r-1$ 按均值 $B+C$ 的 Poisson 级数求二阶中心矩即可。于是
$$
\operatorname{Re}\!\left[e^{-iB\theta}E^\sharp(\pi+\theta)\right]
\ge W_M-\frac{\theta^2}2\langle(\omega(k)-B)^2\rangle_M .
$$
对某个足够小的固定 $c>0$，$|\theta|\le c/\sqrt B$ 时模长至少 $W_M/2$。该邻域含 $\gg H/\sqrt B$ 个网格点，均方贡献 $\gg W^2/\sqrt B$，正好达到式（5）的量级。故对这类放宽支撑的模型，均方阶数无法再改进。此结论没有说明真实素数会在 $\pi$ 处出现峰值。

## 7. 可复核的有限实验

运行 `python checks/check_phase_split.py`。取玩具参数 $w=3,y=5,z=31,H=6$，使两个因子区间在小尺度均有样本。程序复用[素数与 Möbius 表](../../checks/check_prime_rows.py)，逐个整数核对 $\mu(k)=\sigma\tau$，再核对协方差、有限 Fourier 正交、式（12）和有限乘积。下表为实际首端素数的对数加权均值，候选数按整数计。

| $X$ | 候选数 | $\mathbb E_A\sigma$ | $\mathbb E_A\tau$ | $\mathbb E_A(\sigma\tau)$ | $\operatorname{Cov}_A(\sigma,\tau)$ |
|---:|---:|---:|---:|---:|---:|
| $10^5$ | 1574 | 0.351085 | −0.336389 | −0.000826 | 0.117275 |
| $10^6$ | 13046 | 0.298950 | −0.157368 | −0.009930 | 0.037116 |
| $10^7$ | 111965 | 0.307643 | −0.057854 | 0.000408 | 0.018207 |

例如最后一行中完整符号均值虽小，协方差仍约为 $0.0182$，与两边均值的乘积部分抵消。固定玩具参数没有满足第 1 节的增长制度，不能把最后一列的变化视为渐近证据。

**取舍。** 以后单独改进中间素因子的分布或相位均方，必须先解释如何排除式（12）。更直接的检验是式（11）中按大因子个数奇偶分组后，能否在真实素数 $dn-2$ 上控制外层 $\mu(d)$ 的符号和。这一项未证。本文未经独立同行复核或形式化验证。
