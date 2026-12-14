# 差 2 的因子交换与尾部能量

> [研究状态](../archive/README.md#筛法与窗口路线) · 保留换位约束和稀疏模型。仅靠系数预筛与常数优化的路线已暂停。

[研究总纲](../../RESEARCH.md) · [局部奇偶反例](local_parity.md) · [统一整数标记](../models/shared_integer_labels.md) · [有限校验](../../checks/check_factor_swap.py)

**研究推导，待独立复核。** 只读 $a>X^{0.23}$，把 $p+2=srq$ 中的两枚素数 $r,q$ 互换，能排除截在 $X^{0.26}$ 的奇偶数组。这个约束只控制交换前后的差。对全部尾部能量，本文的独立上界仍随 $X$ 增长。第 4 节把偏差限制到占比趋于零的一批系数上，在允许合数入选的模型里，交换前后相符而能量仍趋于无穷。第 5 节将必要下限传给固定幂次预筛后的系数，得到与 $X$ 无关的上界，但常数仍不够小。

## 1. 范围和目标

只用[上稿的前段行](local_parity.md#1-哪些窗口可以使用)。记 $L=\log X,\ l=\log L,\ Y=\exp(L/l^2)$，$R_u(n)=\mathbf1_{P^-(n)>u}$，$R_u(1)=1$，$P_u=\prod_{r\le u}(1-1/r)$，乘积取素数。令 $B=X^{0.23}, A=X^{0.75}$，$m=1+\lfloor L/(l\log2)\rfloor$，$0\le i<m$，$X_i=2^iX$，$I_i=(X_i/3,2X_i/3]$，$H_i=X_i/3$，$S=\mathfrak S(2)$。写

$$
 x_{ia}=\frac{a}{H_i S}\sum_{\substack{aq\in I_i\\q,\ p=aq-2\ {\rm prime}}}
 (\log p)\log q,\quad e_i(a)=x_{ia}-1,\quad
 E_T=\sum_{\substack{B<a\le A\\R_Y(a)=1}}\frac{\bar e(a)^2}a ,
$$

横线表示行平均。上稿在目标全缺的假设下得到 $E_T\ge 2/51-o(1)$。本稿不使用这个假设求上界，也不计算目标配对数。以下 $a,s$ 的求和均限于 $R_Y=1$，$r,q$ 表示素数。令 $t_n=\log(n)/L$，$M=LP_Y\sim e^{-\gamma}l^2$。

## 2. 交换因子能排除哪种偏差

取 $s\le X^{0.002}$，$J=(0.252,0.257]$，$h=|J|=0.005$。设 $\delta_i=\log(X_i/X)/L$，定义反射区间 $J_{is}'$ 的端点为 $1+\delta_i-t_s-0.257$ 与 $1+\delta_i-t_s-0.252$，仍左开右闭。对区间 $U$ 定义

$$
 D_{is}(U)=\sum_{t_r\in U}\frac{t_r}{r} e_i(sr).
$$

两边的系数都在 $(B,A]$，因 $\delta_i\le1/l=o(1)$。对充分大 $X$ 一致有

$$
 D_{is}(J)-D_{is}(J_{is}')=O(1/L). \tag{1}
$$

**证明。** 把 $e_i$ 换成 $x_i$ 后，第一侧每个分解的权重是
$s(\log r)(\log q)(\log(srq-2))/(LH_i S)$，在交换 $r,q$ 后不变。又
$t_q=1+\delta_i-t_s-t_r+O(1/L)$，两种切法只可能在端点宽 $O(1/L)$ 的条带内不同。由[单项上筛](repeated_coefficients.md#2-行宽改变后能否沿用单行估计) $x_{ia}=O(1)$，每个条带的权重为 $O(1/L)$，这里用了 $\sum_{r\le z}\log r/r=\log z+O(1)$。减去常数 1 的两段主项都是 $h+O(1/L)$，得到式（1）。端点误差不是对每个 $r$ 分别加一个 $O(1/L)$。

**同一组系数上比较不同行。** 固定 $J_s'=J_{0s}'$。对每个 $s$ 定义
$D_s=m^{-1}\sum_i(D_{is}(J)-D_{is}(J_s'))$。把反射区间移回去，只有两端总宽 $O(\delta_i)$ 的部分改变，故

$$
 |D_s|\ll1/l,\qquad
 \sum_{s\le X^{0.002}}\frac{|D_s|^2}{s}\ll1. \tag{2}
$$

若允许每行使用自身的 $J_{is}'$，对应平方和为 $O(l^2/L^2)=o(1)$。固定区间的平方和是 $E_T$ 中若干线性组合的平方和，两者不能互换。

**移动截点的检验。** 对 $e_i^\dagger(a)=-\lambda(a)\mathbf1_{a\le X^{0.26}}$，$\lambda(a)=(-1)^{\Omega(a)}$，第一段有 $t_{sr}\le0.259$，故 $e_i^\dagger(sr)=\lambda(s)$。第二段 $t_{sr}\ge0.743$，偏差恒为零。于是 $D_s^\dagger=\lambda(s)(h+O(1/L))$，仅 $s=1$ 已违反式（1）。合计式（2）左端为 $(0.002h^2+o(1))M\to\infty$。更一般地，对每个固定截点指数 $c\in(1/4,3/4)$，取 $s=1$ 和闭包包含于 $(1/4,\min(c,1-c))$ 的正长度区间，同理排除截在 $X^c$ 的数组。

## 3. 独立估计全部尾部能量

这里给出一个有明确系数的上界，说明上界如何随尺度增长。先证两条只用非目标系数的估计，$t=t_a$。

1. 在 $B<a\le A$ 上，$0\le\bar x_a\le U(t)+o(1)$，其中 $U(t)=4/(1-t)$，$\bar x_a=m^{-1}\sum_i x_{ia}$。沿用原单项证明，对 $Z=X_i/a$ 上的素数 $q$ 筛 $aq-2$，水平 $Z^{1/2-\varepsilon}$，筛点为水平的平方根。[线性上筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)参数 2 给系数 $2/(1/2-\varepsilon)$ 乘 $\log X_i/\log Z$。固定 $\varepsilon$ 后用素数分布定理控制余项，$R_Y(a)=1$ 使额外局部因子为 $1+O(L/Y)$。再令 $\varepsilon\downarrow0$，得到上述一致上界。
2. 对每个固定 $1/2<t\le3/4$，下面两条质量估计成立。

$$
 \sum_{B<a\le X^t}\frac{\bar x_a}a\le(t+o(1))M,\qquad
 \sum_{X^t<a\le A}\frac{\bar x_a}a=(3/4-t+o(1))M. \tag{3}
$$

**第一条质量界的独立性。** 取固定 $0<\nu<\min(t-1/2,1-t)$，用[前稿式（1）](local_parity.md#1-哪些窗口可以使用)将系数上限改成 $X^t$，截断改成 $X^\nu$。模数至多 $X_iX^{\nu-t+o(1)}<X_i^{1/2-\epsilon}$，且 $q>d$。取[带符号稿的 $Q$](signed_window_correlation.md#4-用一个短除数和保留目标缺失的信号)，截在 $X^\nu$。$1-Q$ 的除数展开没有常数项，故

$$
 \sum_{1<a\le X^t}(1-Q(a))\bar e(a)/a=o(1).
$$

而 $\sum_{1<a\le X^t}Q(a)^2/a=O_\nu(1)$，由柯西和 $|\bar e|=O(1)$，带 $Q$ 的偏差和为 $O_\nu(\sqrt M)$。所以非目标系数总质量为 $tM+o(M)$，用非负性即可。整个求和从 $a>1$ 开始。

**第二条质量界。** 也可直接换序验证。若 $a>X^t$，则 $X_i/(3A)\le q\le X_i/X^t<X_i^{1/2-\epsilon}$。固定 $q$ 后在 $v=aq$ 上保留 $X^tq<v\le Aq$ 与 $I_i$ 的交集。对 $R_Y(v)$ 作原稿的相邻阶容斥，所有模数为 $q$ 乘 $X^{o(1)}$ 的小素数乘积，$q$ 是唯一的大素因子。用[带端点的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，逐模比较 $\mathbf1_{v-2\ {\rm prime}}\log(v-2)/S$ 与 1，局部因子之差为相对 $O(L/Y)$。换回 $a$ 后对 $q$ 用素数定理，即得第二式，误差还可在以实际倒数和为主项时做到 $o(1)$。

**合并。** 对 $0\le x\le U$ 及 $c\ge0$，
$(x-1)^2\le1+cx+U(U-2-c)_+$，只需检查两端。普通粗数倒数和除以 $M$，在固定正指数区间上收敛到长度。对 $0.23<t_a\le1/2$，先在式（3）取 $t>1/2$ 再令其降至 $1/2$，故可用的质量上限为 $1/2$。令 $t_0=1-e^{1/8}/2$，$c=U(t_0)-2$，则 $\int_{t_0}^{1/2}U(t)\,dt=1/2$。这段能量除以 $M$ 的上极限至多为

$$
 0.27+c/2+\int_{t_0}^{1/2}U(t)(U(t)-2-c)\,dt
 =0.27+32(1-e^{-1/8})-1 .
$$

对 $1/2<t_a\le3/4$，用 $(x-1)^2\le1+(U(t)-2)x$ 和式（3）的区间质量，得上极限至多 $\int_{1/2}^{3/4}(U(t)-1)\,dt=4\log2-1/4$。靠近 $1/2$ 的小段先用一致有界性再缩短。综上

$$
 \boxed{\limsup_{X\to\infty}\frac{E_T}{LP_Y}
 \le32(1-e^{-1/8})+4\log2-0.98<5.55269.} \tag{4}
$$

这仍为 $O((\log\log X)^2)$，无法同固定的 $2/51$ 比较。

## 4. 交换后仍能保留的稀疏偏差

令 $j=\log l,\ z=\exp(L\sqrt j/l)$。在粗系数上设

$$
 x^*_{ia}=1-\lambda(a)R_z(a).
$$

在 1 处为零。只要 $r>z$，就有 $e_i^*(sr)=\lambda(s)R_z(s)$，故交换的两段偏差相同，满足式（1）。特别地，只要在 $a\le A$ 内同时容许两种分解，被交换的两枚素数都至少为 $X^{1/4}/3>z$。下面给出实现交换的整数标记。

**短整除检验。** 对 $R_Y(d)=1$，内和正好是
$$
 -\frac{\lambda(d)R_z(d)}d
 \sum_{h\le A/d}\frac{\lambda(h)R_z(h)}h.
$$
若 $A/d\ge X^\eta$，$\eta>0$ 固定，内侧调和和为 $O_{\eta,C}(L^{-C})$。沿用[刘维尔函数消去](signed_window_correlation.md#5-短整除估计还允许多大的相关)，用 $\mu R_z=\mu*\mathbf1_{P^+\le z}$，大平方误差 $O(L/z)$。对超过 $X^{\eta/2}$ 的光滑因子改用 $\sigma=j/(2\log z)$ 作 Rankin 截断。欧拉乘积的对数为 $O(l+j\sqrt l)$，因为
$\sum_{r\le z}(r^\sigma-1)/r\le\sigma\sqrt l\sum_{r\le z}\log r/r=O(j\sqrt l)$。而 $X^{-\eta\sigma/2}=\exp(-\eta l\sqrt j/4)$，所以损失任意固定对数幂后仍可忽略。其余光滑因子用经典莫比乌斯和估计。这给出了任意固定次约数权下的短检验。

**稀疏程度。** 对固定正数 $t$，有 $\sum_{n\le X^t}R_z(n)/n=P_z tL+O(1)$，下文说明所需容斥。于是

$$
 E_T^*=\sum_{B<a\le A}\frac{R_z(a)}a
 =(0.52e^{-\gamma}+o(1))\frac{l}{\sqrt{\log l}}\longrightarrow\infty,\qquad
 \frac{E_T^*}{\sum_{B<a\le A}1/a}\sim\frac{1}{l\sqrt{\log l}} .
 \tag{5}
$$

所以即使按倒数权几乎每个系数的偏差都等于零，尾部能量仍可以无界。式（5）也表明仅得到 $o(l^2)$ 并不足够。

**为何能把试除限提高到 $z^2$。** 在 $r\le Y$ 与 $Y<r\le z^2$ 两段分别取相邻阶容斥，起始阶为 $\lfloor l^{3/2}\rfloor$ 和 $\lfloor l/j^{3/4}\rfloor$。小素数乘积上限的对数为 $O(L/\sqrt l+L/j^{1/4})=o(L)$。两段素数倒数和分别为 $O(l)$、$O(j)$。每段的阶乘尾 $(C_0\sum 1/r)^h/h!$ 均小于任意固定负对数幂，第二段的对数至多 $-c l j^{1/4}$。具体地，设两段非负指示为 $I_1,I_2$，各自截断为 $L_k\le I_k\le U_k$，则

$$
 L_1U_2+U_1L_2-U_1U_2\le I_1 I_2\le U_1 U_2.
$$

这避免直接相乘两个可能为负的下界。把容斥代入调和和，用 $\log(X^t/d)+\gamma+O(d/X^t)$，补全乘积和导数时只额外损失固定对数幂。常数项 $P_z(\gamma+\sum_{r\le z}\log r/(r-1))=O(1)$。同一截断也适用于每个素数排除至多两个余类的情形。

### 用一张整数标记表实现尾部

在[统一整数标记稿](../models/shared_integer_labels.md)的差侧，只修改 $p+2=v\in\bigcup I_i$ 且 $R_Y(v)=1$ 的整数 $p$。其余位置保持真实素性。对每个可改位置独立以概率

$$
 \rho_p=\frac{(R_z(p)-R_{z^2}(p))(1+\lambda(v)R_z(v))}
                 {(P_z-P_{z^2})\log p}
 \tag{6}
$$

标为 1。概率至多 $O(\sqrt j/l)$。新增的 $p$ 都是最小素因子在 $(z,z^2]$ 的合数。若 $v$ 是素数，则 $R_z(v)=1,\ \lambda(v)=-1$，概率为零。有正概率时，$p,v$ 都不是 3 的倍数，$v+2$ 必为 3 的倍数，故合数 $v$ 不会在别处被改为 1。这说明在选定窗口查同一张表也完全没有差 2 配对。

令 $\widetilde x$ 只对 $p$ 查表，$\widehat x$ 两端都查。对任意预筛系数 $a$，真实素数 $q\gg X^{1/4}>z^2$，故 $1+\lambda(aq)R_z(aq)=x^*_{ia}$。对 $w=z,z^2$，在素数 $q$ 上筛 $aq-2$，使用上面的分段容斥，模数为 $X^{o(1)}$，局部乘积为 $SP_w(1+O(L/Y))$。按[原稿第 3 节](../models/shared_integer_labels.md#3-为什么同一张表能实现式1)减去两项，得到 $\mathbb E\widetilde x_{ia}=x^*_{ia}+O_C(L^{-C})$。对 $a>B$，$q\ll X^{0.77+1/l}$，低于所有改动位置，所以此时 $\widehat x=\widetilde x$。在小系数上，两端都查表时不声称有同样精度。

还可保留单端的模数平均估计。对 $J_i=I_i-2$ 和标记 $\xi$，存在选择使得

$$
 \sum_{k\le X_i^{0.49}}\max_{(c,k)=1}
 \left|\sum_{\substack{p\in J_i\\p\equiv c\bmod k}}
        \xi(p)\log p-H_i/\varphi(k)\right|
 \ll_C H_i L^{-C}.
$$

具体核对如下。

* 常数部分按[原稿第 4 节](../models/shared_integer_labels.md#4-单端分布和改动规模)处理，$p$ 的筛点改为 $z,z^2$，$v$ 仍筛到 $Y$。若余类已令 $v$ 被某个 $r\le Y$ 整除，则没有改动。否则两次筛积之差除以 $P_z-P_{z^2}$ 后，单位长度主项为 $\varphi(k)^{-1}\prod_{2<r\le Y,\ r\nmid k}(1-1/(r-1))$ 乘 $1+O(L/Y)$，与被删素数相同。这里 $r=2$ 的位置只要求 $p$ 为奇数。
* 带符号部分中 $R_Y(v)R_z(v)=R_z(v)$。在 $v$ 上筛到 $z$，在 $p$ 上筛到 $z$ 或 $z^2$。对 $1+\lambda(v)$ 和 1 分别夹逼后相减。所有新增模数合并后至多为 $X_i^{0.49}X^{o(1)}<X_i^{0.495}$，分拆及余类选择数由固定次约数幂控制。用 [Shao 文首的刘维尔函数分布估计](https://msp.org/ant/2017/11-4/ant-v11-n4-p06-p.pdf#page=3)，非既约类提出公因子 $g$ 后对长度 $X_i/g$ 使用完全乘性，剩余模数仍至多 $(X_i/g)^{0.495}$。按 $g$ 求和只损失对数因子。分段容斥的尾项足以支付归一化和全部权重。
* 以上给出期望。对每行每个系数的计数及每个模数余类的标记和，套用原稿的 Hoeffding 界。每个和的 $n$ 个候选位置独立，权重 $O(L^2)$，超过 $L^3\sqrt n$ 的偏差概率至多 $2e^{-cL^2}$。事件数为 $X^{O(1)}$。同时选定后，系数误差 $\ll L^3\sqrt{a/H_i}$，模数误差合计 $\ll L^3\sqrt{H_iX_i^{0.49}}$，均可忽略。因此在尾部有 $\widehat x_{ia}=x^*_{ia}+O_C(L^{-C})$，式（5）仍成立。

这个构造保留了精确的整数乘积、跨窗口共用标记、尾部 $q$ 的真实素性和单端分布。新增标记能通过任意预先固定的 $Y^b$ 试除，但过不了 $p^\theta$ 的试除，$\theta>0$ 任意固定。它不满足真实 $p$ 的素性，也不满足[固定幂次试除稿](rough_window_transfer.md)的假设。它只限制依赖上述较弱输入的论证。

## 5. 将必要下限传到固定幂次预筛后的系数

本节回到真实素数。用 $W=X^{1/K}$，不再使用第 4 节的 $z$。$K$ 是充分大的固定整数，先让 $X\to\infty$，再考察 $K\to\infty$。定义

$$
 E_{T,K}=\sum_{\substack{B<a\le A\\R_W(a)=1}}\frac{\bar e(a)^2}{a}.
$$

这批系数按倒数权在原尾部中占比趋于零，每个系数至多有 $\lfloor0.75K\rfloor$ 个素因子。得到以下两个方向的估计，其中 $C_*=32(1-e^{-1/8})+4\log2-0.98$。

* 在前段行全部缺少目标的无界尺度序列上，
$$
 \liminf_{K\to\infty}\ \liminf_{X\to\infty} E_{T,K}\ \ge\ \frac{2}{51}. \tag{7}
$$

* 不假设目标缺失，有
$$
 \limsup_{K\to\infty}\ \limsup_{X\to\infty}\frac{E_{T,K}}K
 \le e^{-\gamma} C_* . \tag{8}
$$

因而对任意固定 $c<2/51$，先取充分大的固定 $K$，只需在无界尺度上将 $E_{T,K}$ 独立压到 $c+o(1)$。这里的 $K$ 不能在取完 $X$ 的样本后根据数据挑选。式（8）给出固定 $K$ 下的常数界，其大小还远不足够。

### 5.1 一对短除数权

对任意固定 $0<\rho<0.01$，在 $R_Y(a)=1$ 上构造 $V^-\le R_W\le V^+$，二者都是常数系数为 1、支持于 $d\le X^\rho$ 的除数和。记 $\epsilon_K=\exp(-c_\rho K\log K)$，下文允许缩小 $c_\rho>0$。关键是

$$
 \sum_{\substack{a\le A\\R_Y(a)=1}}\frac{V^+(a)-V^-(a)}a
 \ll_\rho \epsilon_K . \tag{9}
$$

把 $(Y,W]$ 内素数按 $(W^{2^{-j-1}},W^{2^{-j}}]$ 分块，$j\ge0$，末块截在 $Y$。每块的素数倒数和一致有界。块内取偶数阶 $h_j=2\lfloor \rho K/16\rfloor+2j$ 的容斥上界 $U_j$ 和下一阶的下界 $D_j$。取
$$
 V^+=\prod_j U_j,\qquad
 V^-=V^+-\sum_j(U_j-D_j)\prod_{k\ne j}U_k .
$$
由非负上界和逐块相减得夹逼。每项所需除数的对数至多
$\log W\sum_j(h_j+1)2^{-j}\le\rho L$，充分大 $K$ 时成立。各块互素，上界展开系数绝对值至多 1。

为证式（9），对非负差把 $a$ 放宽为由 $(Y,A]$ 素数组成的任意整数。倒数权总和为 $P_Y/P_A\ll LP_Y$，归一后各素数的整除事件独立，概率为 $1/r$。每块过筛概率 $p_j$ 有正的统一下界，且
$$
 0\le\mathbb E U_j-p_j\le\mathbb E(U_j-D_j)
 \le C^{h_j+1}/(h_j+1)!.
$$
因此 $\mathbb E V^+=(P_W/P_Y)(1+O_\rho(\epsilon_K))$，期望差 $\ll_\rho(P_W/P_Y)\epsilon_K$。乘回总和只多 $O(LP_W)=O(K)$，吸收到指数中。这一步若粗略付出 $LP_Y$ 而不保留 $P_W/P_Y$，固定 $K$ 时就得不到式（9）。

**调和和。** 记 $V^+(a)=\sum_{d\mid a}v_d$。对 $X^{2\rho}\le T\le A$，在 $R_Y=1$ 上把 $R_W$ 换为 $V^+$，代入[原粗数调和和](signed_window_correlation.md#4-用一个短除数和保留目标缺失的信号)，有
$$
 \sum_{\substack{n\le T\\R_W(n)=1}}\frac1n
 =P_W\log T+C_{X,K,\rho}+O_\rho(\epsilon_K)+o_X(1),
 \qquad C_{X,K,\rho}=O_\rho(1). \tag{10}
$$
这里 $o_X(1)$ 允许依赖固定的 $K,\rho$。斜率来自 $P_Y\sum v_d/d=P_Y\mathbb E V^+$，相对误差乘 $O(K)$ 仍可吸收。常数项来自原常数乘 $\mathbb E V^+$，以及 $-P_Y\sum v_d\log d/d$。后者按 $\log d$ 所在块求和。该块去符号后的带对数和至多
$\prod_{r\ {\rm in\ block}}(1+1/r)\sum_{r\ {\rm in\ block}}\log r/r$，其余块仍保留乘积均值，至多 $O(P_W/P_Y)$。总计 $O(P_W\log W)=O(1)$。原调和和余项可取任意负对数幂，因为 $T/d\ge X^\rho$。常数项不随 $T$ 改变。

### 5.2 下限的传递

固定 $0<\eta<0.01$，设 $b=0.23+\eta,\ u=0.25-\eta,\ w=u-b$，取 $0<\rho<\eta/4$。在[上稿第 3 节](local_parity.md#3-用一段除数消去小系数)的 $G_1$ 中，把正交展开的粗数要求从 $R_Y$ 改为 $R_W$，所得权记作 $G$。以下两式中误差按 $X$ 先趋于无穷、$K$ 后趋于无穷理解，$\eta,\rho$ 固定。

$$
 \sum_{\substack{1<a\le B\\R_W(a)=1}}\frac{|G(a)|}{a}=o(1),\qquad
 \sum_{\substack{B<a\le A\\R_W(a)=1}}\frac{G(a)^2}{a}
 =\frac{0.75-(b+u)/2}{w}+o(1). \tag{11}
$$

核对如下。正交和的归一化因子为 $P_W Lw+O_\rho(\epsilon_K)+o_X(1)$，由式（10）两端相减得到。含平方和与给定 $d$ 不互素的额外误差至多 $L^{O(1)}/W$。故展开 $G$ 的除数系数一致为 $O_\eta(1)$，在 $d\le B$、$R_W(d)=1$ 时为 $\mu(d)+O_{\eta,\rho}(\epsilon_K)+o_X(1)$，因为下端 $X^b/d\ge X^\eta$。对所有 $a\le A$ 都有 $|G(a)|\ll_\eta 2^{0.75K}$，即使 $a$ 含小素因子也成立，因为仅计算大于 $W$ 的素因子。这足以吸收小段误差，包括小段平方和。

二阶矩沿用[上稿式（2）的逐素数恒等式](local_parity.md#3-用一段除数消去小系数)。平方展开的模数 $k\le X^{2u}$，所以式（10）可用于 $T=A/k$。去符号后系数的倒数和至多 $O_\eta(\prod_{W<r\le A}(1+3/r))=O_\eta(K^3)$，故绝对误差可吸收。常数项除以归一化因子后为 $O_{\eta,\rho}(1/K)$。对数矩的交叉项把素数下端 $Y$ 改成 $W$ 后，内和误差为 $O(\log W+1+L/W)$，除以 $L$ 为 $O(1/K)+o_X(1)$。对 $n$ 的归一化对数均值用式（10）分部求和，仍为 $(b+u)/2+o(1)$。于是完整二阶矩为 $1+(0.75-(b+u)/2)/w+o(1)$，扣掉 $G(1)^2$ 和小段即得式（11）。

用 $G_Y$ 表示上稿原来的 $G_1$。$V^+G-G_Y$ 的常数系数为零，模数至多 $X^{u+\rho}$，系数由固定次约数幂控制。所以[短检验式（1）](local_parity.md#1-哪些窗口可以使用)能直接用于这一差，求和全程只用 $a>1$。由式（9）和 $G$ 的一致界可将 $V^+$ 换回 $R_W$。在目标全缺时沿用上稿的必要条件，得到

$$
 \sum_{\substack{B<a\le A\\R_W(a)=1}}\frac{G(a)\bar e(a)}a
 =\sum_{1<a\le A}\frac{G_Y(a)\bar e(a)}a+o(1)=1+o(1).
$$

柯西与式（11）给出下限。最后令 $\eta\downarrow0$，得式（7）。这一步只传递缺失假设的后果，不参与上界。

### 5.3 对稀疏系数的独立上界

取固定 $1/2<t\le3/4$，选择 $0<\rho<\min(0.01,t-1/2,1-t)$。记 $V_K^+$ 为式（9）的上界，再取一个只依赖 $\rho$ 的充分大固定整数 $K_0<K$。在系数上限 $X^t$ 下，$V_K^+-V_{K_0}^+$ 的常数项为零，所有模数至多 $X^\rho$。因此对差使用第 3 节的短整除检验，再按式（9）换回两个预筛指示，得到

$$
 \sum_{\substack{1<a\le X^t\\R_W(a)=1}}\frac{\bar e(a)}a
 =\sum_{\substack{1<a\le X^t\\R_{X^{1/K_0}}(a)=1}}\frac{\bar e(a)}a
   +O_\rho(1)+o_X(1)=O_t(1)+o_X(1).
$$

最后一步只用了 $|\bar e|=O(1)$ 和 $P_{X^{1/K_0}}/P_A=O(K_0)$。这里没有使用目标缺失或目标计数。由式（10），上方各固定指数端点的 $\bar x$ 质量为 $tLP_W+O_t(1)+o_X(1)$。两端相减得到区间质量，对下端 $B$ 只用非负性。因此在先取 $X$ 极限、后取 $K$ 极限时，第 3 节的两项质量界及普通倒数和分布仍成立，单位换成 $LP_W\sim e^{-\gamma}K$。先固定有限分割，取这两层极限后再加密分割并让最低分点降至 $1/2$，重复式（4）的积分就得到式（8）。

第 4 节的数组并未被这次缩小系数集合排除。对固定 $K$ 最终 $W>z$，保留的每个系数都满足 $R_z(a)=1$，在该数组上 $E_{T,K}^*/K$ 的两层极限为 $0.52e^{-\gamma}$。因而还需要使用能区分真实素数与合数标记的输入。

## 6. 到哪里停止

式（1）排除了在换位后突然截断的偏差。式（6）的偏差由 $v$ 决定，所有分解都同意，换位差可以很小。对这种在换位下保持不变的部分，仍缺真实 $p$ 的独立二阶控制。继续把尾部一次和补齐再扣回目标，不能提供这个控制。

[有限脚本](../../checks/check_factor_swap.py)在两个倍增窗口、四个 $s$ 下核对 5,559 个有序素因子分解及换位权重，另查稀疏数组的整除恒等式、候选标记支撑、分块容斥与式（4）的数值界。样本只核对有限运算。
