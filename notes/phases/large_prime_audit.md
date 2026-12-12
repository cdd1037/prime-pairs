# 超过平方根的素因子能否检出完整奇偶偏差

[项目首页](../../README.md) · [研究总纲](../../RESEARCH.md) · [前稿](large_divisor_phase.md) · [核验程序](../../checks/check_large_prime_audit.py)　2026 年 12 月 12 日

**审计结论。** 这项估计可以检测某些主阶奇偶偏差。它在真实素数上仍未证。两段配平权已经能通过原定的 $o(W)$ 门槛。再引入一个中心化的素因子计数后，可让同一非负替代权在原窗口内精确通过这项检验和全部 $t\le y$ 的 Möbius 总差检验，同时删去第二端全部素数。该权允许首端为合数。以下是内部推导，未经过独立同行或形式化复核。

## 1. 原目标检验的到底是哪部分

令 $I=(X/2,X]$，$L=\log X$，$U=(\log L)^3$，$P=X/L$，$w=\exp(\sqrt L/2)$，$y=X^{1/U}$，$R_t(k)=\mathbf1_{P^-(k)>t}$，$P^-(1)=\infty$。用 $\Lambda_{\mathbb P}$ 表示只在素数处非零的对数权。记
$$
A(k)=\Lambda_{\mathbb P}(k-2),\quad M(k)=R_w(k-2)\prod_{p\le w}(1-1/p)^{-1},\quad
W=\frac X2\prod_{2<p\le y}(1-1/(p-1))\sim e^{-\gamma}C_2PU,
$$
其中 $C_2=\prod_{p>2}(1-1/(p-1)^2)$。取 $H_Q(k)=\sum_{q\mid k,\ q>Q,\ q\ {\rm prime}}\log q/L$，$H=H_{\sqrt X}$。定义
$$
\mathcal E_Q(F)=\sum_{r<X/Q}\mu(r)R_y(r)
 \sum_{\substack{q>Q,\ q\ {\rm prime}\\rq\in I}}
 \frac{\log q}{L}(F-M)(rq),\qquad
D_t(F)=\sum_I (F-M)\mu R_t.
$$
原目标为 $\mathcal E_{\sqrt X}(A)=o(W)$。对 $Q\ge\sqrt X$，每个 $k$ 最多有一个这样的 $q$，且 $q>r$。所以有精确恒等式
$$
\boxed{\mathcal E_Q(F)=-\sum_I(F-M)(k)\mu(k)R_y(k)H_Q(k).} \tag{1}
$$
余因子上的符号为 $\mu(r)=-\mu(k)$，不是前稿只数中间带的符号 $\sigma$。

**预筛模型的带符号项可消去。** 对任意固定 $N>0$，$\sum_I M\mu R_y H\ll_N XL^{-N}$。在平方自由处写
$$
H_Q(k)=\log k/L-\sum_{p\mid k,\ y<p\le Q}\log p/L \qquad(R_y(k)=1). \tag{2}
$$
第一项对[联合稿 §3](../models/joint_obstruction.md)的子区间界作偏和，第二项用同节对 $d=p\le\sqrt X$ 的绝对值和界，详见[补证](../models/joint_obstruction_review.md)。非平方自由项的 $\mu$ 为零。

按[前稿 §3](large_divisor_phase.md)，$\sum_I A\mu^2R_y H=(1/2+o(1))W$。故原目标等价于 $\mu(k)=+1,-1$ 两组分别有 $(1/4+o(1))W$ 的 $H$ 加权质量。即使成立，用 $0\le H\le1$ 直接处理 $1-H$ 也只给
$$
\left|\sum_I A\mu R_y\right|\le(1/2+o(1))W.
$$
这是有意义的部分抵消，尚未给出完整协方差趋零。前稿 $A^\sharp=M(1+\mu R_y)$ 的响应确为 $-(1/2+o(1))W$。

**真孪生位置的精度。** $r=1$ 是唯一直接计入真孪生的位置。真实权和模型权在这里各为 $O(P)$，见[两条线性式上筛](hughes_window.md)及第 4 节。因此即使只在真素数支撑上将 $A$ 改成 $A\mathbf1_{k\ {\rm composite}}$，两者的测试值也只差 $o(W)$。此观察只比较这一项，不声称删点保留全部其他输入。

## 2. 可以精确通过测试的非负替代权

### 2.1 两段配平的实际误差

取 $t_1=y^4$。设 $S(t)=\sum_I M\mu^2R_t$，$\mathbb E_t$ 表示按该权归一化的平均。令 $S_0=S(y)$、$S_1=S(t_1)$、$S_m=S_0-S_1$，用 $\mathbb E_m$ 记按 $M\mu^2(R_y-R_{t_1})$ 归一化的平均。由[两段引理](../models/joint_obstruction.md)，$S_0\sim W$，$S_1/S_0\to1/4$，$c=S_1/S_m\to1/3$。旧权为
$$
B_0=M(1+\mu h_0),\quad h_0=R_{t_1}-c(R_y-R_{t_1}).
$$

固定 $0<\epsilon<1/2$。下列平均在 $\sqrt X\le Q\le X^{1-\epsilon}$，$t=y,t_1$ 上一致，任意固定 $N>0$ 均可。令 $\bar l=(2/X)\int_{X/2}^X(\log u)/L\,du$。用式（2）得
$$
\mathbb E_t H_Q=\bar l-\sum_{t<p\le Q}\frac{\log p}{pL}+O_{\epsilon,N}(L^{-N}). \tag{3}
$$
式（2）在 $R_t=1$ 时下限可升到 $t$。素数 $p>t$ 在预筛中未受限制，故用 $1/p$。下文给出求和误差的依据。由 Mertens 公式，
$$
\mathbb E_{t_1}H_Q-\mathbb E_yH_Q=\frac{3}{U}+O(1/L).
$$
将 $S_1=cS_m$ 代入式（1）可得
$$
-\mathcal E_Q(B_0)=c S_0(\mathbb E_{t_1}H_Q-\mathbb E_y H_Q)
\sim W/U\sim e^{-\gamma}C_2P. \tag{4}
$$
因此旧模型已通过 $o(W)$，却未通过 $o(P)$。仅用前稿 $o(W)$ 的换界误差无法推出式（4）。

### 2.2 用一段额外的素因子修正

取 $\beta=U^{-1/3}$，$\mathcal J=(X^\beta,X^{2\beta}]$ 中只取素数。令 $J(k)=\sum_{p\in\mathcal J,\ p\mid k}1$，$J_c=J-\mathbb E_m J$。充分大时 $t_1<X^\beta<X^{2\beta}<\sqrt X$。有
$$
\mathbb E_m(J_c H_Q)
=-\sum_{p\in\mathcal J}\frac{\log p}{L}\frac1p(1-1/p)
+O_{\epsilon,N}(L^{-N})
=-\beta+O(1/L). \tag{5}
$$

**式（3）及（5）的余项。** 对 $t=y,t_1$ 分别在整数 $k$ 上同时展开 $k-2$ 和 $k$ 的禁类，按[两段引理](../models/joint_obstruction.md)作相邻 Bonferroni 截断至 $\lceil C\log L\rceil$ 及相邻阶。另加 $d\mid k$，其中 $d=1$、单个大于 $t$ 的素数，或两个这样的素数之最小公倍数，其中一枚在 $\mathcal J$，另一枚至多 $Q$。主项乘 $1/d$，附 $\log k/L$ 时再乘 $\bar l$，由偏和得相同量级的取整界。

每个 $d$ 的截断取整代价至多 $X^{o(1)}$，所用标记组合总数至多 $X^{1-\epsilon+2\beta}+O(X^{1-\epsilon})$，总取整误差有固定幂节省。相邻主项尾乘上 $\sum 1/d$ 至多多出对数幂，增大 $C$ 即可。粗筛后删去含平方因子的整数，在所有标记求和中损失至多 $O(\sqrt L\,U^2 X/y)$，因为每个整数至多有 $U$ 个不同的大素因子。对 $S_m$ 用两次展开相减，$S_m\asymp W$。故求和后归一化误差可做到任意固定负对数幂。

于是 $J$ 与 $\log k/L$ 的协方差可忽略。$J$ 与式（2）中另一枚素因子的整除指示之间，异素数的主项独立，同一素数的协方差为 $1/p-1/p^2$。这就给出式（5），负号来自式（2）。

**取精确系数。** 写 $K=\sum_I M\mu^2 h_0 H$，取
$$
\lambda=-\frac{K}{S_m\,\mathbb E_m(J_c H)},\qquad
h_*=h_0+\lambda(R_y-R_{t_1})J_c,\qquad
B_*=M(1+\mu h_*).
$$
由式（4）（5），$\lambda\sim4/(3U\beta)$，$|J_c|\le 1/\beta$，故在中间段 $h_*=-c+O(U^{-1/3})$，最终严格落在 $(-1,1)$。深段 $h_*=1$，其余位置为 0。由此得到
$$
\boxed{0\le B_*\le2M,\quad B_*(k)=0\ (k\ {\rm prime}),\quad
 D_t(B_*)=0\ (1\le t\le y),\quad \mathcal E_{\sqrt X}(B_*)=0.} \tag{6}
$$
前一个零差来自 $J_c$ 的精确中心化，后一个来自 $\lambda$ 的定义。两者对同一权成立，均未取极限。式（3）（5）中与 $Q$ 有关的公共项已消去，所以同一权还满足
$$
\sup_{\sqrt X\le Q\le X^{1-\epsilon}}|\mathcal E_Q(B_*)|\ll_{\epsilon,N}XL^{-N}.
$$
这不包括 $Q$ 紧贴 $X$ 的区间。

**还保留哪些输入。** 对固定 $\theta<1$，$B_*-M$ 在 $d\mid k,\ d\le X^\theta$ 上的整除误差绝对值之和仍有任意对数节省。新项只需在[联合稿 §3](../models/joint_obstruction.md)的 $\mu R_t$ 测试中将 $d$ 换为 $[d,p]\le X^{\theta+2\beta}$。非平方自由模数给零，平方自由的合并模数最多对应 $2\omega([d,p])\ll L$ 种原标记，用固定水平 $(1+\theta)/2$ 即够。对 $M$ 本身按原稿预筛，奇模数主项为 $X/(2\varphi(d))$。未在此处把旧稿的全频率或抽样结论移植给 $B_*$。

## 3. 真实素数的双线性估计能走到哪里

### 3.1 核对直接可用的输入

* [Hughes v1 定理 3 与推论 10](https://arxiv.org/html/2612.15815v1#S1)。令 $f_0=\mu R_y$，用完全乘法函数 $g$ 在 $p\le\sqrt X$ 取 1，在 $\sqrt X<p\le X$ 取 $1-\log p/L$，更大的素数取 1。则在 $I$ 上 $f_0-f_0g=\mu R_yH$。两项均可用定理 3，两个端点相减所得误差 $O_\eta(XL^{-1/2+\eta})$，除以 $W$ 后上界量级为 $L^{1/2+\eta}/U$，不趋零。推论 10 的筛点范围 $\log Z_0\le L^{1/2-2\eta}$ 不含 $\log y=L/U$。固定 $\eta$ 的结论不能令 $\eta$ 任意随 $X$ 变化。
* [Li v2 定理 1.3 式（11）至（15）](https://arxiv.org/html/2611.29075v2#S1.SS3)。若把两个变量取成 $r,q$，原定理处理的是 $rq$ 在可分解模数上的同余误差。即使序列条件和参数范围都满足，也需要另一步从同余约束恢复 $\Lambda_{\mathbb P}(rq-2)$，此前的[筛法应用](../sieve/switch_band.md)只给了上界。
* [Lü–Wang–Wu v2 命题 2.1](https://arxiv.org/html/2610.20242v2#S2)可用来核对下面的 Vaughan 恒等式。该文定理 2 在全部移位素数上给出的符号频率，没有这里的粗筛和大素因子选择。仅用总量 $o(X)$ 的对数权误差推不出 $o(W)$。

这里只检查所列版本的直接用法。没有证明其他双线性办法行不通。

### 3.2 消去短项后剩余的精确问题

令 $\delta=U^{-1/2}$，$T=X^{\delta/4}$，$\mathcal R=(X^\delta,X^{1/2-\delta}]$，$\Delta=A-M$。则
$$
\boxed{\displaystyle
\mathcal E_{\sqrt X}(A)=
\frac1L\sum_{r\in\mathcal R}\mu(r)R_y(r)
\sum_{\substack{u,b>T\\rub\in I}}
\alpha_T(u)\Lambda(b)\Delta(rub)+o(W),
\quad \alpha_T(u)=\sum_{a\mid u,\ a>T}\mu(a).} \tag{7}
$$
这里 $\Lambda$ 包含素数幂。该归约只用经典输入。

1. **两端余因子。** 对 $r\le\sqrt X$、$\mu^2(r)R_y(r)=1$，由[前稿所用的两线性式上筛](hughes_window.md)及模型预筛，固定 $r$ 的真实权和模型权合计 $\ll P/r$，包含 $r=1$。在小端用 $\prod_{y<p\le X^\delta}(1+1/p)\ll\delta U$，大端用粗筛相邻截断后按二进区间求倒数和，得 $\ll(\delta L+1)/\log y$。两端合计 $O(\delta W)$。在 $\mathcal R$ 内 $rq\in I$ 已强制 $q>\sqrt X$。把 $q$ 的素数对数权换为 $\Lambda$ 的总代价 $\ll X^{3/4}L^2$，由逐 $r$ 计数高次幂得到。
2. **精确展开。** 对 $m>T$，
$$
\Lambda(m)=
\sum_{a\mid m,\ a\le T}\mu(a)\log(m/a)
-\sum_{\substack{ab\mid m\\a,b\le T}}\mu(a)\Lambda(b)
+\sum_{\substack{ub=m\\u,b>T}}\alpha_T(u)\Lambda(b).
$$
这是 $\log=\mathbf1*\Lambda$ 与 $\mu*\mathbf1=\mathbf1_{n=1}$ 的直接结果。
3. **短项。** 合并模数 $d=ra$ 或 $rab$，均 $\le X^{1/2-\delta/2}$。偶模数无贡献。对奇模数记 $E_d=\sup_{J\subset I}|\sum_{k\in J,\ d\mid k}\Delta(k)|$，$J$ 为区间。对 $A$ 在余类 $-2$ 用 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)及[基础报告 §3.1](../archive/twin_prime_research.md#31-所用的平均算术级数估计)的网格法。此处 $\delta$ 虽趋零，$X^{\delta/2}$ 仍超过任意固定对数幂，逐模素数幂误差合计 $\ll X^{1-\delta/2}L^2$。$M$ 侧直接截断预筛，主项为区间长除以 $\varphi(d)$，相对误差 $O(L/w)$，总取整误差至多 $X^{1/2+o(1)}$。故 $\sum_d E_d\ll_N XL^{-N}$ 对任意固定 $N$ 成立。
4. **重数。** 归一化对数因子有界且总变差有界，偏和后合并代价 $\ll\sum_d d_3(d) E_d$。由 $E_d\ll XL/d$、$d_3(d)^2\le d_9(d)$ 和 Cauchy 不等式，此和 $\le(\sum E_d)^{1/2}(XL\sum_{d\le X}d_9(d)/d)^{1/2}$，仍可取得任意对数节省。这就证明（7）。

如果要把长项整理成双线性形式，可合并 $s=ru$，令
$$
\beta_X(s)=\sum_{\substack{r\mid s,\ r\in\mathcal R\\s/r>T}}
\mu(r)R_y(r)\alpha_T(s/r).
$$
所缺的输入为 $\sum_{sb\in I,\ b>T}\beta_X(s)\Lambda(b)\Delta(sb)=o(XU)$。这是式（7）移去 $1/L$ 后的精度。归约缩小了变量范围，没有证明该估计。长项系数与[基础报告式（1.2）](../archive/twin_prime_research.md)不同，不能直接代回原主问题。

## 4. 什么时候会暗中要求孪生下界

把 $\mathcal E_{\sqrt X}$ 的外和限于 $r\le y^2$，记作 $\mathcal E_{\rm edge}$。有贡献的 $r$ 只能是 1 或 $(y,y^2]$ 内的素数。令 $T_A$ 为 $r=1$ 的真实加权计数，$S_A$ 为后一段真实加权计数，二者均使用 $\log q/L$ 以及 $A(rq)$，均非负。则
$$
\boxed{\mathcal E_{\rm edge}(A)=T_A-S_A-C_2(1-\log2)P+o(P).} \tag{8}
$$
对模型用[大约数稿 §5.1](large_divisor_phase.md#51-模型的带符号生成函数)的素数预筛，$Y=X/r$，将 $\log q/L$ 留在和内，每行等于 $(C_2+o(1))P/r$，在本范围一致。再用 $\sum_{y<p\le y^2}1/p=\log2+o(1)$ 即得。

于是若在无界尺度独立证明 $\mathcal E_{\rm edge}(A)=o(P)$，便有 $T_A\ge(C_2(1-\log2)+o(1))P$，已经给出真孪生正下界。对每个 $r$ 都假定双素数渐近更是在 $r=1$ 直接包含所求结果。另一方面，式（7）完全允许舍去这个区间，故它不需要预先知道孪生下界。两项要求的难度不能按求和长度判断。

## 5. 核验与取舍

运行 `python checks/check_large_prime_audit.py`。程序用整数乘积逐个核对 2393 个 Vaughan 恒等式，独立按 $r,q$ 和 $k$ 枚举式（1）及小端的两类贡献，核对式（2），并检查两项配平与非负性。配平部分把 $M$ 在支撑上的常数统一除掉，取 $X=10^6$、标记带 $(t_1,\sqrt X]$。这些参数只检验代数，不处于上述渐近选参制度。

| $(w,y,t_1)$ | 中间段 $h_*$ 范围 | 两个零差的数值残差 | 非负性及上界 |
|---|---|---|---|
| $(2,2,31)$ | $[-0.920196,0.598120]$ | 均小于 $10^{-8}$ | 通过 |
| $(2,3,107)$ | $[-0.981941,1.060028]$ | 均小于 $10^{-8}$ | 失败，保留为反向测试 |

**取舍。** 不再将原测试单独列为通向孪生素数的首选条件。若目的在于证明真实粗筛移位素数上的部分奇偶抵消，仍可研究式（7）的带符号长项。若目的在于推回真孪生正性，须说明如何控制式（7）舍去的低阶质量，或直接回到基础报告的有符号正余量。
