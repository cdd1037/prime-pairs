# 差 2 的半素数超额能被抵消多少

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [筛权及真因子和](twin_proper_divisors.md) · [常数核验](../../../checks/check_composite_pairs.py)

**研究推导，待独立复核。** 在真实差 2 上，合并两行后可把 $D_\mu/V$ 的下界从约 $-11.56$ 提到 $-7.588$，仍远低于充分门槛 $-0.365$。在放松差 2 的对照里，补偿项可以抵消约 93.56% 的半素数超额，同时素数配对权重为零。

## 1. 两行在同一个位置相消

沿用[前稿第 1 节](twin_proper_divisors.md#1-哪些位置需要扣减)的窗口 $X/2<m\le X-2$、$n=m+2$，写 $H=X/2-2,\ S=\mathfrak S(2),\ V=HS/L^2$。记 $G$ 为 $n=rsq$，其中 $z<r\le y<s<q$ 均素。这里再去掉 $s=q$，两行都只计待筛端平方自由的情形。所删非零项涉及大于 $Y$ 的素数平方，按前稿估计共 $o(V)$。

写 $U_P=\sum_{m\ {\rm prime}}w_P(n)$，$U_G=\sum_{n\in G}(-w_G(m))$，故 $U=U_P-U_G$。将偶数个素因子的负权绝对值按行写成 $Q=Q_P+Q_G$。另记

* $N_G$ 为 $m$ 素且 $n\in G$ 的位置数。
* $\mathcal L_P$ 为 $P$ 行中 $n\notin G$ 且 $n$ 是奇数个素因子的合数时的 $-w_P(n)$ 之和。
* $\mathcal L_G$ 为 $G$ 行中 $m$ 是奇数个素因子的合数时的 $-w_G(m)$ 之和。

两项损失均非负。事实上 $w_P(n)>0$ 时，$n$ 的素因子都大于 $z$，至多一个不超过 $y$，至多两个大于 $y$。因此有正权的奇数层只含素数和 $G$，权分别为 $1,1/2$。在 $N_G$ 的每个位置还有 $w_G(m)=-1/2$。逐项得
$$
 U_P=T+N_G/2+B-Q_P-\mathcal L_P,\qquad
 U_G=N_G/2+Q_G+\mathcal L_G .
$$
扣除两式，代入[前稿的独立对照](twin_proper_divisors.md#3-用独立计数检查旧门槛) $B_0-Q_0=U/2+o(V)$，得
$$
 \boxed{(B-B_0)+(Q_0-Q)=U/2+\mathcal L_P+\mathcal L_G-T+o(V).} \tag{1}
$$
所以直接假设左边比 $U/2$ 小一个固定正比例的 $V$，已经要求 $T$ 超过两项损失之和。要独立估计左边，可以先保留 $N_G/2+Q_G$，只上估 $\mathcal L_P$。

## 2. 给剩余损失换位上筛

在整个右端区间 $X/2+2<n\le X$ 上定义非负权
$$
 \psi(n)=\mu^2(n)\left(\mathbf1_{n\ {\rm prime}}+
 \tfrac12\mathbf1_{n\in G}-\tfrac{1-\mu(n)}2w_P(n)\right).
$$
由第 1 节，$\mathcal L_P=\sum_{m\ {\rm prime}}\psi(m+2)$。用前稿第 3 节对 $P$ 行的普通权比较和带符号和估计，以及 $\#G=(I+o(1))H/L$，有
$$
 \frac SL\sum_n\psi(n)=(1+I/2)V-U_P/2+o(V). \tag{2}
$$

**平均分布。** 对固定 $0<\epsilon<1/4,\ A>0$，取 $D=X^{1/2-\epsilon}$。下面验证
$$
 \sum_{\substack{k\le D\\2\nmid k}}
 \left|\sum_{n\equiv2\bmod k}\psi(n)
   -\frac1{\varphi(k)}\sum_n\psi(n)\right|\ll_{\epsilon,A}XL^{-A}. \tag{3}
$$
素数用 [Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)，$G$ 用[乘积分盒及大筛](../../core/mixed_terms.md#3-过筛合数的平均分布与短项)，先按 $r,s,q$ 的各自区间分盒，后两因子对称除以 2 并删去重复。大平方的误差仍可忽略，因为实际项每个 $n$ 至多被计 $\tau(n-2)$ 次，主项乘 $\sum_{k\le D}1/\varphi(k)\ll L^2$。对 $O(X/Y)$ 个例外用柯西和固定次约数矩界即可。

**普通权。** 写 $w_P(n)=R(n)\sum_{d\mid n}a_P(d)$，[系数](twin_sifted_composites.md#4-只留下一个单向上界)满足 $|a_P(d)|\le1,\ d\le E,\ P^-(d)>Y$。对 $R$ 用 $j=\lfloor l^{3/2}\rfloor$ 和 $j+1$ 阶容斥，按系数正负分别夹住。中国剩余定理给出每个 $(k,d)=1$ 的密度
$$
 \frac1{kd}\prod_{\substack{p\le Y\\p\nmid k}}(1-1/p).
$$
取整总误差 $\ll DEY^{j+1}=o(XL^{-A})$，容斥尾在对 $k,d$ 作调和求和后至多 $XL^{O(1)}(O(l))^j/j!$。将乘积补齐并将 $1/k$ 换成 $1/\varphi(k)$，大于 $Y$ 的素因子只带来 $O(L/Y)$ 相对误差。补入 $(d,k)>1$ 的项，每个 $k$ 的 $\sum 1/d$ 损失至多 $O(L^2/Y)$。与 $k=1$ 的总量比较即得所需界。

**带符号权。** 令 $f=\mu R$。除大平方误差外，$\mu(n)w_P(n)=\sum_{dh=n}a_P(d)\mu(d)f(h)$。以下证明余类和本身在对模数取绝对值再求和后为 $O_A(XL^{-A})$，取 $k=1$ 也控制了式（3）的主项。

* $d=1$ 时用 $f=\mu*\mathbf1_{P^+\le Y}$。光滑因子 $b\le X^\epsilon$ 时，在长度 $\asymp X/b$ 上用[莫比乌斯函数的 Bombieri–Vinogradov 估计](https://arxiv.org/pdf/1607.01814#page=1)，目标余类为 $2b^{-1}\bmod k$，不互素时无项。此时 $D/\sqrt{X/b}\le X^{-\epsilon/2}$，足以支付 $\sum 1/b\ll L$。其余 $b$ 的倒数和由前稿第 3 节的光滑数估计至多 $e^{-\epsilon l^2}L^{O(1)}$。有这种因子的整数共至多 $Xe^{-\epsilon l^2}L^{O(1)}$ 个，用约数矩界支付分解数和模数重数。
* $d>1$ 时 $d>Y,\ h\gg X^{1-\theta}$。按公比 $1+L^{-C}$ 分盒，跨越端点的盒子落在总长 $O(XL^{-C})$ 的区间内，用 $\tau(n)\tau(n-2)$ 的二次矩吸收。对完整盒子展开特征，写模数为导子乘余因子。固定余因子，在两变量上保留与它互素的限制。[乘法大筛的同一计算](../../core/mixed_terms.md#3-过筛合数的平均分布与短项)给导子 $\asymp F$ 的界 $O(X/F+X/\sqrt Y+F\sqrt X)$，另乘余因子欧拉函数的倒数。先取 $C$ 足够大，再对 $F>L^B$ 取 $B$ 足够大，可支付全部对数幂。
* 导子 $\le L^B$（含主特征）时，在 $h$ 上用上面的光滑卷积。若盒子尺度为 $M$，$b\le X^{1/10}$ 时对 $\mu$ 用小模数估计，得到任意精度的 $O_{A'}(ML^{-A'})$，较大 $b$ 用同样的光滑尾界。因 $f$ 已排除小素因子，另删去与余因子不互素的项至多损失 $O(ML/Y)$。小导子特征数及余因子的加权求和只增加固定对数幂。于是式（3）成立。

**上筛结果。** 对 $n-2$ 用[一维线性上筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，$n$ 在支撑上为奇数，奇素数的密度为 $1/(p-1)$。筛到 $\sqrt D$，参数为 2。筛积为 $(1+o(1))Se^{-\gamma}/\log\sqrt D$，乘上 $F(2)=e^\gamma$ 后为 $(4/(1-2\epsilon)+o(1))S/L$。先令 $X\to\infty$，再令 $\epsilon\downarrow0$，由式（2）得
$$
 \mathcal L_P\le 4\big((1+I/2)V-U_P/2\big)+o(V).
$$
因此只需 $U_P$ 的下界。用[前稿第 2 节](twin_proper_divisors.md#2-保留筛函数的积分修正)未扣除 $G$ 行时的系数 $c_P$，有
$$
 B-Q+T+N_G/2+Q_G=U_P+\mathcal L_P\le(4+2I-c_P+o(1))V\le(3.794+o(1))V,
$$
$$
 \boxed{D_\mu\ge -7.588V+2T+N_G+2Q_G+o(V).} \tag{4}
$$
把式（4）代回 $2T\ge 2U+D_\mu+o(V)$，两侧的 $2T$ 正好消掉。只用非负性和 $U/V\ge0.186+o(1)$，两笔偏差之和除以 $V$ 的上界为 $3.794-0.093+o(1)=3.701+o(1)$。前稿给出正下界所需的一组充分条件把这个和的平均压到 $0.09+o(1)$。

## 3. 对照中可以抵消多少

为计算比例，需要把普通主项的下界补成等式。沿用前稿的 $s,J,I$，记
$$
 c_P=\frac{2\log(s-1)-\log\frac{\theta-a}{a(3\theta-1)}-2J}{\theta},
 \qquad c=c_P-I/\theta.
$$
则 $U_P/V=c_P+o(1),\ U_G/V=I/\theta+o(1)$。

**反向夹逼。** 对每个水平 $X^\beta$、筛点 $X^\alpha$ 的基本筛权，记其除数系数为 $\lambda^\pm_d$。由前稿的独立对照，需计算
$$
 L\prod_{p\le Y}(1-1/p)\sum_d\lambda^\pm_d/d .
$$
取辅助区间 $M/2<k\le M,\ M=X^{\beta+\delta}$，$\delta>0$ 固定且充分小。令 $\lambda(k)=(-1)^{\Omega(k)}$。下筛用非负权 $R(k)(1+\lambda(k))$，上筛用 $R(k)(1-\lambda(k))$。筛权除数和乘此权后取区间平均，再乘 $L$，两种情况下都得到对应的上式加 $o(1)$。普通部分如第 2 节容斥，取整误差为 $X^{\beta+o(1)}$。符号部分用完全乘性，除去 $d$ 后长度至少为常数倍的 $X^\delta$，$\lambda R$ 与 $\mu R$ 只差大平方，前稿的光滑卷积估计可取任意对数精度。

下筛不超过真正过筛的偶数层质量，上筛不小于真正过筛的奇数层质量。令 $t=(\beta+\delta)/\alpha$，由[粗糙数分层积分](twin_composite_bound.md#1-对真实整数能推出多少)，两种质量乘 $L$ 后分别为
$$
 \frac{2(K_2(t)+K_4(t))}{\beta+\delta}+o(1),\qquad
 \frac{2(K_1(t)+K_3(t))}{\beta+\delta}+o(1).
$$
这里 $1<t<5$，$K_1(t)=1$，$K_j(t)=0$ 若 $t<j$，否则 $K_j(t)=\int_{j-1}^{t-1}K_{j-1}(v)\,dv/v$（$j\ge2$）。所以括号内分别为 $\widehat f(t),\widehat F(t)$。令 $\delta\downarrow0$ 即得与前稿上下界相反的不等式。三种 $(\beta,\alpha)$ 为 $(\theta,a),(\theta-u,a),(\theta,\theta/2)$，$a\le u\le1/3$。参数落在固定紧区间，分层积分连续，端点变动可用有限网格夹逼，故对标记素数一致。代回前稿积分即得上述等式。

**零配对对照。** 在独立对照的每一行，把待筛端 $v$ 的质量再乘 $1+\lambda(v)$。由同一光滑卷积估计，$d\le E$ 的预筛整除计数相对独立对照的变化，按模数取绝对值后合计仍为 $o(V)$。但奇数层全消失，偶数层加倍。两行分别计权，另一端不再要求真实的素性或三因子分解，因而不能把这个对照当成真实差 2 的反例。

用星号标记此对照。母样本中待筛端为素数的权重现在为零，$B_*=2B_0,\ Q_*=2Q_0$。由 $B_0/V=b_*+o(1),\ 2b_*=\log18$，得到
$$
 \frac{Q_*-Q_0}{B_*-B_0}=1-\frac c{\log18}+o(1),\qquad
 \frac{D_{\mu,*}}V=-2c+o(1).
$$
[有理数校验](../../../checks/check_composite_pairs.py)对 $I$ 用中点下和与梯形上和，对 $J$ 逐因子向两侧放宽，得 $0.186078<c<0.186365$。故抵消比例的极限在 93.55% 与 93.57% 之间。若保持 $B=2B_0$，要使 $D_\mu/V\ge-0.365-o(1)$，同一比例至少须为 $1-(0.365-c)/\log18-o(1)$，极限下界超过 93.80%。

**止损判断。** 暂停单独提高单端整除统计精度或追求高抵消比例。重开时需要能利用 $n=m+2$ 排除上述奇偶偏差的估计，且不能在代回式（1）时把需要证明的孪生对下界当成输入。

## 4. 有限核对

固定 $Y=2$，逐个位置按[筛权的递减素因子条件](twin_sifted_composites.md#4-只留下一个单向上界)枚举。与前稿表格相比，$G$ 行另去掉了 $s=q$ 的位置，因此 $Q$ 略有变化。

| $X$ | $T$ | $N_G$ | $U_P$ | $U_G$ | $B$ | $Q_P$ | $Q_G$ | $\mathcal L_P$ | $\mathcal L_G$ | $B-Q$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100000 | 519 | 122 | 866.5 | 181 | 637 | 182.5 | 97.5 | 168 | 22.5 | 357 |
| 1000000 | 3604 | 1394 | 7093 | 2035 | 4734.5 | 1212 | 1000 | 730.5 | 338 | 2522.5 |

两行都满足 $B-Q=U_P-U_G+\mathcal L_P+\mathcal L_G-T$。枚举只核对分解，常数校验只核对积分界和比例，均不验证渐近估计。
