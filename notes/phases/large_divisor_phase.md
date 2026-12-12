# 式（11）续算 · 大约数与两个大素因子的贡献

> [项目首页](../../README.md) · [研究总纲](../../RESEARCH.md)　后续见[大素因子审计](large_prime_audit.md)。第 5 节的增长阶数反例允许首端合数，不能据此断言真素数上不可能。

2026 年 12 月 12 日 · [前稿](phase_split.md) · [反例所用的整除估计](../models/joint_obstruction.md) · [有限核对](../../checks/check_large_divisor_phase.py)

## 1. 结论

继续检验真实素数 $k-2$ 上的 $\operatorname{Cov}_A(\sigma,\tau)=o(1)$。这次得到了一个带对数权的联合估计，**完整协方差仍未证**。以下为可复核的推导草稿，未经过同行或形式化复核。

沿用前稿的 $I=(X/2,X]$、$L=\log X$、$\ell=\log L$、$U=\ell^3$、$B=\log U$、$V=128B$、$P=X/L$，以及筛点
$$
w=e^{\sqrt L/2},\qquad y=X^{1/U},\qquad z=X^{1/V}.
$$
令 $R_t(k)=\mathbf1_{P^-(k)>t}$，$A(k)=\mathbf1_{k-2\ {\rm prime}}\log(k-2)$，
$M(k)=R_w(k-2)\prod_{p\le w}(1-1/p)^{-1}$，$A^\sharp=M(1+\mu R_y)$。
写
$$
\langle f\rangle_F=\sum_{k\in I}F(k)\mu^2(k)R_y(k)f(k),\qquad
W=\frac X2\prod_{2<p\le y}(1-1/(p-1))\asymp PU.
$$
下文 $F=A,M,A^\sharp$，每种权总量都为 $W+O_N(XL^{-N})$。在计数支撑上分解
$$
S=\{p\mid k:y<p\le z\},\quad m=\prod_{p\in S}p,\quad n=k/m,\quad
\sigma=(-1)^{|S|},\quad b=\omega(n),\quad \tau=(-1)^b .
$$
空积为 1，字母 $p,q$ 表示素数。取
$$
h=\lceil16B/\log B\rceil,\quad
\theta=\tfrac12-(2h+4)/V,\quad D=X^\theta .
$$
均指充分大的 $X$，故 $\theta\to1/2$ 且 $z<D$。令
$$
H_D=\sum_{q\mid n,\ q>D}\frac{\log q}{L},\qquad J_D=\sum_{q\mid n,\ q>D}1 .
$$
在真实素数权上，
$$
\boxed{\langle\sigma H_D\rangle_A=o(P),\qquad
\langle H_D\rangle_A=(1-\theta+1/U)W+o(P).} \tag{1}
$$
换到严格的 $\sqrt X$ 界线，有 $\langle\sigma H_{\sqrt X}\rangle_A=o(W)$ 及 $\langle H_{\sqrt X}\rangle_A\sim W/2$。此时每个整数最多有一枚这样的素因子。

定义
$$
T_j(F)=\left\langle\sigma
\sum_{\substack{d\mid n,\ d>D\\ \omega(d)=j}}
\frac{(-2)^j\log d}{2\log n}\right\rangle_F ,
$$
$n=1$ 时内和定义为零。得到
$$
\boxed{
\langle\sigma\tau\rangle_F=\sum_{j\ge2}T_j(F)+o(P),\qquad
T_2(F)=2\langle\sigma J_D\rangle_F+o(P).} \tag{2}
$$
这里 $j$ 数的是**所选约数** $d$ 的素因子个数，不能将 $T_2$ 解读为只数 $k$ 是半素数的情形。式（1）不能直接消去式（2）中无对数权的 $J_D$。

第 5 节进一步证明，反例 $A^\sharp$ 同时满足式（1）和 $\sum_{j\le\lfloor0.03\log V\rfloor}|T_j(A^\sharp)|=o(W)$，但其余各层之和为 $(1+o(1))W$。因此只把两因子层改好，仍无法依靠这些条件推出完整抵消。该反例允许 $k-2$ 为合数。

## 2. 在接近平方根的约数上保留中间段信息

记 $\mathcal D=\{d\le D:\mu^2(d)=1,\ P^-(d)>z\}$，包含 1。设随机集合 $\mathcal S$ 在 $(y,z]$ 中独立地按概率 $1/(p-1)$ 选取素数。对每个 $d$ 可分别选择任意 $|g_d|\le1$。有
$$
\sum_{d\in\mathcal D}2^{\omega(d)}
\left|\langle\mathbf1_{d\mid n} g_d(S)\rangle_F
-\frac{W}{\varphi(d)}\mathbb E g_d(\mathcal S)\right|\ll W U^{-9}. \tag{3}
$$
[Ford 的移位素数小因子分布定理](https://arxiv.org/html/2408.03803v2#S1.SS2)提供相关背景。因为这里先筛掉了一个大范围的小素因子，还要对 $d$ 加权求和，下面直接证明所用版本。

按 $X^{1/(2^{i+1}V)}<p\le X^{1/(2^iV)}$ 分带，与 $(y,z]$ 取交，直到非空带用完。第 $i$ 带取 $h_i=h+i$。带数 $O(B)$，每一带的 $\lambda_i=\sum 1/(p-1)\le1$ 最终一致成立。每带选 $|T_i|\le h_i$ 个素数，令 $t$ 为全部所选素数的乘积。则
$$
t\le X^{\sum_{i\ge0}(h+i)2^{-i}/V}=X^{(2h+2)/V},\qquad
dt\le X^{1/2-2/V}.
$$
因此[前稿 §2.1](phase_split.md)的整除估计可同时用于 $dt$。具体地，
$$
\sum_{d,T_0,T_1,\ldots}\left|
\langle\mathbf1_{dt\mid k}\rangle_F-\frac{W}{\varphi(dt)}\right|\ll_N XL^{-N}. \tag{4}
$$
核对余量如下。

* $d,t$ 按素因子范围唯一分开。对 $R_y$ 以 $\lceil C\ell\rceil$ 及相邻阶截断，额外模数 $e\le X^{O_C(\ell/U)}\le X^{1/V}$，$dte$ 仍唯一分解。对 $A$ 用[素数 Bombieri–Vinogradov 定理 17.1](https://kskedlaya.org/ant/chap-bombieri.html)，$X^{1/2-1/V}$ 小于所需的 $\sqrt X/L^{C'}$。高次素数幂的合计损失 $O(X^{1-1/V}L^2)$ 足够小。粗筛后的平方因子损失至多 $O(LX2^U/y)$。
* $M$ 侧按前稿同时预筛 $k-2$，取整损失 $X^{1/2+o(1)}$，$1/(dt)$ 换成 $1/\varphi(dt)$ 的相对误差 $O(U/y)$。两侧相邻截断的主项差在求和后至多 $O(X\sqrt L\,U(C_1\ell)^{\lceil C\ell\rceil}/\lceil C\ell\rceil!)$，所用 $\sum_{dt}1/\varphi(dt)\ll U$ 来自欧拉乘积。可按 $N$ 选择 $C$。
* $A^\sharp-M$ 的贡献在此为 $\sum_{dt\mid k,\ k\in I}M(k)\mu(k)R_y(k)$。用[联合稿 §3](../models/joint_obstruction.md)对所有 $dt\le X^{1/2}$ 的绝对值和估计即可。

在第 $i$ 带，把实际集合 $S_i$ 上的单位点质量近似为有符号测度
$$
\nu_i=\sum_{T\subseteq S_i,\ |T|<h_i}\ \sum_{Q\subseteq T}(-1)^{|T|-|Q|}\delta_Q.
$$
由子集反演，若 $|S_i|<h_i$ 则精确。否则按[前稿 §2.2](phase_split.md)，差的总变差范数至多
$e_i=(1+3^{h_i})\binom{|S_i|}{h_i}$。展开各带的张量积，误差范数至多 $\prod_i(1+e_i)-1$。截断项和这个非负误差上界都只使用式（4）的子集。并入 $2^{\omega(d)}$ 后最大系数为 $\exp(O(B^2+V))=L^{o(1)}$。因此可按式（4）把截断项和误差上界都转移至独立模型。

模型中各带独立，$\mathbb E e_i\le(1+3^{h_i})/h_i!$，于是
$$
\prod_i(1+\mathbb E e_i)-1\ll(3e/h)^h=U^{-16+o(1)},\qquad
\sum_{d\in\mathcal D}\frac{2^{\omega(d)}}{\varphi(d)}
\le\prod_{z<p\le X}(1+2/(p-1))\ll V^2.
$$
合并给出（3）。按带截断使留给 $d$ 的指数趋向 $1/2$，单一固定截断在此处会占用固定比例的指数。

## 3. 带符号的估计和对数标记

写 $s=\log m/L$，在模型中用相同函数作用于 $\mathcal S$。设 $f(s)=1/(1-\min(s,1/2))$，$\rho=\prod_{y<p\le z}(1-2/(p-1))\asymp(V/U)^2$。由独立性及 $\sum_{p\le z}(\log p)/p\ll\log z$，
$$
\mathbb E e^{32Bs}\ll 1,\qquad
0\le\mathbb E(\sigma e^{vs})=
\prod_{y<p\le z}\left(1-\frac{1+p^{v/L}}{p-1}\right)\le\rho\quad(0\le v\le8B).
$$
第一个估计用 $32B/V=1/4$。特别地，$\Pr(s>1/2)\ll U^{-16}$。在 $s\le1/2$ 上用 $\int_0^{8B}e^{-v}e^{vs}\,dv$ 近似 $f(s)$，误差至多 $2U^{-4}$。在 $s>1/2$ 上，积分的期望贡献至多 $O(U^{-12})$，由 $e^{vs}\le e^{32Bs}e^{-12B}$ 得到。因此 $|\mathbb E(\sigma f(s))|\ll\rho+U^{-4}$。代入（3）可得
$$
\sum_{d\in\mathcal D}2^{\omega(d)}
\left|\langle\mathbf1_{d\mid n}\sigma g(s)\rangle_F\right|
\ll W(V^2\rho+U^{-9})=o(P),\qquad g=1,f. \tag{5}
$$
另有 $\langle\mathbf1_{s>1/2}\rangle_F\ll WU^{-9}$。模型中的 $\mathbb E(\sigma s)=-\rho\sum_{y<p\le z}(\log p)/(L(p-3))\ll\rho/V$，这里及下文对带符号量用绝对值理解。对真实支撑 $s\le1$，在（3）用 $\min(s,1)$ 即可，模型超出 1 的尾由指数矩控制。

现在利用平方自由性，
$$
H_D=\frac{\log k}L-s-\sum_{z<q\le D,\ q\mid n}\frac{\log q}L.
$$
首项为 $1+O(1/L)$，末项逐素数用（5）。去掉符号时，$s$ 和末项合计由（3）给出 $W\sum_{y<p\le D}(\log p)/(L(p-1))+O(WU^{-9})$，这里须**补回筛点下界的影响**。由 Mertens 公式，该和为 $W(\theta-1/U)+O(W/L)$。因此准确的无符号主项为
$$
\langle H_D\rangle_F=(1-\theta+1/U)W+o(P).
$$

为换到 $\sqrt X$，只须估计含 $D<q\le\sqrt X$ 的总量。若 $q$ 最大，写 $k=rq$，则 $\sqrt X/2<r\le X/D$。由[前稿 §3](phase_split.md)的二线性式上筛，每个 $r$ 的量 $\ll P/r$。此段 $y$ 粗数的倒数和 $\ll U(1/2-\theta+1/L)$，对每个二进区间用 $R_y$ 的相邻截断即可。若另有更大素因子 $q'$，写 $k=rqq'$，对 $q'$ 同样上筛，所得 $\ll P/(rq)$。所有 $y$ 粗数 $r\le X$ 的倒数和 $\ll U$，而 $\sum_{D<q\le\sqrt X}1/q=o(1)$。两种情况合计 $o(W)$，对 $M$ 也成立，且 $A^\sharp\le2M$。所以换界线时只保留 $o(W)$ 精度。

## 4. 哪些约数确实可以消去

对 $n>1$ 及 $1\le j\le b$，每个素因子被选入 $\binom{b-1}{j-1}$ 个约数，故
$$
\sum_{d\mid n,\ \omega(d)=j}\log d=\binom{b-1}{j-1}\log n,
\qquad
\sum_{d\mid n}\frac{(-2)^{\omega(d)}\log d}{2\log n}
=-(1-2)^{b-1}=\tau . \tag{6}
$$
$n=1$ 在 $s>1/2$ 的尾部。所有 $d\le D$ 项的带符号总量是 $o(P)$，因为 $s\le1/2$ 时 $L/\log n=f(s)+O(1/L)$，可用（5）。误差核对如下。每个 $k$ 的绝对系数和至多 $3^b\le3^V=L^{o(1)}$，足以吸收 $1/L$。对于 $s>1/2$ 则用（3）取 $g_d=\mathbf1_{s>1/2}$，得到这一尾部的 $d\le D$ 加权总量 $\ll W(V^2 U^{-16}+U^{-9})$。原系数中的 $\log d/\log n\le1$，故没有小分母损失。该证明也适用于只取某些指定的 $j$。

由（6），全体 $j=1$ 项之和对应 $-\sigma\mathbf1_{n>1}$，带权总量 $o(P)$，故 $T_1(F)=o(P)$。全体 $j=2$ 项对应 $2\sigma(b-1)\mathbf1_{n>1}$。再用（5）去掉 $b$ 中 $q\le D$ 的项和常数项，即得（2）。

可量化无对数权的损失。由 $H_D\le J_D\le H_D/\theta$ 和式（1），两种 $\sigma$ 各自的 $H_D$ 质量都是 $(1-\theta+1/U)W/2+o(P)$，故
$$
|\langle\sigma J_D\rangle_A|\le(1/4+o(1))W,\quad |T_2(A)|\le(1/2+o(1))W .
$$
这只给出常数上界。不能对 $\sum_{j\ge3}T_j$ 逐层取绝对值后假设仍有抵消。

## 5. 反例中一整段增长阶数也能同时抵消

比只检验 $T_2$ 更强的结果如下。令 $K_*=\lfloor0.03\log V\rfloor$。对 $F=M,A^\sharp$，
$$
\boxed{\displaystyle
\sum_{1\le j\le K_*}|T_j(F)|=o(W).} \tag{7}
$$
因此任意固定的前若干层都通过检验。这里的阶数增长很慢，以下给出常数和证明，避免从逐个固定阶数的估计直接换成增长阶数。

### 5.1 模型的带符号生成函数

令 $\eta_1(r)=(-1)^{\#\{p\mid r:y<p\le z\}}$，$\eta_2(r)=(-1)^{\#\{p\mid r:p>z\}}$，且 $b(r)=\#\{p\mid r:p>z\}$。对 $i=1,2$ 及复数 $|u|\le0.01$ 考察
$$
G_i(u)=\left\langle\mathbf1_{b\ge1}\eta_i(k)(1+u)^{b-1}\right\rangle_M .
$$
我们将证
$$
\sup_{|u|\le0.01}|G_i(u)|\ll W V^{-1/5}. \tag{8}
$$
本节仅在 $M$ 权上计算。关键是固定余因子 $r$ 后，可对最大素因子 $q$ 单独做预筛。换成 $A$ 时要同时知道 $q$ 与 $rq-2$ 的素性，此步不能照搬。

取 $s_0=(\log V)^{-2}$，$k=rq$，其中 $q$ 最大，$Y=X/r$，$a=\log Y/L$。先舍去 $a<s_0$。此时最大素因子 $q<X^{s_0}$，由[前稿 §3–4](phase_split.md)中取 $t=1.01$ 的分块估计，该部分绝对贡献
$$
\ll W V^{0.01}\!\!\sum_{s=1,1/2,\ldots,\ s<2s_0}\!s^{-2}e^{-1/s}
\ll W V^{0.01}e^{-1/(4s_0)}.
$$
这里 $s$ 为分块上端指数。剩下的 $q>Y/2>z$，故 $b-1=b(r)$。以下所有 $r$ 均平方自由且 $y$ 粗。记
$$
c_i(r)=\eta_i(r)(1+u)^{b(r)},\quad
C(r)=1.01^{b(r)},\qquad
\sum_{P^+(r)\le X}\frac{C(r)}r\ll U V^{0.01}
$$
末式由欧拉乘积给出，约定 $P^+(1)=1$。

对 $a\ge s_0$ 一致有
$$
\sum_{Y/2<q\le Y}M(rq)=
\left(C_2+O(1/\log Y+1/w)\right)\frac{Y}{\log Y},
\quad C_2=\prod_{p>2}(1-1/(p-1)^2).
$$
事实上 $r$ 与预筛素数互素。2 的归一化因子为 2，奇素数 $p\le w$ 排除 $q\equiv2/r\bmod p$，在素数上给出因子 $1-1/(p-1)$。乘回归一化后为 $1-1/(p-1)^2$。以 $\lceil C_0\ell\rceil$ 及相邻阶截断，模数 $w^{O(\ell)}=Y^{o(1)}$，由式（4）所用的平均分布定理，连同预筛归一化和截断尾仍可取得任意固定负对数幂误差。先对 $q$ 用对数权，再以 $\log q=\log Y+O(1)$ 去权。截断欧拉乘积的尾为 $O(1/w)$。

将 $P^+(r)<q$ 换成 $P^+(r)\le Y$，仅在存在 $p\mid r$ 且 $Y/2<p\le Y$ 时可能有差。写 $r=vp$，则 $X/2<vp^2\le X$，每个 $v$ 对应的 $p$ 位于比值至多 $\sqrt2$ 的区间且 $p>X^{s_0}/2$，倒数和 $\ll1/(s_0L)$。用上式对完整 $q$ 区间的上界，连同去权误差合计 $\ll W V^{0.01}(1/(s_0^2 L)+1/(s_0 w))$。因此除已列误差外，$G_i$ 等于
$$
\epsilon_i C_2 P\sum_{P^+(r)\le X}\frac{c_i(r)}r
\frac{\mathbf1_{a\ge s_0,\ P^+(r)\le X^a}}a ,
\qquad \epsilon_1=1,\quad\epsilon_2=-1 .
$$
指示不成立时整个分式取零。

### 5.2 解开乘积限制并保留符号

令 $Z=X^{1/\sqrt V}$，$\delta=V^{-1/4}$。分解 $r=lv$，$l$ 只含 $(y,Z]$ 的素因子，$v$ 只含 $(Z,X]$ 的素因子。写 $t=\log l/L$，$a'=1-\log v/L$，则 $a=a'-t$。由于 $1/\sqrt V<s_0$，在 $a\ge s_0$ 时，最大因子的限制只涉及 $v$ 和 $a$。

把分式中的 $a$ 换为 $a'$，并把 $P^+(r)$ 换为 $P^+(v)$。在乘上 $P$ 之前，误差至多
$$
\ll U V^{0.01}\left(\frac{1}{\delta\sqrt V\,s_0}+\frac{\delta}{s_0^2}\right). 
$$
逐项核对如下。

1. 对 $t>\delta$，用 $\sum_r C(r)t/r\ll UV^{0.01}/\sqrt V$。这是先标记 $p\mid l$，再用 $\sum_{p\le Z}(\log p)/p\ll\log Z$ 的结果。两个分式各至多 $1/s_0$。
2. $t\le\delta$ 且两个指示都为 1 时，倒数改变至多 $\delta/s_0^2$。
3. 当 $s_0\le a'\le s_0+\delta$ 时，$\log v/L\ge1/2$。用 $1\le2\sum_{p\mid v}\log p/L$，固定 $v/p$ 后，允许的 $p$ 所在区间的对数宽度至多 $\delta L$，故 $\sum (\log p)/(pL)\ll\delta+1/L$。先求 $p$ 的和，再对剩下的因子按正权求和，边界质量 $\ll UV^{0.01}\delta$。
4. 另一个边界为 $p=P^+(v)$ 且 $a'-\delta\le\log p/L\le a'$，$a'\ge s_0$。固定 $v/p$ 后，$X^{1-\delta}\le(v/p)p^2\le X$，且 $p\ge X^{s_0-\delta}$。按第 3 项的对数和界，此处 $\sum1/p\ll\delta/s_0$。再计分母至多 $1/s_0$。

换完后 $l$ 完全独立。其带符号乘积与对应正权乘积之比的模至多
$$
\prod_{y<p\le Z}\frac{|1+c_i(p)/p|}{1+C(p)/p}
\ll\exp\left(-1.9\sum_{y<p\le Z,\ \eta_i(p)=-1}1/p\right).
$$
对于负号素数，$\operatorname{Re}c_i(p)\le-0.99$，逐项取对数的二阶误差和 $O(1/y)$，故常数 1.9 足够。两种负号素数的倒数和分别为 $\log(U/V)+o(1)$、$\frac12\log V+o(1)$。所以该比值 $\ll V^{-0.95}$。剩下的主项至多 $O(W V^{0.01-0.95}/s_0)$。上一段的边界误差至多 $O(WV^{-0.24}(\log V)^4)$。连同第 5.1 节的误差，这就证明了（8）。

### 5.3 从生成函数回到增长阶数

由式（6），对全体 $d$ 求和时第 $j$ 层等于 $(-2)^j/2$ 乘 $G_1(u)$ 的 $u^{j-1}$ 系数，权为 $M$。对 $A^\sharp$ 则取 $G_1+G_2$，因为 $\sigma(1+\mu)=\sigma+\tau$。用半径 $0.01$ 的 Cauchy 系数界，
$$
\sum_{1\le j\le K_*}\left|\text{全体约数的第 }j\text{ 层}\right|
\ll W V^{-1/5}200^{K_*}=o(W),
\qquad 0.03\log 200<0.2 .
$$
第 4 节对低约数的论证在不同 $d$ 之间已经取了绝对值，故删掉 $d\le D$ 对各层的绝对误差之和仍为 $o(P)$。这就得到（7）。

最后，$\langle\sigma\tau\rangle_{A^\sharp}=\langle\mu\rangle_M+\langle1\rangle_M=(1+o(1))W$，这里用[前稿 §5 的模型内 Möbius 估计](phase_split.md)。由（2）和（7），
$$
\boxed{\displaystyle \sum_{j>K_*}T_j(A^\sharp)=(1+o(1))W.} \tag{9}
$$
所以即便对增长至 $K_*$ 的各层同时得到绝对值和的节省，模型仍可保留全部主阶偏差。没有证明 $0.03$ 为临界常数，也没有推断真实素数会出现同样偏差。


## 6. 检验与取舍

运行 `python checks/check_large_divisor_phase.py`。使用 $y=5,z=31,D=\lfloor\sqrt X/2\rfloor$ 的有限参数，程序逐项检查多带截断的总变差界、式（6）各层系数、有限欧拉乘积、生成函数系数、对数分解，以及带全部有限修正项的两因子等式。下列值按本窗口实际 $W_A$ 归一化，保留六位小数。

| $X$ | 样本数 | $n=1$ | $d\le D$ | $d>D,j=1$ | $d>D,j\ge2$ | 完整符号 |
|---:|---:|---:|---:|---:|---:|---:|
| $10^5$ | 1574 | 0.001889 | −0.012506 | −0.336690 | 0.346481 | −0.000826 |
| $10^6$ | 13046 | −0.000151 | −0.022769 | −0.276333 | 0.289323 | −0.009930 |
| $10^7$ | 111965 | 0 | −0.068166 | −0.239455 | 0.308029 | 0.000408 |

每行前四项相加等于最后一项，舍入有误差。固定筛点时各项无需满足渐近式中的大小关系。实验仅核验代数和代码，无法验证无穷尺度的估计。

**下一步的取舍。** 若目标只是判别协方差是否趋零，式（2）将其化成
$$
2\langle\sigma J_D\rangle_A+\sum_{j\ge3}T_j(A)=o(W).
$$
式（9）表明只攻第一项不能排除现有反例。优先检验能利用 $k-2$ 真素性、同时涉及多层的估计。具体可检验第 5.1 节固定 $r$ 后的素数和，对不同 $r$ 作带符号平均时，能否控制远离 $u=0$ 的生成函数值。单独将右侧整体命名为新估计，并没有降低难度。即便得到 $o(W)$，距离真孪生下界所要求的 $P$ 尺度以及其他复相位仍有差距。

