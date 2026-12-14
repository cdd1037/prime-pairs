# 相隔窗口的带符号相关和

> [研究状态](../archive/README.md#筛法与窗口路线) · 保留短除数消去与奇偶数组检验。只用相同输入压低相关和的路线已暂停。

[研究总纲](../../RESEARCH.md) · [上稿的窗口与正偏差](repeated_coefficients.md) · [有限校验](../../checks/check_product_lines.py)

**研究推导，待独立复核。** 用一行的计数预测另一行，可以消去由 $1<d\le X^{0.22}$ 的整除指示组成、系数受约数幂控制的线性项。消去后仍有一项大系数相关和。若所有目标行都缺失，它至少为 $11/32-o(1)$。本文未得到与之矛盾的上界。第 5 节给出一个所有短整除估计都成立、目标仍为零的系数数组。

## 1. 改用带符号的偏差

沿用[上稿第 1 节](repeated_coefficients.md#1-共用系数分开窗口)的 $m,I_i,X_i,H_i,S$。差侧 $p=aq-2$，按倍增尺度分行。和侧 $p=N-aq$，将同一偶数 $N=X$ 的中央窗口等分。仍令 $p=t+\sigma aq$，
$$
 x_{ia}=\frac{a}{H_i S}\sum_{\substack{aq\in I_i\\ q,p\ {\rm prime}}}\log q\log p,
 \qquad e_i(a)=x_{ia}-1,\qquad \bar x_1=\frac1m\sum_i x_{i1}.
$$
保留 $A=X^{3/4}$，改用更小的预筛点 $Y$ 和新的行间隔。令
$$
 L=\log X,\quad l=\log L,\quad Y=\exp(L/l^2),\quad
 R(a)=\mathbf1_{P^-(a)>Y},\quad D=X^{11/50},\quad
 \mathcal A=\{1\le a\le A:R(a)=1\}.
$$
约定 $R(1)=1$。下式计有序行对，偏差保留正负号，不是上稿正部乘积 $P$。
$$
 \mathcal C=\frac1{m^2}\sum_{|i-j|\ge m/l^3}
      \sum_{\substack{a\in\mathcal A\\a>1}}\frac{e_i(a)e_j(a)}a .
$$
差侧保留的两行尺度比至少为 $\exp(L/(20l^3))$，和侧相距至少 $(1-o(1))N/(3l^3)$。本稿的必要条件为
$$
 \boxed{\mathcal C\ \ge\ \frac{11}{32}(1-\bar x_1)^2-o(1).} \tag{1}
$$
例如独立证明 $\mathcal C\le1/3+o(1)$，就能推出 $\bar x_1\ge1-\sqrt{32/33}-o(1)>0$。差侧需要沿无界尺度成立，和侧需要对每个充分大的偶数成立并另核实有限范围。

## 2. 哪些上一行的信息能被消去

对每个固定 $B,C>0$，一致于行号 $j$ 及所用目标，有
$$
 \sum_{\substack{d\le D\\R(d)=1}}\tau(d)^B
 \left|\sum_{\substack{a\in\mathcal A\\d\mid a}}\frac{e_j(a)}a\right|
 \ll_{B,C} L^{-C}. \tag{2}
$$
$d=1$ 的内和包含目标项 $a=1$，$d>1$ 时完全不含它。以下给出比上稿行总和更精细的误差核对。

**素数权和整数权的差。** 写 $v=aq,\ p=t+\sigma v$，在 $I_j$ 上令
$$
 b(v)=\mathbf1_{p\ {\rm prime}}\frac{\log p}{S}-1,\qquad
 Q_j=X_j/A.
$$
对 $R(k)=1,\ k\le DQ_j$，令 $E(k)$ 为 $I_j$ 内任意子区间上 $\sum_{k\mid v}R(v)b(v)$ 的绝对值上确界。由[预筛的相邻阶容斥](composite_weight_floor.md#1-两个窗口与三项普通估计)可得任意固定 $B',C'>0$ 下
$$
 \sum_k\tau(k)^{B'} E(k)\ll_{B',C'} H_j L^{-C'}. \tag{3}
$$
具体地，令 $P_Y=\prod_{r\le Y}(1-1/r)$，乘积取素数。对 $R(v)$ 取 $h=\lfloor l^{3/2}\rfloor$ 和 $h+1$ 阶容斥，分别夹住两项非负权。总模数
$$
 DQ_jY^{h+1}= X_j X^{-53/100+o(1)}
 \le X_j^{52/105+o(1)}.
$$
因为 $X_j\le X^{21/20}$，指数严格小于 $1/2$。模数的大小素因子拆分唯一。对素数权用[带端点最大值的 Bombieri–Vinogradov 定理](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)，允许合数模数和素数幂模数。用柯西、单模数平凡界和固定次约数矩支付 $\tau(k)^{B'}$。整数权只需取整。容斥尾至多损失固定对数幂乘 $(O(l))^h/h!$，可取任意对数精度，足以支付 $X_j/H_j\ll L$。

若 $(k,t)=1$，两种单位长度主项分别是
$$
 \frac1{S\varphi(k)}\prod_{\substack{r\le Y\\r\nmid t}}(1-1/(r-1))
 =\frac{P_Y}k(1+O(L/Y)),\qquad \frac{P_Y}k .
$$
若 $(k,t)>1$ 则素数项为零，整数主项按 $k$ 求和只损失 $L^{O_{B'}(1)}/Y$，因为要含有一个整除 $t$ 的大于 $Y$ 的素因子。这就得到式（3）。

**保留移动端点。** 对 $a\le A$，素数定理给出 $\sum_{aq\in I_j,\ q\ {\rm prime}}\log q=H_j/a+O_C(H_j/(aL^C))$，因为 $X_j/a\ge X^{1/4}$。用此式替换 $e_j$ 中的 1，可以任意提高起始对数精度。对 $d\le D$ 写成
$$
 H_j\sum_{\substack{a\in\mathcal A\\d\mid a}}\frac{e_j(a)}a
 =\sum_{\substack{v\in I_j\\ d\mid v}} R(v)b(v)
     \sum_{\substack{q\mid v,\ q\ {\rm prime}\\q\ge v/A}}\log q
   +\text{素数定理误差}.
$$
因 $q\ge X^{1/4}/3>D$，$d\mid v$ 等价于 $d\mid v/q$。在 $R(v)=1$ 时内和等于
$$
 \log v-\sum_{\substack{Y<r\le Q_j,\ r\ {\rm prime}\\r\mid v,\ v>Ar}}\log r
       -\sum_{\substack{r^\nu\mid v,\ r\ {\rm prime}\\\nu\ge2}}\log r .
$$
第一项用式（3）和分部求和。第二项仍在一个子区间，模数为 $[d,r]$，给定模数后 $d$ 只能是它本身或除去一个素因子的结果，重数由约数幂控制。第三项仅涉及大于 $Y$ 的素因子平方，位置数 $O(X_j/Y)$，用柯西和约数矩支付全部权重。得式（2）。把 $v/A$ 直接换成 $Q_j$ 会损失本节需要的精度。

## 3. 只留下大系数上的余项

对 $d\le D,\ R(d)=1$，取
$$
 c_i(d)=\sum_{\substack{b\mid d\\ b>1}}\mu(d/b)e_i(b),\qquad
 F_i(a)=\sum_{\substack{d\mid a\\ d\le D}}c_i(d).
$$
这里 $c_i(1)=0$，不使用 $x_{i1}$。由[上稿的单项上筛](repeated_coefficients.md#2-行宽改变后能否沿用单行估计)仍有 $0\le x_{ia}\le20$。所需改动只有 $\prod_{r\mid a}(r-1)/(r-2)=1+O(L/Y)$，因为 $R(a)=1$。所以 $|c_i(d)|\le20\tau(d)$。

莫比乌斯反演给出 $F_i(a)=e_i(a)$ 对所有 $a\in\mathcal A,\ 1<a\le D$ 成立。另一方面，按 $d$ 换序，用式（2）即有
$$
 \left|\sum_{a\in\mathcal A,\ a>1}\frac{F_i(a)e_j(a)}a\right|\ll_C L^{-C}.
$$
因此
$$
 \boxed{\mathcal C=
 \frac1{m^2}\sum_{|i-j|\ge m/l^3}
 \sum_{\substack{a\in\mathcal A\\D<a\le A}}
 \frac{(e_i(a)-F_i(a))e_j(a)}a+O_C(L^{-C}).} \tag{4}
$$
被消去的预测可以随行号、其他窗口甚至全部数据而变，只需系数在固定次约数幂以内。这里不能直接丢掉小 $a$，其影响保存在大 $a$ 上的 $F_i(a)$ 中。也不能在两边同时减去各自的预测而忽略交叉项 $\sum F_iF_j/a$。

## 4. 用一个短除数和保留目标缺失的信号

直接用常数 1 对 $\mathcal A$ 作柯西估计会损失 $\asymp l^2$。改用[塞尔伯格权的一次和](composite_weight_floor.md#2-平方权达到常数-8)。记 $\mathcal R=\{n\le D:R(n)=1,\ \mu^2(n)=1\}$，
$$
 Z=\sum_{n\in\mathcal R}\frac1{\varphi(n)},\qquad
 Q(a)=\frac1Z\sum_{n\in\mathcal R}\prod_{r\mid n}
       \frac{1/r-\mathbf1_{r\mid a}}{1-1/r}.
$$
乘积只取素数。展开 $Q(a)=\sum_{d\mid a}\lambda_d$，有 $\lambda_1=1$，$\lambda_d$ 支持于 $\mathcal R$ 且绝对值至多 1，见上引系数证明。由式（2）含 $d=1$ 的版本，
$$
 \sum_{a\in\mathcal A,\ a>1}Q(a)e_i(a)/a=1-x_{i1}+o(1). \tag{5}
$$

**算出平方和。** 写 $Q(a)^2=\sum_{b\mid a}u_b$，则 $b\le D^2$，$|u_b|\le3^{\omega(b)}$，$b$ 平方自由且 $R(b)=1$。这里只在普通整数上计算平方，不把 $D^2$ 代入式（2）。令各素数 $Y<r\le D$ 以概率 $1/r$ 独立入选，模拟 $r\mid a$。不同 $n$ 的乘积项彼此正交，且平方均值为 $1/\varphi(n)$。因此
$$
 \sum_b\frac{u_b}b=\frac1Z,\qquad
 -\sum_{r\mid b}\frac{u_b}b
 =\frac{r}{(r-1)Z^2}\sum_{\substack{n\in\mathcal R\\r\mid n}}\frac1{\varphi(n)} . \tag{6}
$$
第二式的左边对固定素数 $r$ 求和于 $b$。条件 $r$ 入选时，不含 $r$ 的项 $n$ 和 $nr\le D$ 的对应项正好抵消。余下项仍正交。删去配对项的总权为含 $r$ 项权重的 $r$ 倍，所以条件平方均值相对无条件值减少 $rZ^{-2}\sum_{r\mid n,\ n\in\mathcal R}1/\varphi(n)$。另一方面，条件均值减去无条件均值为 $(r-1)\sum_{r\mid b}u_b/b$，从而得到式（6）。

对 $A/D^2\le T\le A$，相邻阶容斥给出
$$
 \sum_{h\le T}\frac{R(h)}h=P_Y\log T+C_Y+O_C(L^{-C}),\qquad
 C_Y=P_Y\left(\gamma+\sum_{r\le Y,\ r\ {\rm prime}}\frac{\log r}{r-1}\right)=O(1).
$$
确实 $T\ge X^{0.31}$，截断的小因子乘积不超过 $X^{o(1)}$。代入调和和 $\log(T/d)+\gamma+O(d/T)$，补回欧拉乘积及其导数时，阶乘尾多付 $O(L)$ 仍可吸收。于是
$$
 \sum_{a\in\mathcal A}\frac{Q(a)^2}a
 =\frac{P_Y\log A+C_Y}Z
   +\frac{P_Y}{Z^2}\sum_{n\in\mathcal R}
       \frac{\log n+O(L/Y)}{\varphi(n)}+o(1).
$$
这里用式（6）乘 $\log r$ 求和，$r/(r-1)$ 换成 1 的误差为 $O(L/Y)$。由[粗数倒数和](composite_weight_floor.md#2-平方权达到常数-8)，$Z\sim P_Y\log D$，带 $\log n$ 的和渐近于 $P_Y(\log D)^2/2$。后者也可在 $D^\epsilon$ 以上用同一调和和公式分部求和，以下至多为 $\epsilon Z\log D$，最后令 $\epsilon\downarrow0$。扣除 $a=1$ 的精确贡献 1 得
$$
 \sum_{a\in\mathcal A,\ a>1}\frac{Q(a)^2}a
 =\frac{\log A}{\log D}-\frac12+o(1)=\frac{32}{11}+o(1).
$$

**合并行。** 令 $\bar e(a)=m^{-1}\sum_i e_i(a)$。式（5）平均后用柯西，得到 $\sum_{a>1}\bar e(a)^2/a\ge(11/32)(1-\bar x_1)^2-o(1)$，仍限 $a\in\mathcal A$。左侧展开含全部行对。删去 $|i-j|<m/l^3$ 的总影响至多 $400(2/l^3+1/m)\sum_{a\in\mathcal A}1/a=O(1/l)$，这证明式（1）。

## 5. 短整除估计还允许多大的相关

以下只检验系数数组。令 $\lambda(n)=(-1)^{\Omega(n)}$ 为刘维尔函数，与上节的除数系数 $\lambda_d$ 区分。对每行同时取
$$
 x^*_{ia}=\mathbf1_{(a,t)=1}(1-\lambda(a)).
$$
它满足 $x^*_{i1}=0$、$0\le x^*_{ia}\le2$ 和式（2）。验证后者，先省去互素条件。对 $R(d)=1$ 用完全乘性，内和成为
$$
 -\frac{\lambda(d)}d\sum_{h\le A/d}\frac{\lambda(h)R(h)}h .
$$
对 $T=A/d\ge X^{0.53}$，末和为 $O_C(L^{-C})$。在粗数上将 $\lambda$ 换成 $\mu$ 只损失 $O(L/Y)$，因为有大平方。再用
$\mu R=\mu*\mathbf1_{P^+\le Y}$，其中右端指示所有 $Y$ 光滑数，含 1。光滑因子 $b\le\sqrt T$ 时，对 $\sum_{n\le T/b}\mu(n)/n$ 用[莫比乌斯和的素数定理估计](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)及分部求和，完整级数的和为 $1/\zeta(1)=0$（取右极限）。其余 $b$ 的倒数和由[光滑尾界](../archive/signs/twin_proper_divisors.md#3-用独立计数检查旧门槛)至多 $e^{-c l^2}L^{O(1)}$，$c>0$。对 $d$ 求和只增加固定对数幂。补回互素条件时，所有受影响的 $a$ 含有某个 $r>Y$ 整除 $t$，即使付出除数幂重数，总损失也只有 $L^{O_B(1)}/Y$。

但 $e_i^*(a)^2=1$，各行完全相同，所以
$$
 \mathcal C^*=(1+o(1))\sum_{a\in\mathcal A,\ a>1}1/a\asymp l^2 .
$$
这个数组不声称来自两端真实素数。它证明即使允许上一行自适应地选取全部短除数系数，式（2）和单项界也不足以给出常数上界。真实行用绝对值目前只得 $O(l^2)$。今后若要用式（4），需要能区分真实行与上面同号数组的估计，且必须作用于 $a>D$ 的余项。

**有限核对。** [配对脚本](../../checks/check_product_lines.py)在上稿的四行样本上，以 $D=15$ 验证反演、短项和尾项相加的精确恒等式，保留短项实际值。另取 $Y=3,D=55$，用有理数展开平方，逐素数核对式（6）。两组样本不检验渐近误差或必要条件的极限常数。
