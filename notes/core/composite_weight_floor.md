# 合数对加权和的抵消与非负权的门槛

[研究总纲](../../RESEARCH.md) · [筛后两组符号和](../archive/signs/twin_sifted_composites.md) · [四格恒等式](composite_pairs.md#1-取两个筛点把素数配对消去)　2026 年 12 月 13 日

**结论。** 第 3 节把上稿分拆时损失的至少 $V(\log\log X)^2$ 量级的项合并消去。余下的合数对统计即使逐位置取绝对值也只有 $O(V)$，仍缺推出正下界的常数。

进一步，固定差 2 与指定偶数和可以共用一个非负合数对统计 $C$，它满足
$$
 C=8V+T+o(V).
$$
其中 $T$ 计真实素数对。第 4 节证明，在本文限定的非负除数权中，换权不能把 8 降得更低。尤其，得到 $C\ge(8-o(1))V$ 不构成对素数对正性的推进。以下为研究推导，待独立复核。

## 1. 两个窗口与三项普通估计

设 $m,n\in(X/2,X]$。孪生侧取 $n=m+2$，指定和侧取 $n=N-m$，$N$ 为偶数，$X=2N/3$，计有序对。令 $t$ 依次为 $2,N$，$H$ 为允许的 $m$ 区间长度，依次为 $X/2-2,N/3$。端点开闭不影响渐近式。写
$$
 L=\log X,\quad l=\log L,\quad Y=\exp(L/l^2),\quad
 R(u)=\mathbf1_{P^-(u)>Y},\quad P=\prod_{r\le Y}(1-1/r),\quad s=LP,
 \quad V=\frac{H\mathfrak S(t)}{L^2}.
$$
$r$ 遍历素数，$\mathfrak S(t)=\prod_r(1-\nu_r/r)/(1-1/r)^2$，$r\mid t$ 时 $\nu_r=1$，否则 $\nu_r=2$。$T$ 为窗口中两端都素的对数。

考虑实权
$$
 K(m,n)=R(m)R(n)\sum_{d\mid m,\ e\mid n} c_{de},
 \qquad D=\sqrt X\exp(-L/l^{1/4}).
$$
下标 $de$ 表示有序对。$d,e$ 均为不超过 $D$ 的平方自由数，所有素因子大于 $Y$，允许 1。系数可随目标变化，但 $c_{11}=1$，且 $|c_{de}|\le(\tau(d)\tau(e))^{B_0}$，$B_0$ 为固定常数，$\tau$ 为约数个数。定义
$$
 \alpha=s\sum_d c_{d1}/d,\qquad
 \beta=s\sum_e c_{1e}/e,\qquad
 \gamma=s^2\sum_{d,e} c_{de}/(de).
$$
此处 $\gamma$ 是权的参数。分别固定第二端为素数、第一端为素数、不限制素性，则
$$
 \sum_{n\ {\rm prime}} K=(\alpha+o(1))V,\qquad
 \sum_{m\ {\rm prime}} K=(\beta+o(1))V,\qquad
 \sum K=(\gamma+o(1))V. \tag{1}
$$
前两式在参数无界时需注意素数密度的相对误差。上述系数限制给出 $|\alpha|+|\beta|+|\gamma|\ll l^{O_{B_0}(1)}$，所以 $O(1/L)$ 的相对误差可吸收。容斥给出仅计两端都是合数的权重
$$
 \boxed{\displaystyle C_K=(\gamma-\alpha-\beta)V+T+o(V).} \tag{2}
$$
式（1）、（2）不要求权非负。所有误差对上述偶数 $N$ 一致。

**误差核对。** 本节以下简记 $B=B_0$。对任意固定 $j\ge0$，由梅滕斯乘积与 $\log X/\log Y=l^2$，
$$
 \sum_{\substack{d\le X\\R(d)=1}}\frac{\mu^2(d)\tau(d)^j}{d}
 \le\prod_{Y<r\le X}(1+2^j/r)\ll_j l^{O_j(1)}.
$$
令 $P_t=\prod_{r\le Y}(1-\nu_r/r)$。因 $\sum_{r\mid t,\,r>Y}1/r\ll L/Y$，有 $P_t=P^2\mathfrak S(t)(1+O(L/Y))$。对小素数的禁类用相邻阶容斥，阶数 $h=\lfloor l^{3/2}\rfloor$。额外模数不超过 $Y^{h+1}$，且 $D^2Y^{h+1}\le X\exp(-L/l^{1/4})$ 最终成立。主项阶乘尾 $(O(l))^h/h!$ 小于任意固定负对数幂。

* 对全部整数，给定 $d,e$ 的同余条件要求 $(d,e)\mid t$，相容时周期为 $[d,e]$。每个小素数有至多两个禁类。取整损失合计 $\ll_B D^2 Y^{h+1}2^{h+1} L^{O_B(1)}=o(V)$，这里用整数上的固定阶约数矩。主项为 $HP_t/[d,e]$。以 $HP_t/(de)$ 代替并补回不相容项的总误差为 $o(V)$。确实，独立倒数权中非互素项至多带来 $l^{O_B(1)}\sum_{r>Y}1/r^2$。相容且公因子 $g>1$ 时，按 $d=ga,e=gb$ 求和，归一化倒数和至多
  $$
  l^{O_B(1)}\sum_{\substack{g\mid t,\ g>1\\R(g)=1}}\frac{\mu^2(g)\tau(g)^{2B}}g
  \ll_B l^{O_B(1)}L/Y.
  $$
* 固定 $n$ 为素数，只剩 $e=1$。要求 $d\mid m$ 时，$(d,t)>1$ 就无解。其余对 $m$ 的小素数容斥，删去整除 $t$ 的素数对应的不可能项。对模数 $dq$ 的一个既约类用[素数的 Bombieri–Vinogradov 定理](https://kskedlaya.org/ant/chap-bombieri.html)，其中 $q$ 只含不超过 $Y$ 的素数。$dq\le DY^{h+1}$ 低于 $\sqrt X$ 除以任意固定对数幂，分拆唯一。约数权由柯西、单模数平凡界及固定阶约数矩吸收。主项为
  $$
   \left(\int_{J_n}\frac{du}{\log u}\right)
   \frac{1}{\varphi(d)}
   \prod_{r\le Y,\ r\nmid t}(1-1/(r-1))
   =\left(\int_{J_n}\frac{du}{\log u}\right)\frac{P_t}{P\varphi(d)},
  $$
  其中 $J_n$ 是 $n$ 的窗口。换成 $1/d$ 并补回与 $t$ 不互素的模数只损失相应倒数和的 $O_B(l^{O_B(1)}L/Y)$ 绝对误差。换向同理。

式（1）的证明也允许 $c_{11}\ne1$，此时式（2）中的 $T$ 要换成 $c_{11}T$。

## 2. 平方权达到常数 8

取 $F\le D$，$\log F\asymp L$。使用[塞尔伯格平方上权](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)，令
$$
 Z_F=\sum_{\substack{a\le\sqrt F\\ R(a)=1}}\frac{\mu^2(a)}{\varphi(a)},\qquad
 Q_F(u)=\frac1{Z_F}
 \sum_{\substack{a\le\sqrt F\\R(a)=1}}\mu^2(a)
 \prod_{r\mid a}\frac{1/r-\mathbf1_{r\mid u}}{1-1/r},
 \qquad W_F(u)=R(u)Q_F(u)^2.
$$
在窗口内素数上 $W_F=1$。展开 $Q_F^2=\sum_{d\mid u}b_F(d)$，模数不超过 $F$。平方前单个除数系数绝对值至多 1。事实上，令各 $Y<r\le\sqrt F$ 以概率 $1/r$ 独立入选。系数的绝对值为强制再加入该除数的素因子后乘积仍不超过 $\sqrt F$ 的概率，除以原本满足限制的概率，见[系数公式](../archive/signs/twin_factor_threshold.md#1-放宽所需的误差精度)。故 $|b_F(d)|\le3^{\omega(d)}$。由不同 $a$ 的项在独立模型下正交，
$$
 \sum_d b_F(d)/d=1/Z_F,\qquad
 \rho_F=s/Z_F=2L/\log F+o(1). \tag{3}
$$

为核对后一式，将 $1/\varphi(a)$ 换成 $1/a$ 的相对损失为 $O(L/Y)$，含大素数平方的倒数和 $\ll L/Y$。在 $x_0=\exp(L/l^{1/4})$ 以下，粗糙数倒数和由 $\prod_{Y<r\le x_0}(1-1/r)^{-1}\ll \log x_0/\log Y=o(l^2)$ 控制。在 $x_0\le x\le\sqrt F$ 上用第 1 节的单端相邻阶容斥，得到 $\sum_{a\le x}R(a)=Px+O_A(xL^{-A})$。偏和即得 $Z_F\sim P\log\sqrt F$。

取 $K=W_D(m)W_D(n)$，式（1）的三个参数分别为 $\rho_D,\rho_D,\rho_D^2$，且 $\rho_D\to4$。因此两题均有
$$
 \boxed{\displaystyle
 \sum_{m,n\ {\rm composite}} W_D(m)W_D(n)=8V+T+o(V).} \tag{4}
$$
这给出合数对的非负加权下界 $(8-o(1))V$。要由此推出正比例的素数对下界，还须独立超过 8 一个固定正量。

## 3. 回到差 2 的正负贡献

只在本节取 $t=2$。沿用[上稿第 4 节](../archive/signs/twin_sifted_composites.md#4-只留下一个单向上界)的 $a_P,a_G$ 和三素数乘积类型 $G$，这里把上稿的 $p$ 记作 $m$。写
$$
 A(n)=R(n)\sum_{d\mid n}a_P(d),\qquad
 B(m)=-2R(m)\sum_{d\mid m}a_G(d),\qquad
 U_P=\sum_{m\ {\rm prime}} A(n),\quad U_G=\sum_{n\in G} B(m).
$$
$B\ge0$，$A$ 可有两种符号。上稿已得 $\mathcal U=U_P-U_G/2\ge(0.077+o(1))V$，$2T\ge\mathcal U-\mathcal H+o(V)$。由其替换公式，
$$
 \mathcal H=\sum_{m\ {\rm prime}}\mu(n)A(n)-\tfrac12\sum_{n\in G}\mu(m)B(m)+o(V).
$$

**关键的带符号估计。** 取 $F=X^{0.254}$。本节用到的 $X^{0.4899}$ 和 $F$ 在充分大的 $X$ 下均小于第 1 节的 $D$。对任意固定 $J>0$，
$$
 \sum W_F(m)\mu(n)A(n)\ll_J XL^{-J}. \tag{5}
$$
先把 $W_F$ 中的 $R(m)$ 用第 1 节的容斥截断。带权尾部仍可用[上稿第 3 节](../archive/signs/twin_sifted_composites.md#3-待筛一端的短项)的阶乘尾及柯西，因为所有其余权的绝对值均由固定次幂的约数函数控制。于是 $m$ 端模数 $e\le X^{0.254+o(1)}$，系数至多为固定次幂的 $\tau(e)$。只用奇素数容斥，因为 $R(n)$ 已使 $m$ 为奇数。

在 $n$ 端固定 $d\mid n$，$d\le X^{0.4899}$。写 $n=dv$，将 $\mu(n)R(n)$ 换为 $\mu(d)\mu(v)R(v)$，含大平方因子的总误差有任意对数节省。按[上稿第 2 节](../archive/signs/twin_sifted_composites.md#2-固定类型一端的短项)的光滑卷积写 $v=bu$，$b$ 只含不超过 $Y$ 的素因子。$b>X^{0.001}$ 的尾部由该节式（2）和固定阶约数矩控制。其余要求 $dbu\equiv2\bmod e$，无解或指定一个既约类。此时
$$
 (X/(db))^{1/2}\ge X^{0.25455}.
$$
故可按 $e$ 用[莫比乌斯版 Bombieri–Vinogradov 定理](https://arxiv.org/pdf/1607.01814#page=1)，用柯西吸收 $\tau(e)$ 的固定次幂，再对 $d,b$ 按倒数求和。这里保留了精确差 2。

**把大项先合并。** 定义只在两端都是合数时计入的两个量
$$
 C_P=\sum_{m,n\ {\rm composite}} W_F(m)(1+\mu(n))A(n),\qquad
 C_G=\sum_{\substack{m\ {\rm composite}\\n\in G}}(1+\mu(m))B(m).
$$
由式（1）及（3），$\sum W_F(m) A(n)=\rho_F U_P+o(V)$。因 $1+\mu$ 在素数处为零，式（5）给出
$$
 \begin{aligned}
 C_P&=(\rho_F-1)U_P-\sum_{m\ {\rm prime}}\mu(n)A(n)+o(V),\\
 C_G&=U_G+\sum_{n\in G}\mu(m)B(m),\\
 \mathcal H&=(\rho_F-1)U_P+U_G/2-C_P-C_G/2+o(V). \tag{6}
 \end{aligned}
$$
式（6）已经把上稿第 6 节分拆产生的大项消去。更强的是
$$
 \sum_{m,n\ {\rm composite}} |W_F(m)(1+\mu(n))A(n)|+C_G\ll V.
$$
确实，$C_G\le2U_G\ll V$。将 $A$ 中的下筛除数和的绝对值用两倍上筛减下筛控制，标记项直接用上筛。对该非负包络，素数首端的和由上稿的普通筛界为 $O(V)$，换成 $W_F$ 首端后由式（1）只多乘有界的 $\rho_F$，另有 $o(V)$ 误差。这里的绝对值在同一位置的除数系数合并之后取。

于是旧条件可以改为
$$
 C_P+C_G/2\ge(\rho_F-1)U_P+U_G/2-0.07V. \tag{7}
$$
若沿无界尺度成立，仍有 $T\ge(0.0035+o(1))V$。式（5）只消去了带上权的完整窗口，未证明式（7）。$C_P$ 中仍有负值，因此下一节的非负权限制不能直接套在它上面。

## 4. 为什么这类非负权不能把 8 降低

对第 1 节的 $K$ 再加一项条件，要求对窗口 $(X/2,X]$ 内**任意两个互素的奇合数**都有 $K\ge0$，两数可独立选择。允许系数 $c_{de}$ 有正有负，也允许两端系数不能分解为乘积。下面证明
$$
 \alpha,\beta\ge4-o(1),\qquad
 \gamma-\alpha-\beta\ge8-o(1). \tag{8}
$$
这给出式（2）中常数项的下限。式（4）取到这个极限。

**缩小测试区间。** 令 $Z=\sqrt X$，$I=(Z/2,Z]$。若 $u,v\in I$ 互素且均通过 $Y$ 的筛选，则 $K(u,v)\ge0$。事实上分别给 $u,v$ 乘上一枚大于 $D$ 的不同素数，使乘积落在 $(X/2,X]$。可选区间为 $(X/(2u),X/u]$ 与 $(X/(2v),X/v]$。两区间的左端均至少 $Z/2>D$，由素数定理可选不整除 $uv$ 的不同素数，且这些新素数不改变任何被测试的整除事件。若一端没有通过筛选，权本来就为零。

**构造有相同整除统计的样本。** 取刘维尔函数 $\lambda$，令 $w(u)=R(u)(1-\lambda(u))$。它非负且在 $I$ 内每枚素数处取 2。对任意固定 $j,A>0$，有
$$
 \sum_{d\le D,\ R(d)=1}\tau(d)^j
 \left|\sum_{u\in I,\ d\mid u} w(u)-\frac{ZP}{2d}\right|
 \ll_{j,A} Z L^{-A}. \tag{9}
$$
确实，写 $u=da$，$Z/d\ge\exp(L/l^{1/4})$。无符号部分用第 2 节的相邻阶容斥。另一部分用完全乘法性及
$$
 \lambda R=\lambda*(\mu^2\mathbf1_{P^+\le Y}).
$$
这是逐素数的欧拉因子恒等式。卷积中光滑因子 $b>\sqrt{Z/d}$ 的倒数和用 $\sigma=1/\log Y$ 控制，至多
$$
 (Z/d)^{-\sigma/2}\prod_{r\le Y}(1+r^{-1+\sigma})
 \ll \exp(-l^{7/4}/2)L^{O(1)} .
$$
其余因子上用 $\lambda(k)=\sum_{a^2\mid k}\mu(k/a^2)$ 及[经典莫比乌斯和估计](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)，尺度至少为 $\exp(L/(2l^{1/4}))$，可省去任意固定对数幂。再以 $\sum_{d\le D}\tau(d)^j/d\ll_j L^{O_j(1)}$ 求和即可。

**比较素数份额。** 记 $M=ZP/2$，$r_X=2s\,\#\{p\in I:p\ {\rm prime}\}/M=4+o(1)$。写 $p(u)=\mathbf1_{u\ {\rm prime}}$。对两端各用一次式（9），记 $k=s/M$，则
$$
 \begin{aligned}
 k^2\sum_{u,v\in I} w(u)w(v)K(u,v)&=\gamma+o(1),\\
 k^2\sum_{u,v\in I} w(u)w(v)p(v)K(u,v)&=r_X\alpha+o(1),\\
 k^2\sum_{u,v\in I} w(u)w(v)p(u)K(u,v)&=r_X\beta+o(1).
 \end{aligned}
$$
第二行用到 $v$ 为素数时 $K(u,v)=R(u)\sum_{d\mid u}c_{d1}$。各行误差均可先取足够大的对数精度，抵消系数中的约数幂及归一化损失。非互素项的绝对值合计在归一化后为 $o(1)$。两端通过预筛时，有共同素因子的数对至多 $\sum_{r>Y}(Z/r)^2\ll Z^2/Y$，再用柯西及固定阶约数矩。

素数对上 $K=1$，在第一行中恰贡献 $r_X^2$。故后两行各自至少为 $r_X^2-o(1)$，得到 $\alpha,\beta\ge r_X-o(1)$。三式合并得到更精确的分解
$$
 \begin{aligned}
 \gamma-\alpha-\beta
 ={}&r_X(r_X-2)\\
 &+k^2\!\!\sum_{\substack{u,v\in I,\ (u,v)=1\\p(u)+p(v)\le1}}
 w(u)w(v)K(u,v)\left(1-\frac{p(u)+p(v)}{r_X}\right)+o(1). \tag{10}
 \end{aligned}
$$
余和各项非负，得到式（8）。取到 8 时，这个余和必须趋零。若允许有符号权，式（10）依旧成立，想把常数降低固定的 $\eta>0$，余和中负项的绝对值合计至少要有 $\eta-o(1)$。这一论证只使用辅助区间上的单变量消去，不假设两个真实位置上的刘维尔函数独立。

**有限复算。** 用有理数取 $(Y,F)=(2,64),(3,144),(5,324)$，核对平方权展开与 $\sum b_F(d)/d=1/Z_F$。在 $X=3000,6000,9999$ 分别取平移与反射（反射目标 $\lfloor3X/2\rfloor$），共 18 个窗口，逐项核对式（2）代入渐近估计前的容斥。另取 $Z=128,256,512$，每个区间各用一个非负权和一个有负值的联合权，验证式（10）在保留非互素项时的有限加权分拆。只检验代数，不将有限参数视为渐近截点。

**取舍。** 式（8）说明，即便把两个单端权推广成联合系数，只要独立选取的合数对上权仍非负、两端模数都在本文的范围内，就无法靠调权使式（2）的常数项小于 8 一个固定量。它不排除只在精确差或指定和上非负的权，也不排除新的联合估计。停止在这类非负权内调参。式（7）若要推进，需要能直接保留精确差 2 的带符号下界。两题均未证明，指定和侧还需处理全部充分大偶数与有限范围。
