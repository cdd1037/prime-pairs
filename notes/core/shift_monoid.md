# 移位素数的乘法半群能识别整数素数吗

> [研究状态](../archive/multiplication.md) · 原子和素元计数的推法已暂停。注意两项结论的外部依赖不同。

[研究总纲](../../RESEARCH.md) · [比值群](composite_ratios.md) · [复核](ratio_review.md) · [有限核对](../../checks/check_shift_monoid.py)

固定正整数 $h$，考虑含单位元的乘法半群

$$
 M_h=\left\{\prod_{i=1}^j(p_i+h):j\ge0,\ p_i>h\text{ 为素数}\right\}.
$$

允许重复，空积为 1。**在整个 $M_h$ 中**检查分解，因子可来自任意窗口。不在定义里预先删去真配对。限制 $p>h$ 保证每个元素都与 $h$ 互素。

## 1. 两种整除性质

写 $a\mid_M b$ 表示 $b=ac$ 且 $c\in M_h$。对 $r\in M_h$，$r>1$，

- 若 $r$ 不能分成两个大于 1 的半群元素之积，称为**原子**或不可约元。原子一定是生成元。
- 若 $r\mid_M uv$ 总能推出 $r\mid_M u$ 或 $r\mid_M v$，称为**素元**。由消去律，每个素元都是原子。

取 $h=2$。有

$$
 5\cdot21=7\cdot15.
$$

四项依次来自 $3,19,5,13$ 加二，均小于最小非平凡乘积 25，因而全是原子。5 在整数里是素数，在这里却不整除 15，因为 $3\notin M_2$。它也不整除 7，故不是素元。另有 $5\cdot99=9\cdot55$，右端两个原子在整数里都是合数。

下文给出两个范围不同的结论。

1. **不用 Hughes。** 几乎所有生成元都是原子，且几乎所有生成元同时是整数合数。证明借用 Ford 的上界并估计可分解的例外。
2. **采用 Hughes v1 定理 3。** 任意固定的非单位元都不能成为素元。甚至只用同一个充分远窗口的合数原子作乘积，就能见证其素元性质失败。

## 2. 可分解生成元的上界

令 $L=\log X$，$l=\log L$，以下均假设 $X$ 充分大。记

$$
 R_h(X)=\#\{X<p\le2X:p\text{ 为素数},\ p+h\text{ 在 }M_h\text{ 中可分解}\}.
$$

**命题。** 对固定 $h$，

$$
 R_h(X)\ll_h\frac{X}{L^2}\exp(O_h(\sqrt l)).
\tag{1}
$$

### 2.1 先控制可能出现的余因子

记 $\omega$ 计不同素因子，$\Omega$ 计重数。$h$ 为奇数时取 $s=2$，否则 $s=1$。由 [Ford 推论 1](https://arxiv.org/pdf/2101.03440#page=2)，对所有 $k\ge1$ 一致有

$$
 \#\{h<p\le x:p>2,\ \omega((p+h)/s)=k\}
 \ll_h \frac{x}{\log^2 x}\frac{(\log\log x+C_h)^{k-1}}{(k-1)!}.
$$

本节 $p,q$ 均表示素数。取 $0<z<1$，由 $\Omega(p+h)\ge\omega((p+h)/s)$，乘 $z^k$ 后求和，有限例外另计，得到

$$
 \sum_{h<p\le x}z^{\Omega(p+h)}\ll_h x(\log x)^{z-2},\qquad
 \sum_{p>h}\frac{z^{\Omega(p+h)}}{p+h}\ll_h\frac1{1-z}.
$$

第二式由分部求和及 $\int_e^\infty(\log t)^{z-2}\,dt/t=1/(1-z)$ 得到。各常数对 $z$ 一致。将每种生成元的重数分别求和，正项允许同一整数因不同分解而被多计，

$$
 \sum_{d\in M_h}\frac{z^{\Omega(d)}}d
 \ \le\ \prod_{p>h}\left(1-\frac{z^{\Omega(p+h)}}{p+h}\right)^{-1}
 \ \le\ \exp(C'_h/(1-z)).
$$

取 $z=\exp(-1/\sqrt l)$，于是

$$
 \sum_{\substack{d\in M_h\\\Omega(d)\le10l}}\frac1d
 \le z^{-10l}\exp(C'_h/(1-z))=\exp(O_h(\sqrt l)).
\tag{2}
$$

若取全部整数作余因子，就失去了这一步对半群结构的利用。

### 2.2 抽出最大的生成元

取 $t=3/2$。由 [Mertens 公式](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)和 $t<2$，

$$
 \#\{n\le3X:\Omega(n)>10l\}
 \le 3X t^{-10l}\prod_{\ell\le3X,\ \ell\text{ 素}}(1-t/\ell)^{-1}
 \ll X L^{t-10\log t}\ll X L^{-5/2}.
$$

其余可分解的 $p+h$ 可写成至少两个生成元之积，个数至多 $10l$。取其中最大者 $q+h$，则

$$
 p+h=d(q+h),\qquad q+h\ge X^{1/(10l)},\qquad
 d\in M_h,\quad d>1,\quad \Omega(d)\le10l .
$$

固定 $d$，令 $U=3X/d\ge X^{1/(10l)}$。只需给 $q\le U$ 且 $dq+h(d-1)$ 也是素数的情形一个上界。$d>1$ 在这里至关重要。

### 2.3 对变动的余因子一致计数

令 $y=U^{1/(200l)}$。所需的两枚素数 $q,p$ 均大于 $y$。对每枚 $\ell\le y$ 且 $\ell\nmid 2hd(d-1)$ 的素数，$q(dq+h(d-1))$ 有两个不同的模 $\ell$ 根。忽略其余素数，只要求避开这两类。记所取素数集为 $E$，令

$$
 H=\sum_{\ell\in E}2/\ell\le 2l+O(1),\qquad
 V=\prod_{\ell\in E}(1-2/\ell).
$$

对整数 $1\le q\le U$ 用偶数阶 $K=2\lceil10l\rceil$ 的 Bonferroni 上界。每个含 $j$ 枚素数的模数有 $2^j$ 个根，取整误差合计至多 $O(2^{K+1}y^{K+1})$。完整周期上截断与乘积相差至多 $H^{K+1}/(K+1)!$。因此所求计数至多

$$
 UV+O\left(U\frac{H^{K+1}}{(K+1)!}+2^{K+1}y^{K+1}\right)
 \le UV+O(UL^{-3}+U^{1/4}).
$$

这里用 $(K+1)!\ge((K+1)/e)^{K+1}$ 和 $\log U\ge L/(10l)$。再由 Mertens 公式，

$$
 V\ll \frac1{\log^2 y}
 \prod_{\substack{\ell\mid 2hd(d-1)\\\ell>2,\ \ell\text{ 素}}}(1-2/\ell)^{-1}
 \ll_h\frac{l^2}{\log^2 y}.
$$

最后一乘积中，$\ell\le L$ 的部分至多为 $O(l^2)$，因为与 $\prod_{2<\ell\le L}(1-1/\ell)^{-2}$ 的比值有界。更大的素数至多 $O_h(L/\log L)$ 枚，每项为 $1+O(1/L)$。故由 $\log y\ge L/(2000l^2)$，每个 $d$ 的贡献为 $O_h(Ul^6/L^2)$。代入（2）并加回大 $\Omega$ 的例外即得（1）。

### 2.4 原子计数为什么不能给出配对下界

当 $h$ 为奇数，充分大的 $p+h$ 均为偶合数。当 $h$ 为偶数，Ford 的 $k=1$ 上界已经把 $p+h$ 为素数的情形控制在 $O_h(X/L^2)$。结合（1）和素数定理，

$$
 \#\{X<p\le2X:p+h\text{ 是整数合数且是 }M_h\text{ 的原子}\}
 \sim X/\log X .
$$

这里用上界控制两个例外集，没有用任何真配对下界。特别地，即使只保留合数生成元，上式中已有的原子仍然不可分解。仅由原子很多推断存在孪生素数，到此停止。

## 3. 只用合数原子也能破坏素元性质

本节增加[比值群原稿](composite_ratios.md)的外部假设，见[复核](ratio_review.md)。沿用其中的 $S,G,D,\epsilon$，令 $S_{\rm at}$ 为 $S$ 中在整个 $M_h$ 里不可约的元素，$G_{\rm at}=\langle S_{\rm at}/S_{\rm at}\rangle$。

**删去可分解元。** 原稿（3）每个被删项至多为 $2\log(2X)$。由（1），即使按整个窗口计损失，也只有

$$
 O(R_h(X)L)\ll_h XL^{-1}\exp(O_h(\sqrt l))
 =o(XL^{-1/2+\epsilon/2}).
$$

所以原稿（3）对 $S_{\rm at}$ 仍成立，后续特征分离和连接原样适用，得到

$$
 (ab,h)=1,\quad \lambda(a)=\lambda(b),\quad
 D\max(a,b)\le L^{1/2-\epsilon}\quad\Longrightarrow\quad a/b\in G_{\rm at}.
\tag{3}
$$

**正乘积见证。** 固定 $D>1$ 与 $h$ 互素，任取 $r\in M_h$，$r>1$。当 $Dr^2\le L^{1/2-\epsilon}$ 时，对 $a=r^2,b=1$ 应用（3）。因为 $\lambda(r^2)=1$，清去分母后有

$$
 r\cdot\left(r\prod_{i=1}^k v_i\right)=\prod_{i=1}^k u_i,\qquad
 u_i,v_i\in S_{\rm at}.
\tag{4}
$$

括号内是 $M_h$ 的元素。每个 $u_i$ 都大于 $r$，且是原子，故 $r\nmid_M u_i$。如果 $r$ 是素元，对右侧反复应用定义就会推出 $r\mid_M u_i$ 对某个 $i$ 成立，矛盾。因而 **$M_h$ 没有素元**。见证中的 $u_i,v_i$ 全是同一窗口里可被 $D$ 整除、$\Omega$ 为奇数的整数合数。最终关系只涉及乘法，无需假定半群有逆元。

对 $h=2$，即使 $r=p+2$ 恰为整数素数，它在这里仍是原子且不具备素元性质。以上结果没有给出（4）的最短长度，也没有把 $r$ 放在与 $u_i$ 同一尺度。若研究长度或窗口限制，应先验证合数原子是否也能满足同一限制。没有独立的区分估计前，停止用全半群的原子或素元计数推断真配对。

## 4. 有限核对

以 $h=2,D=3,X=20000,r=5$ 为例，（4）有如下具体见证，写成分数便于核算。

$$
 \left(\frac{35985}{21591}\right)^3
 \frac{29673}{21195}\frac{37059}{23583}
 \frac{38301}{24783}\frac{37341}{23511}
 =\left(\frac53\right)^3\frac75\frac{11}7\frac{17}{11}\frac{27}{17}=25 .
$$

七个分子和七个分母均在 $S_{\rm at}$ 内。清去分母，左侧分子的乘积被 5 在半群内整除，单个分子均不被 5 在半群内整除。这里只验证一个具体等式，未断言长度最短。

运行 `python -B checks/check_shift_monoid.py`。程序分别按乘积闭包和非降生成元序列枚举，逐项比较半群成员、原子和可分解元，核验第 1 节和本节的等式。对 $40000<p\le80000$ 的 3634 枚素数，$p+2$ 中有 1146 个可分解元、2072 个合数原子和 416 个整数素数。有限枚举只能核对具体分解和整除关系，不能验证（1）或（3）的渐近范围。
