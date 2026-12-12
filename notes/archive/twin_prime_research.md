# 孪生素数与奇偶性障碍：核心归约、已有成果与研究路线

> [项目首页](../../README.md) · [研究总纲](../../RESEARCH.md)　保留为基础推导。式（1.3）仍是充分条件，§12 的优先级以总纲为准。

**研究截至：2026 年 12 月 5 日**

**文档性质：** 自包含的探索性数学研究报告。本文按数学问题和逻辑依赖组织，不保留逐轮研究记录。所称“已证明”，指下文给出推导或明确调用所列标准定理；不表示原创性已经确认，也不表示本报告已经通过同行评审或 Lean 形式化核验。

**当前结论：尚未证明孪生素数猜想，也未获得新的无条件孪生素数正下界。** 已经得到的主要成果是：一个保留真实素数权的无条件 Type-II 归约、若干严格的核与因子分层恒等式、针对特定推法的反例和退化证明，以及对近期相关定理适用范围的核查。

固定差或固定和上的联合素性仍是缺口。当前研究判断和路线索引在 [§12](#12-研究状态与路线取舍)。各项失败试验的假设、证明和核验集中在[路线审计](parity_route_audit.md)。

## 内容导航

1. 研究结论与证据等级
2. 问题、符号和所需的最小突破
3. 无条件核心归约及证明
4. 剩余系数的精确符号结构
5. 已算出的正块为何没有产生净增益
6. 粗数中心化：无条件平均版本与 GRH 强版本
7. 素性检测核、几何放大和大除数尾
8. 奇偶性反模型与矩方法的严格限制
9. 已发现错误、单独不足和仍待研究的方向
10. 近期定理可以提供什么
11. 大模型证明数学的过程创新及其实际用法
12. [研究状态与路线取舍](#12-研究状态与路线取舍)
13. 附录与参考文献

---

## 1. 研究结论与证据等级

### 1.1 最重要的成果

固定 $0<\tau<1/4$，令 $U=X^\tau$，定义

$$
\alpha_U(r)=\sum_{\substack{a\mid r\\a>U}}\mu(a).
$$

对每个固定 $A>0$，有无条件归约

$$
\boxed{
\mathcal T(X)=C_2X+\mathcal B_\tau(X)
+O_{\tau,A}\!\left(\frac{X}{(\log X)^A}\right),
}
\tag{1.1}
$$

其中

$$
\mathcal T(X)=\sum_{X/2<n\le X}
\Lambda_{\mathbb P}(n-2)\Lambda_{\mathbb P}(n),
$$

$$
\boxed{
\mathcal B_\tau(X)=
\sum_{\substack{r>U,\ p>U,\ p\in\mathbb P\\
X/2<rp+2\le X}}
\alpha_U(r)(\log p)\Lambda_{\mathbb P}(rp+2),
}
\tag{1.2}
$$

$$
C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right).
$$

两个变量均有多项式尺度的下界：

$$
X^\tau<r,p<X^{1-\tau}.
$$

特别可以取 $\tau=1/4-\varepsilon$，其中 $0<\varepsilon<1/4$ 固定。这里保留 $p$ 与 $rp+2$ 的真实素性条件，没有将它们替换成密度模型。式（1.1）只使用经典零点自由区估计和 Bombieri–Vinogradov 定理，不依赖 RH、GRH 或近期预印本。

这一归约属于标准解析数论工具的明确组合。它的价值是固定了主项、符号、长因子范围和误差，不应将其包装成对奇偶性障碍的原创突破。

### 1.2 真正尚缺的结果

对于某个固定 $A>0$，若能沿一列无界的 $X$ 独立证明

$$
\boxed{
\mathcal B_\tau(X)\ge -C_2X+
\frac{X}{(\log X)^A},
}
\tag{1.3}
$$

就足以推出孪生素数无穷多。式（1.3）尚未证明。

仅由 $\mathcal T(X)\ge0$ 和式（1.1），可以得到

$$
\mathcal B_\tau(X)\ge-C_2X-
O_{\tau,A}(X/(\log X)^A).
$$

这个边界缺少正间隙。将式（1.1）移项不能成为式（1.3）的独立证明。

### 1.3 成果状态

| 项目 | 当前状态 | 对主问题的实际作用 |
|---|---|---|
| 真实素数权下的式（1.1） | 无条件推导，完整证明见 §3 | 把困难集中到明确的有符号双线性项 |
| $\alpha_U$ 的零、正、负响应分类 | 有限恒等式，见 §4 | 排除无效因子配置，揭示需要比较的真实正负层 |
| 某些有符号层具有正的 $X$ 级质量 | 标准下筛的推论，见 §5 | 正块真实存在，但与另一块的预算相抵 |
| 完整粗数主部及平均 Type-I 中心化 | 无条件，任意固定负对数精度，见 §6 | 提供另一种可用接口 |
| 全特征、复参数及 Mellin 频率的强中心化 | 以 Dirichlet GRH 为输入，见 §6 | 可支付一定总展开质量，未提供双端消去 |
| 单侧素性核和几何放大 | 无条件恒等式及筛上界，见 §7 | 可把合数负误差压小，均值正性仍待证明 |
| 局部信息反模型、Cauchy 退化 | 明确的信息不足或代数结论，见 §8 | 阻止将不足的统计条件误当成证明 |
| 近期行列式与图谱工具的局部应用 | 依赖明确版本和全部使用条件，见 §10 | 可处理部分组件，尚不能覆盖完整四算术权 |
| 式（1.3）或同等强度的正间隙 | 未证明 | 这是当前核心缺口 |

文中将结论分为四类：**精确恒等式、无条件推论、带明确输入的条件结论、研究设想**。对于“失败方向”，还区分逻辑上错误、在指定信息模型下不足，以及尚未完成；这些类别不能混为一谈。

## 2. 问题、符号和所需的最小突破

### 2.1 统一符号

所有对数均为自然对数，$X\to\infty$，$I_X=(X/2,X]$，$L=\log X$。

| 符号 | 定义 |
|---|---|
| $\mu(n)$ | Möbius 函数 |
| $\lambda(n)=(-1)^{\Omega(n)}$ | Liouville 函数 |
| $\Omega(n)$ | 计重数的素因子个数 |
| $\omega(n)$ | 不同素因子个数 |
| $P^-(n),P^+(n)$ | 最小、最大素因子 |
| $\Lambda(n)$ | $n=p^j$ 时为 $\log p$，其他时候为零 |
| $\Lambda_{\mathbb P}(n)$ | $n$ 为素数时为 $\log n$，其他时候为零 |
| $f*g$ | Dirichlet 卷积，$(f*g)(n)=\sum_{d\mid n}f(d)g(n/d)$ |
| $\mathbf1$ | 恒为 1 的算术函数 |
| $R_z(n)$ | $\mathbf1_{P^-(n)>z}$ |
| $\omega_{\mathrm B}(u)$ | Buchstab 函数，与 $\omega(n)$ 的因子计数含义不同 |

### 2.2 原猜想与更强目标

孪生素数猜想只要求距离 2 的素数对无穷多。它不要求先证明 Hardy–Littlewood 预测的渐近公式

$$
\mathcal T(X)\sim C_2X.
$$

这里常数为 $C_2$，因为区间长度是 $X/2$；完整区间 $n\le X$ 的预测主项为 $2C_2X$。

若某个固定 $A>0$ 上的式（1.3）成立，则在式（1.1）中取误差精度 $A+1$，沿该列充分大的 $X$ 有

$$
\mathcal T(X)\ge \frac{X}{2L^A}.
$$

每对素数的权重至多 $L^2$，所以

$$
\#\{n\in I_X:n,n-2\in\mathbb P\}
\ge\frac{X}{2L^{A+2}}.
\tag{2.1}
$$

这是一项充分条件，仍比单纯的无穷性强，但已允许任意固定的对数损失。后续工作不必一开始就追求完整渐近或固定比例的主项余量。

### 2.3 奇偶性障碍的准确含义

局部整除分布可以告诉我们“某个小整数 $d$ 整除候选的频率”，却不能仅凭这些频率保证候选中出现素数。陈氏定理给出素数与至多两个素因子的候选；在这种候选内部，素数与半素数恰好具有相反的 Liouville 符号。[R2]

若 $\mathcal C$ 是只含素数或半素数的候选集，则有精确式

$$
\#(\mathcal C\cap\mathbb P)
=\frac12\left(|\mathcal C|-\sum_{n\in\mathcal C}\lambda(n)\right).
\tag{2.2}
$$

证明 $|\mathcal C|$ 大，不等于已经控制第二项。这一差异贯穿本文。

---

## 3. 无条件核心归约及证明

本节给出不依赖其他研究笔记的证明。标准输入是经典零点自由区的 Möbius 和估计及 Bombieri–Vinogradov 定理。[R1, R3]

### 3.1 所用的平均算术级数估计

固定 $0<\theta<1/2$。对每个固定 $A>0$，有

$$
\sum_{\substack{d\le X^\theta\\d\ {\rm odd}}}
\sup_{J\subseteq[X/3,X]\ {\rm interval}}
\left|
\sum_{\substack{n\in J\\n\equiv2\pmod d}}\Lambda_{\mathbb P}(n)
-\frac{|J|}{\varphi(d)}
\right|
\ll_{A,\theta}\frac X{L^A}.
\tag{3.1}
$$

这是 BV 的固定半水平以内版本。若使用的文献只给固定端点，可以取间距 $X/L^K$ 的网格，在各网格点调用更高固定精度的 BV。相邻端点的逐模变化至多

$$
L\left(\frac{X}{dL^K}+1\right)
+\frac{X}{\varphi(d)L^K}.
$$

对 $d$ 求和后为 $O(XL^{2-K}+X^\theta L)$。选择固定充分大的 $K$，即可得到所需的最大区间版本。将 $\Lambda$ 换成 $\Lambda_{\mathbb P}$，即使逐模粗付 $O(\sqrt X L^2)$，总计 $O(X^{\theta+1/2}L^2)$ 也可支付。

后文的模数系数、外加权的上界及总变差只损失固定对数幂，均通过提高式（3.1）的精度处理。不需要假设逐个增长模数上的 GRH 估计。

### 3.2 两个调和 Möbius 和

定义

$$
A_0(Y)=\sum_{\substack{a\le Y\\a\ {\rm odd}}}\frac{\mu(a)}{\varphi(a)},
\qquad
A_1(Y)=\sum_{\substack{a\le Y\\a\ {\rm odd}}}
\frac{\mu(a)\log a}{\varphi(a)}.
$$

当 $Y<1$ 时令这些和为零。存在绝对常数 $c>0$，使

$$
\boxed{
A_0(Y)\ll e^{-c\sqrt{\log Y}},\qquad
A_1(Y)=-2C_2+O(e^{-c\sqrt{\log Y}})
}
\quad(Y\ge2).
\tag{3.2}
$$

证明如下。经典零点自由区给

$$
\sum_{n\le y}\mu(n)\ll y e^{-c_0\sqrt{\log y}}.
$$

部分求和，并利用 $1/\zeta(1+s)=s+O(s^2)$，得到收敛级数的定量尾估计

$$
M_0(Y):=\sum_{n\le Y}\frac{\mu(n)}n
\ll e^{-c_1\sqrt{\log Y}},
$$

$$
M_1(Y):=-\sum_{n\le Y}\frac{\mu(n)\log n}n
=1+O(e^{-c_1\sqrt{\log Y}}).
$$

对 $\Re s>0$，

$$
\sum_{a\ {\rm odd}}\frac{\mu(a)}{\varphi(a)a^s}
=\frac{H(s)}{\zeta(1+s)},
$$

$$
H(s)=
\frac1{1-2^{-1-s}}
\prod_{p>2}
\frac{1-p^{-s}/(p-1)}{1-p^{-1-s}}.
\tag{3.3}
$$

若 $H(s)=\sum h(d)d^{-s}$，则

$$
h(2^j)=2^{-j},\qquad
h(p^j)=-\frac1{p^j(p-1)}
\quad(p>2,\ j\ge1).
$$

故 $\sum |h(d)|d^{1/4}<\infty$。系数卷积给

$$
A_0(Y)=\sum_{d\le Y}h(d)M_0(Y/d),
$$

$$
-A_1(Y)=\sum_{d\le Y}h(d)
\{M_1(Y/d)-(\log d)M_0(Y/d)\}.
$$

将 $d$ 分在 $\sqrt Y$ 两侧，前段用零点自由区估计，后段用绝对收敛，就得到式（3.2），因为

$$
H(0)=2\prod_{p>2}\frac{p(p-2)}{(p-1)^2}=2C_2.
$$

这一计算也确定了后面主项的符号和归一化。

### 3.3 排除单个素因子时的一致性

对奇素数 $p$，令

$$
A_{0,p}(Y)=
\sum_{\substack{a\le Y\\a\ {\rm odd}\\p\nmid a}}
\frac{\mu(a)}{\varphi(a)}.
$$

有有限递推

$$
A_{0,p}(Y)=
\sum_{j\ge0}\frac{A_0(Y/p^j)}{(p-1)^j}.
\tag{3.4}
$$

将 $p^j\le\sqrt Y$ 与 $p^j>\sqrt Y$ 分开。前段的几何级数质量至多 2；后段由 $p-1\ge\sqrt p$ 控制为 $O(Y^{-1/4})$。因此

$$
A_{0,p}(Y)\ll e^{-c_2\sqrt{\log Y}}
\quad(Y\ge2),
\qquad
A_{0,p}(Y)\ll1
\quad(Y\ge1),
\tag{3.5}
$$

常数对全部奇素数 $p$ 一致。这一点允许 $p$ 随 $X$ 增长。

### 3.4 Vaughan 恒等式和第一项主部

先令 $U=V=X^\tau$，$0<\tau<1/4$。精确恒等式为

$$
\Lambda=
\Lambda_{\le V}
+\mu_{\le U}*\log
-\mu_{\le U}*\mathbf1*\Lambda_{\le V}
+\mu_{>U}*\mathbf1*\Lambda_{>V}.
\tag{3.6}
$$

在 $n\in I_X$ 上，$\Lambda_{\le V}(n-2)=0$。前驱素数幂的总误差为 $O(\sqrt X L^3)$，故

$$
\mathcal T(X)=I_1-I_2+\mathcal J_{\rm II}
+O(\sqrt X L^3),
\tag{3.7}
$$

其中

$$
I_1=
\sum_{\substack{a\le U\\a\ {\rm odd}}}\mu(a)
\sum_{\substack{n\in I_X\\n\equiv2\pmod a}}
\Lambda_{\mathbb P}(n)\log\frac{n-2}{a},
$$

$$
I_2=
\sum_{\substack{a\le U,\ b\le V\\a,b\ {\rm odd}}}
\mu(a)\Lambda(b)
\sum_{\substack{n\in I_X\\n\equiv2\pmod{ab}}}
\Lambda_{\mathbb P}(n),
$$

$$
\mathcal J_{\rm II}=
\sum_{\substack{a>U,\ b>V,\ c\ge1\\abc+2\in I_X}}
\mu(a)\Lambda(b)\Lambda_{\mathbb P}(abc+2).
\tag{3.8}
$$

偶数模数没有遗漏：区间内的素数 $n$ 为奇数，故 $n-2$ 的全部除数都是奇数。

函数 $\log((t-2)/a)$ 的高度为 $O(L)$，总变差为 $O(1)$。式（3.1）和部分求和给出

$$
I_1=
\left(\int_{X/2}^X\log(t-2)\,dt\right)A_0(U)
-\frac X2A_1(U)
+O_{\tau,A}(X/L^A).
$$

由于 $U=X^\tau$，式（3.2）说明

$$
\boxed{I_1=C_2X+O_{\tau,A}(X/L^A).}
\tag{3.9}
$$

这里保留了正确的积分，没有将变化的对数权未经核算地换成 $L$。

### 3.5 第二项没有隐藏的主项

把 $d=ab$ 合并后，系数满足

$$
\left|\sum_{\substack{ab=d\\a\le U,\ b\le V}}
\mu(a)\Lambda(b)\right|
\le\sum_{b\mid d}\Lambda(b)=\log d.
$$

所有模数 $d\le UV=X^{2\tau}$ 都处于固定 BV 半水平以内，所以

$$
I_2=\frac X2 H(U,V)+O_{\tau,A}(X/L^A),
$$

$$
H(U,V)=
\sum_{\substack{a\le U,\ b\le V\\a,b\ {\rm odd}}}
\frac{\mu(a)\Lambda(b)}{\varphi(ab)}.
\tag{3.10}
$$

不能假设 $a,b$ 互素。对 $b=p^j$ 实际拆开 $p\mid a$ 与 $p\nmid a$，得到

$$
\boxed{
\sum_{\substack{a\le U\\a\ {\rm odd}}}
\frac{\mu(a)}{\varphi(ap^j)}
=
\frac1{\varphi(p^j)}
\left(A_0(U)+\frac{A_{0,p}(U/p)}{p(p-1)}\right).
}
\tag{3.11}
$$

因此

$$
H(U,V)=
A_0(U)\sum_{\substack{p^j\le V\\p>2}}
\frac{\log p}{\varphi(p^j)}
+
\sum_{\substack{p^j\le V\\p>2}}
\frac{(\log p)A_{0,p}(U/p)}
{\varphi(p^j)p(p-1)}.
$$

第一和为 $O(\log V)$。第二和中，对 $p\le\sqrt U$ 使用式（3.5）；对 $p>\sqrt U$ 使用 $A_{0,p}=O(1)$ 和

$$
\sum_{j\ge1}\frac1{\varphi(p^j)}=\frac p{(p-1)^2},
\qquad
\sum_{p>\sqrt U}\frac{\log p}{(p-1)^3}\ll U^{-1}.
$$

于是

$$
H(U,V)\ll
\log(2V)e^{-c_3\sqrt{\log U}}+U^{-1},
$$

$$
\boxed{I_2=O_{\tau,A}(X/L^A).}
\tag{3.12}
$$

结合式（3.7）得到

$$
\mathcal T(X)=C_2X+\mathcal J_{\rm II}
+O_{\tau,A}(X/L^A).
\tag{3.13}
$$

### 3.6 合并自由因子并清除第二端的素数幂

令 $r=ac$。则

$$
\sum_{\substack{a\mid r\\a>U}}\mu(a)=\alpha_U(r),
$$

且 $r>U$。在 $\mathcal J_{\rm II}$ 中，$b=p^j>V$、$j\ge2$ 的绝对贡献至多

$$
\ll XL^2
\sum_{\substack{p^j>V\\j\ge2}}
\frac{\log p}{p^j}
\ll XV^{-1/2}L^3.
\tag{3.14}
$$

这里用到 $\sum_{ac\le Y}1\ll Y\log(2Y)$；素数幂倒数尾的估计可由其计数 $O(\sqrt Y\log Y)$ 部分求和得到。因为 $V=X^\tau$，式（3.14）小于任意固定负对数精度。

剩下的 $b$ 是真正的素数 $p$，于是 $\mathcal J_{\rm II}=\mathcal B_\tau+O_{\tau,A}(X/L^A)$，证明式（1.1）。

更一般地，含完整 $\Lambda(b)$ 的式（3.13）适用于固定 $0<\delta<\theta<1/2$ 下的

$$
U\ge X^\delta,\qquad V\ge2,\qquad UV\le X^\theta.
$$

若要再把 $b$ 换成真正的素数 $p$，并维持任意固定负对数精度，则还应给 $V$ 一个固定正幂下界；否则必须显式保留式（3.14）的误差。文中采用对称选择 $U=V=X^\tau$，两端均为多项式长变量。

## 4. 剩余系数的精确符号结构

### 4.1 系数只看可见小素因子的集合

对 $r>1$，由 $\sum_{d\mid r}\mu(d)=0$，有

$$
\alpha_U(r)=
-\sum_{\substack{d\mid r\\d\le U}}\mu(d).
\tag{4.1}
$$

定义小素因子的平方自由核

$$
s_U(r)=\prod_{\substack{p\mid r\\p\le U}}p.
$$

由于 $\mu(d)\ne0$ 的除数是平方自由的，且 $d\le U$ 的素因子都不超过 $U$，式（4.1）严格等于

$$
\alpha_U(r)=
-\sum_{\substack{d\mid s_U(r)\\d\le U}}\mu(d).
\tag{4.2}
$$

所以有三种精确状态：

| 条件 | $\alpha_U(r)$ | 证明 |
|---|---:|---|
| $s_U(r)=1$，即 $P^-(r)>U$ | $-1$ | 唯一可见除数为 1 |
| $1<s_U(r)\le U$ | $0$ | 全部平方自由小因子除数已经被求和，Möbius 和为零 |
| $s_U(r)>U$ | 可正可负 | 只看见部分除数，需保留截断符号 |

因此，“恰有一个不超过 $U$ 的不同素因子，其余素因子都大于 $U$”的全部 $r$，在真实素数权下逐点不贡献。该小素因子的幂次不会改变这一结论。

若 $s=s_U(r)>U$，但 $s$ 的全部真除数都不超过 $U$，则

$$
\boxed{\alpha_U(r)=\mu(s).}
\tag{4.3}
$$

两个可见小素因子的乘积刚越过阈值时给正号；三个这样的可见因子可以给负号。因此不能把整个 Type-II 系数当作非正权或非负权。

一个仅用于核对符号的有限例子是 $U=10$：$\alpha_U(13)=-1$，$\alpha_U(35)=1$。并且 $13\cdot17+2=223$、$35\cdot13+2=457$ 都是素数，说明真实素数端也允许这两种符号。该例不承担任何渐近证明。

### 4.2 多项式尺度带来的有限因子层

若固定

$$
\frac15<\tau<\frac14,\qquad U=X^\tau,
$$

则式（1.2）中的 $r<X^{1-\tau}$。在 $P^-(r)>U$ 的部分，

$$
\Omega(r)<\frac{1-\tau}{\tau}<4,
$$

故 $\Omega(r)\le3$。这把一个部分限制到一、二、三个大素因子的有限层。

但 $s_U(r)>U$ 的部分仍可能含许多小素因子，不能把整个余项都宣布成有限个大素因子层。真正需要控制的是这一截断符号层与粗层在两个真实素数条件下的净差。

## 5. 已算出的正块为何没有产生净增益

本节给出一个真实的有符号正下界，同时完整说明它为什么还不是孪生素数的正下界。所有权重仍然是实际素数权。

### 5.1 两层的精确分解

固定 $1/5<\tau<1/4$，$U=X^\tau$。定义

$$
\mathcal M_0=
\sum_{\substack{r>U,\ P^-(r)>U\\p>U,\ p\in\mathbb P\\rp+2\in I_X}}
(\log p)\Lambda_{\mathbb P}(rp+2)\ge0,
$$

$$
\mathcal M_*=
\sum_{\substack{r>U,\ s_U(r)>U\\p>U,\ p\in\mathbb P\\rp+2\in I_X}}
\alpha_U(r)(\log p)\Lambda_{\mathbb P}(rp+2).
$$

式（4.2）给出有限精确式

$$
\boxed{\mathcal B_\tau=-\mathcal M_0+\mathcal M_*.}
\tag{5.1}
$$

$\mathcal M_*$ 包括该层全部正负项，绝非把负项删去后的“正质量”。

再定义

$$
\mathcal P_U(X)=
\sum_{n\in I_X}\Lambda_{\mathbb P}(n)
R_U(n-2)\log(n-2).
\tag{5.2}
$$

将 $\mathcal M_0$ 按 $m=rp=n-2$ 合并：素数 $m$ 不出现；粗合数 $m$ 的每个不同素因子 $p$ 都满足 $p>U$、$m/p>U$。因此其内和为
$\sum_{p\mid m}\log p=\log\operatorname{rad}(m)$。于是

$$
\boxed{
\mathcal M_0=\mathcal P_U-\mathcal T-\mathcal E_{\rm sq},
\qquad
0\le\mathcal E_{\rm sq}\ll XL^2/U.
}
\tag{5.3}
$$

平方因子误差的证明是

$$
\mathcal E_{\rm sq}
\le L^2\sum_{p>U}\lfloor X/p^2\rfloor
\ll XL^2/U.
$$

把式（5.1）、（5.3）代入已经证明的式（1.1），消去两边的 $\mathcal T$，得到

$$
\boxed{
\mathcal M_*=\mathcal P_U-C_2X+
O_{\tau,A}(X/L^A).
}
\tag{5.4}
$$

这是一个可计算的主项匹配关系，不能再把它当作独立于 $\mathcal P_U$ 的额外收入。

### 5.2 一个确实成立的有符号正下界

经典线性下筛给

$$
\boxed{
\liminf_{X\to\infty}\frac{\mathcal P_U(X)}{C_2X}
\ge4\log\!\left(\frac1{2\tau}-1\right).
}
\tag{5.5}
$$

说明其常数和量词如下。先固定足够小的 $\eta>0$，取

$$
D=X^{1/2-\eta},\qquad
s_\eta=\frac{1/2-\eta}{\tau}>2.
$$

对非负序列
$a_m=\Lambda_{\mathbb P}(m+2)\mathbf1_{m+2\in I_X}$
筛去不超过 $U$ 的奇素因子。底质量为 $X/2$，局部密度为
$g(p)=1/(p-1)$（$p>2$），$g(2)=0$。BV 支付全部 $d\le D$ 的余项，且

$$
V(U)=\prod_{3\le p\le U}\left(1-\frac1{p-1}\right)
\sim \frac{2C_2e^{-\gamma}}{\tau L}.
$$

线性筛函数在本参数范围为

$$
f(s)=\frac{2e^\gamma}{s}\log(s-1)
\qquad(2\le s\le4).
$$

将 $\log(n-2)\ge L-O(1)$ 乘回，得到

$$
\liminf_{X\to\infty}\frac{\mathcal P_U(X)}{C_2X}
\ge
\frac{2}{1/2-\eta}
\log\!\left(\frac{1/2-\eta}{\tau}-1\right).
$$

先对每个固定 $\eta$ 令 $X\to\infty$，再令 $\eta\downarrow0$，得到式（5.5）。这里调用的是经典线性筛定理；[R2] 的网页给出定理和筛函数，并将完整证明指向 Friedlander–Iwaniec 的专著。

由式（5.4），

$$
\boxed{
\liminf_{X\to\infty}\frac{\mathcal M_*}{C_2X}
\ge4\log\!\left(\frac1{2\tau}-1\right)-1.
}
\tag{5.6}
$$

当

$$
\frac15<\tau<
\frac1{2(1+e^{1/4})}
=0.218911749557\ldots
$$

时，右端严格为正。例如取 $\tau=0.21$，右端是
$0.291093569052\ldots$，故充分大的 $X$ 上

$$
\boxed{\mathcal M_*(X;X^{0.21})\ge0.29\,C_2X.}
\tag{5.7}
$$

这是一项无条件的真实有符号下界；它既保留 $p$ 的素性，也保留 $rp+2$ 的素性。

### 5.3 为什么仍然没有越过奇偶边界

两个层同时满足

$$
\mathcal M_0=\mathcal P_U-\mathcal T+O(XL^2/U),
\qquad
\mathcal M_*=\mathcal P_U-C_2X+O_{\tau,A}(X/L^A).
$$

只用显然的 $\mathcal M_0\le\mathcal P_U$，最终至多得到

$$
\mathcal B_\tau\ge-C_2X-O_{\tau,A}(X/L^A).
$$

式（5.7）的正下界与负层中的 $\mathcal P_U$ 共享来源；它尚未构成额外的净余量。将该正下界加到一个已经包含同一 $\mathcal P_U$ 的预算上，是重复计算。

因此，这项计算的价值是：证明真实正层确实存在，并精确识别它被什么抵消。下一步需要的是两层之间的新相对估计，或直接控制 $\mathcal B_\tau$ 的单侧余量。

### 5.4 原始三变量系数的另一条精确式

为了检验任何重新分解，令 $W=U=V$，
$D_W(m)=\sum_{d\mid m,d\le W}\mu(d)$，并写

$$
m_{>W}=\prod_{\substack{p\mid m\\p>W}}p^{v_p(m)}.
$$

对 $m>W$，逐项整理得到

$$
B_{W,W}(m)=
\Lambda(m)-D_W(m)\log m_{>W}-E_W(m),
\tag{5.8}
$$

$$
E_W(m)=
\sum_{\substack{p\le W,\ j\ge2\\p^j>W,\ p^j\mid m}}
(\log p)D_W(m/p^j).
$$

证明只需先固定 $b\mid m$，使用
$\sum_{a\mid m/b,a>W}\mu(a)=\mathbf1_{m/b=1}-D_W(m/b)$。
若 $p>W$，去除 $p$ 的幂不改变 $D_W$；其余项正是 $E_W$。

特别地，

$$
P^-(m)>W\quad\Longrightarrow\quad
B_{W,W}(m)=\Lambda(m)-\log m.
\tag{5.9}
$$

在平方自由 $m=pqr$、$p<q\le W<r$、$m>W^3$ 时，

$$
B_{W,W}(m)=(\log r)\mathbf1_{pq>W}.
$$

所以“原始 $B_{W,W}$ 在所有合数上非正”是错误的；它只在完全粗的合数上非正。跨阈值的素数幂项 $E_W$ 必须支付，按 §3.6 的方法其带 $O(L)$ 权的绝对总量为 $O(XW^{-1/2}L^3)$。

## 6. 粗数中心化：无条件平均版本与 GRH 强版本

直接归约已经足够作为主线。本节保留另一种有用接口，并说明其准确强度。

### 6.1 完整粗数密度

取

$$
T_z=\sqrt L,\qquad z=e^{T_z},
\qquad
b_z(v)=\frac1{T_z}\omega_{\mathrm B}(v/T_z),
$$

$$
W_z(n)=b_z(\log n)^{-1},\qquad
\Xi_z(n)=R_z(n)\{W_z(n)-\Lambda_{\mathbb P}(n)\}.
\tag{6.1}
$$

Buchstab 函数定义为：$1\le u\le2$ 时
$\omega_{\mathrm B}(u)=1/u$，$u>2$ 时
$(u\omega_{\mathrm B}(u))'=\omega_{\mathrm B}(u-1)$。
按单位区间归纳，
$1/2\le\omega_{\mathrm B}(u)\le1$。

更强的、对增长参数一致的估计是

$$
\left|\omega_{\mathrm B}(u)-e^{-\gamma}\right|
\le\frac2{\lfloor u\rfloor!}.
\tag{6.2}
$$

证明见附录 A。它保证
$W_z(n)=e^\gamma T_z\{1+O(e^{-\sqrt L})\}$
统一于 $I_X$，并且

$$
\|W_z\|_\infty+\operatorname{Var}_{I_X}W_z\ll T_z.
\tag{6.3}
$$

完整 $b_z$ 消除了粗数轮廓本身的偏差。不能在要求极高精度时，先以常数密度代替它，再把遗漏的轮廓误差误称为相关消去。

### 6.2 无条件平均中心化定理

对每个固定 $0<\theta<1/2$、$A>0$，有

$$
\boxed{
\sum_{d\le X^\theta}
\sup_{J\subseteq I_X\ {\rm interval}}
\left|\sum_{\substack{n\in J\\n\equiv2\pmod d}}\Xi_z(n)\right|
\ll_{A,\theta}X/L^A.
}
\tag{6.4}
$$

此外，

$$
\boxed{
\mathcal A_z(X):=
\sum_{n\in I_X}\Lambda_{\mathbb P}(n-2)R_z(n)W_z(n)
=C_2X+O_A(X/L^A).
}
\tag{6.5}
$$

下面给出完整的误差机制。取偶数

$$
k=2\lfloor\sqrt L/16\rfloor,\qquad
Y_0=z^k\le X^{1/8}.
$$

对粗条件作相邻阶 $k-1,k$ 的 Bonferroni 夹逼。所有出现的平方自由除数 $e$ 都满足 $e\le Y_0$。令

$$
G=1+\sum_{p\le z}\frac1p+
\sum_{3\le p\le z}\frac1{p-1}=O(\log L),
\quad
\epsilon_B=G^k/k!
\ll e^{-c\sqrt L\log L}.
$$

对于奇数 $d$，CRT 给出

$$
\sum_{\substack{n\in J\\n\equiv2\pmod d}}R_z(n)
=\frac{|J|}{d}
\prod_{\substack{p\le z\\p\nmid d}}(1-1/p)
+O\!\left(\frac Xd\epsilon_B+Y_0\right).
\tag{6.6}
$$

因为与 $d$ 共享素因子的 $e$ 不可能整除 $n\equiv2\pmod d$，其余 $e$ 各给 $|J|/(de)+O(1)$。夹逼宽度由第 $k$ 个基本对称和控制，不预先假设它带有粗数密度因子。

关键局部因子为

$$
\frac1d\prod_{\substack{p\le z\\p\nmid d}}(1-1/p)
=\frac{V_0(z)}{\varphi(d)}\kappa_z(d),
$$

$$
V_0(z)=\prod_{p\le z}(1-1/p),\qquad
\kappa_z(d)=\prod_{\substack{p\mid d\\p>z}}(1-1/p).
\tag{6.7}
$$

不能在 $d>z$ 时遗漏 $\kappa_z(d)$，但它满足

$$
0\le1-\kappa_z(d)\le
\frac{\log d}{z\log z}.
$$

经典 Mertens 乘积估计给

$$
V_0(z)=\frac{e^{-\gamma}}{T_z}
\{1+O(e^{-cL^{1/4}})\}.
$$

式（6.3）的部分求和，加上
$\sum_{d\le D}1/\varphi(d)\ll\log D$，表明式（6.6）乘回 $W_z$ 后，所有 $d\le D=X^\theta$ 的总误差至多

$$
\begin{split}
O_\theta\bigl(&XL e^{-cL^{1/4}}+
XL e^{-\sqrt L}
+XL^2/(zT_z)\\
&+T_zXL\epsilon_B+T_zDX^{1/8}\bigr)
\ll_{A,\theta}X/L^A.
\end{split}
\tag{6.8}
$$

普通 CRT 的组合模数 $de$ 不需要处于 BV 范围；这里只是整数计数。真实素数项另用式（3.1）相减。偶数 $d$ 上两项均为零。这证明式（6.4）。

为证明式（6.5），对
$\sum_{I_X}\Lambda_{\mathbb P}(n-2)R_z(n)$
作同样夹逼。实际前驱素数强迫 $n$ 为奇数，因此只筛奇素数，所得模数 $e$ 也是奇数。模数 $e\le X^{1/8}$，剩余类 $-2\pmod e$ 与 $e$ 互素，可直接用 BV。局部概率变为 $1/(p-1)$，且有有限精确式

$$
\prod_{3\le p\le z}\left(1-\frac1{p-1}\right)
=2C_2(z)V_0(z),
\qquad
C_2(z)=C_2\{1+O(1/z)\}.
\tag{6.9}
$$

乘回 $W_z$ 后即得到 $C_2X$，全部误差由式（6.8）同类预算支付。

### 6.3 与直接核心的关系

定义

$$
\mathcal E_\tau(X)=
\sum_{n\in I_X}B_{U,U}(n-2)\Xi_z(n),
\qquad U=X^\tau.
$$

在
$\sum\Lambda_{\mathbb P}(n-2)\Xi_z(n)=\mathcal A_z-\mathcal T$
中使用 Vaughan 恒等式。两项 Type I 由式（6.4）消去，得到

$$
\boxed{
\mathcal T(X)=C_2X-\mathcal E_\tau(X)+O_{\tau,A}(X/L^A).
}
\tag{6.10}
$$

与直接归约比较，

$$
\mathcal E_\tau=-\mathcal B_\tau+O_{\tau,A}(X/L^A).
\tag{6.11}
$$

更原始地，有

$$
\sum_{n\in I_X}B_{U,U}(n-2)R_z(n)W_z(n)
=O_{\tau,A}(X/L^A).
\tag{6.12}
$$

这是两种表示之间的主部消去。直接余项需要下界，中心化余项需要上界；两者符号相反。式（6.12）本身不控制真实素数端与粗密度端的差。

### 6.4 更强的逐特征、逐频率接口

以下将 **Dirichlet GRH 作为明确的数学输入**；§11 另说明有关该输入的公开形式化验证记录。本节的推导不作为 §3 的前提。

仍可取 $z=e^{\sqrt L}$。固定 $\delta,C_0,C_s>0$，令

$$
X^\delta\le N\le X^{C_0},\quad
J\subseteq[N,2N]\ \text{为区间},\quad
1\le q\le X^{C_0},\quad |t|\le X^{C_0},
$$

$$
\Re s\ge0,\qquad |s|L\le C_s.
$$

在正实轴定义卷积密度

$$
a_s(v)=\mathbf1_{v>T_z}\frac{1-e^{-sv}}v,\qquad
a_*(v)=\mathbf1_{v>T_z}\frac1v,
$$

$$
h_s(v)=\sum_{j\ge1}\frac{(-1)^j}{j!}a_s^{*j}(v),
\qquad
b_z(v)=\sum_{j\ge1}\frac1{j!}a_*^{*j}(v).
$$

对每个有限 $v$，这些和都只有有限项；第二式等于 §6.1 的 Buchstab 密度。置

$$
F_n(s)=\prod_{p\mid n}(1-p^{-s}),\qquad
\eta_s(v)=h_s(v)/b_z(v),
$$

$$
\widetilde r_{z,s}(n)=
R_z(n)\{\mu(n)F_n(s)-\eta_s(\log n)\}.
$$

则对模 $q$ 的任意 Dirichlet 特征 $\chi$，存在固定 $B$ 使

$$
\boxed{
\sum_{n\in J}\widetilde r_{z,s}(n)\chi(n)n^{it}
\ll_{\delta,C_0,C_s}
|s|Nz^{-1/2}L^B.
}
\tag{6.13}
$$

证明的关键是保留全部因子层，而非截去一段后猜测主部。GRH 的扭曲素数显式公式给

$$
\sum_{p\le Y}\chi(p)(\log p)p^{it}
=\mathbf1_{\chi=\chi_0}\int_2^Y y^{it}\,dy
+O\!\left(\sqrt Y\log^{B_0}(qY(|t|+3))\right).
$$

将 $p^{it}$ 留在显式公式中，避免额外的 $1+|t|$ 损失。对权
$(1-y^{-s})/(y\log y)$
部分求和，离散调和素数测度与连续测度的累积误差是
$O(|s|z^{-1/2}L^{B_0})$，总变差是 $O(|s|L)=O(1)$。

按平方自由素因子的排列写成卷积后，逐个坐标替换的第 $j$ 层误差至多
$jN\epsilon_s A_s^{j-1}/j!$。所有层求和为
$O(N\epsilon_s e^{A_s})$。重复素因子造成的碰撞误差为
$O(N|s|^2L^2/z)$，可支付。
正粗数密度同理，其总卷积质量只多出 $O(L/T_z)$。
最后
$\|\eta_s\|_\infty+\operatorname{Var}\eta_s\ll |s|T_z$，
部分求和完成式（6.13）。

在 $s=0$ 的导数给出 $\Xi_z$，因为

$$
\left.\frac{d}{ds}\{\mu(n)F_n(s)\}\right|_{s=0}
=-\Lambda_{\mathbb P}(n),
\qquad
\eta'_0(v)=-1/b_z(v).
$$

这也解释了中心化对象的来源。

式（6.13）能够支付总绝对系数质量不超过
$z^\alpha L^K$、固定 $\alpha<1/2$ 的展开。它**不能**无代价地支付多项式数量的任意 Fourier 频率或双端点算术权。单个线性测试的误差很小，并不意味着把所有测试相加后仍然很小。

## 7. 素性检测核、几何放大和大除数尾

核方法解决了“逐点如何区分素数与合数”，但其平均值仍然需要新的算术估计。本节给出已经严格掌握的部分。

### 7.1 一个对真实素因子成立的单侧核

对平方自由 $N\in I_X$，取 $0<c\le1$、$s=c/L$，记

$$
F_N(s)=\prod_{p\mid N}(1-p^{-s}),\qquad
q_N=N^{-s/4},\qquad
\kappa_N=2q_N(1-q_N^2).
$$

定义

$$
\boxed{
K_c(N)=
\frac{\log N}{\kappa_N}
\bigl[(1+q_N)^2F_N(s/2)-F_N(s)\bigr].
}
\tag{7.1}
$$

在非平方自由 $N$ 上令其为零。则

$$
K_c(N)=\log N\quad(N\in\mathbb P),
\qquad
K_c(N)\le0\quad(N\ {\rm composite}).
\tag{7.2}
$$

素数响应由直接代入得到。合数响应来自

$$
\frac{F_N(s)}{F_N(s/2)}
=\prod_{p\mid N}(1+p^{-s/2})
\ge(1+N^{-s/4})^2.
$$

证明后一不等式：若不同素因子有 $k\ge2$ 个，函数
$\log(1+e^{-x})$ 严格凸；对 $\log p$ 使用 Jensen，再使用
$k\log(1+e^{-a/k})$ 随 $k$ 递增即可。真实平方自由半素数的两素因子不同，故其值严格为负，不能把抽象等频极限当作实际等号。

在真实前驱素数权下，令

$$
\mathcal S_c(X)=
\sum_{N\in I_X}\Lambda_{\mathbb P}(N-2)\mu^2(N)K_c(N).
$$

有统一界

$$
\boxed{
0\le\mathcal T(X)-\mathcal S_c(X)\le Cc^2X.
}
\tag{7.3}
$$

其中半素数层的误差实际为 $O(c^3X)$。这里的常数与 $c$、因子层数无关；证明的统一层估计见附录 B。

更具体地，若 $N=p_1p_2$，令
$v=s(\log p_1-\log p_2)/4$，则

$$
-K_c(N)=
\log N\,
\frac{F_N(s/2)}{1-q_N^2}(\cosh v-1).
\tag{7.4}
$$

这把半素数负误差精确定位在因子不平衡上。它是有效的误差说明，但不能推出核的均值为正。

### 7.2 几何放大可以把合数误差压到任意对数精度

令

$$
h_c(N)=\frac{F_N(s)}{1-N^{-s}},\qquad
K_{m,c}(N)=K_c(N)h_c(N)^m,\quad m\in\mathbb Z_{\ge0}.
$$

素数上 $h_c=1$。平方自由合数上，合并因子并对两个因子作平衡比较，得到

$$
0\le h_c(N)\le\tanh(c/4)<1.
$$

所以在同一真实权下，

$$
\boxed{
0\le\mathcal T(X)-\mathcal S_{m,c}(X)
\le Cc^2\tanh(c/4)^mX.
}
\tag{7.5}
$$

固定 $c=1$、取 $m$ 为足够大的固定倍数乘 $\log L$，误差即可小于任意预先指定的 $X/L^A$。这证明了核逼近的强度；尚未证明的是同一参数下 $\mathcal S_{m,c}$ 的正下界。

### 7.3 可计算头部与不可忽略尾部

固定 $0<\theta<1/2$，$D=X^\theta$。记

$$
v_-(p)=(1-p^{-s/2})(1-p^{-s})^m,\qquad
v_+(p)=(1-p^{-s})^{m+1},
$$

$$
Q_\pm(d)=\prod_{p\mid d}(1-v_\pm(p))
\quad(d\ {\rm squarefree}),
$$

$$
W_-(N)=\frac{\log N(1+q_N)^2}{\kappa_N(1-N^{-s})^m},
\qquad
W_+(N)=\frac{\log N}{\kappa_N(1-N^{-s})^m}.
$$

由有限 Euler 恒等式，

$$
K_{m,c}(N)=
W_-(N)\sum_{d\mid N}\mu(d)Q_-(d)
-W_+(N)\sum_{d\mid N}\mu(d)Q_+(d).
$$

令 $\mathcal H_{m,c}(X;D)$ 为在这个精确式中只保留 $d\le D$，再乘
$\Lambda_{\mathbb P}(N-2)\mu^2(N)$ 求和所得的实际头部；令
$\mathcal R_{m,c}=\mathcal S_{m,c}-\mathcal H_{m,c}$
为实际尾部。

两种参数制度必须分开：

| 参数制度 | 已计算的头部 | 尾部的实际含义 |
|---|---|---|
| $m$ 固定，$c=L^{-3}$ | $\mathcal H=C_2\theta^mX+O_{m,\theta}(X/L)$ | $\mathcal R=\mathcal T-C_2\theta^mX+O_{m,\theta}(X/L)$ |
| $c=1,\ m=\lceil B\log L\rceil$，固定 $B$ 足够大 | 对预先指定的 $A$，$\mathcal H=O_A(X/L^A)$ | 同一精度下 $\mathcal R=\mathcal T+O_A(X/L^A)$ |

第二行所用的统一估计为

$$
|\mathcal H_{m,c}(X;X^\theta)|
\ll_{c,\theta,B}
XL\left(\frac{1-e^{-c\theta}}{1-e^{-c}}\right)^m
+O_A(X/L^A),
\tag{7.6}
$$

其中 $c>0$ 固定、$m\le B\log L$，且
$(1-e^{-c\theta})^m\log L\le1$。其推导及平方自由条件的成本见附录 C。

因此，增强素性逼近时，BV 可见的头部也会衰减；可能存在的素数主量仍在尾部。固定 $m$ 的常数不能直接延伸到增长的 $m$，更不能把头部主项保留下来、同时用另一参数制度把负误差消掉。

### 7.4 一个完全有限的恒等式解释抵消

令

$$
A_j(d)=\sum_{p\mid d}(\log p)^j,\qquad j\ge1.
$$

对每个平方自由 $N>1$，有

$$
\boxed{
-(\log N)^{1-j}
\sum_{d\mid N}\mu(d)A_j(d)
=\Lambda_{\mathbb P}(N).
}
\tag{7.7}
$$

因为

$$
\sum_{d\mid N}\mu(d)A_j(d)
=-\sum_{p\mid N}(\log p)^j
\sum_{e\mid N/p}\mu(e),
$$

右端仅在 $N$ 自身为素数时非零。

在式（7.7）的稳定表达式中，若 $P^-(N)>D$，可见头部只有 $d=1$，而 $A_j(1)=0$。于是粗尾逐点就是素数专用权；所有可见合数的头尾逐点抵消。

这不等于说有限 $c$ 的原始头部在素数上逐点为零：后者还含一个均值消去的基线项。只有先完成正确的有限展开和均值消去，才能使用稳定式解释主项。

还可精确计算某些尾部正块。设 $N=PM$ 平方自由，$M$ 完全 $D$-粗，$P$ 有 $r\ge2$ 个素因子，$P>D$ 而其每个真除数都不超过 $D$。则式（7.7）的大除数尾为

$$
(-1)^{r+1}\frac{A_j(P)}{(\log N)^{j-1}}.
\tag{7.8}
$$

奇数 $r\ge3$ 给正块，偶数 $r$ 给负块；它们仍须与同一个完整尾部中的其他项比较。没有支付全部负块的正块计数，不能直接推出正间隙。

## 8. 奇偶性反模型与矩方法的严格限制

### 8.1 一个定义在真实整数上的反模型

为了判断一组统计信息是否足够，取

$$
u=(\log L)^2,\qquad z_*=X^{1/u},
$$

$$
\beta(n)=2C_2\mathbf1_{2\nmid n}
\prod_{\substack{p\mid n\\p>2}}\frac{p-1}{p-2},
\qquad
a_X(n)=\beta(n)\{1+\mu(n)R_{z_*}(n)\}.
\tag{8.1}
$$

这里 $z_*$ 是本节反模型的参数，与 §6 的 $z=e^{\sqrt L}$ 分开。

有如下无条件结论：

1. $a_X(n)\ge0$，但在 $I_X$ 的每个素数上，$a_X(n)=0$。
2. 对每个固定 $0<\theta<1$、$A>0$，

$$
\sum_{d\le X^\theta}
\left|
\sum_{\substack{n\in I_X\\d\mid n}}a_X(n)
-\mathbf1_{2\nmid d}\frac{X}{2\varphi(d)}
\right|
\ll_{\theta,A}X/L^A.
\tag{8.2}
$$

3. 对任何只依赖 $p\le y\le z_*$ 的小素因子向量、绝对值至多 1 的函数 $U_0$，

$$
\sum_{n\in I_X}
(a_X(n)-\beta(n))U_0((v_p(n))_{p\le y})
=O_A(X/L^A).
\tag{8.3}
$$

4. 裸奇偶平均满足

$$
\sum_{n\in I_X}a_X(n)\mu(n)
=O(Xu/L).
\tag{8.4}
$$

最后一个界没有宣称任意对数精度；它只是比 $X/L^{1/2-\varepsilon}$ 更小。证明见附录 D。

这个模型同时保留高水平局部除数分布、小因子测试和一定强度的裸 Möbius 消去，却没有任何素数质量。它说明这些信息的组合仍不足以强迫素数正性。

**它不是孪生素数猜想的反例。** $a_X$ 没有精确的“$n-2$ 是素数”支撑。保留并使用这一真实算术支撑，正是 §3 的核心还允许增加的信息。本反模型不排除更强的双端结构或特殊算子关系。

### 8.2 Cauchy 在一个自然中心化上精确退化

取非负实际权 $w(n)=\Lambda_{\mathbb P}(n-2)$，固定正数中心 $a$，并令

$$
Q=\sum w(n)R_z(n),\quad
T_1=\sum w(n)\Lambda_{\mathbb P}(n),\quad
T_2=\sum w(n)\Lambda_{\mathbb P}(n)^2.
$$

在 $I_X$ 上，素数自动为 $z$-粗。设

$$
q(n)=R_z(n)\{a-\Lambda_{\mathbb P}(n)\}.
$$

则精确地

$$
M:=\sum wq=aQ-T_1,\qquad
V:=\sum wq^2=a^2Q-2aT_1+T_2.
$$

Cauchy 的 $M^2\le QV$ 消去公共项后，等价于

$$
\boxed{T_1^2\le QT_2.}
\tag{8.5}
$$

当 $T_1=0$ 时等号成立。因此这个二阶矩步骤不能排除“没有孪生素数”的边界。

更强地，若 $2a\le\log(X/2)$，则

$$
V-a^2Q
=\sum w(n)\Lambda_{\mathbb P}(n)
\{\log n-2a\}\ge0.
\tag{8.6}
$$

所以在这个设定里，试图证明
$V\le(1-\delta)a^2Q$、固定 $\delta>0$，方向就是错误的，而非单纯技术不够。

这里是**常数中心**的精确代数诊断。不能未经重新加权就把这些等式原样套给变量中心 $b_z(\log n)^{-1}$，也不能据此否定所有二阶矩方法。可以得到的结论仅是：上述 Cauchy 路径没有增加区分素数与合数所需的信息。

### 8.3 保留符号的谱方法还缺什么

在有限维 Hilbert 空间中，设 $A$ 自伴，$(u_v)$ 正交，$f=\sum f_vu_v$。写

$$
\|A^Rf\|^2=D_R(f)+O_R(f),
$$

$$
D_R(f)=\sum_v|f_v|^2\|A^Ru_v\|^2,
\quad
O_R(f)=\sum_{v\ne v'}\overline{f_v}f_{v'}
\langle A^Ru_v,A^Ru_{v'}\rangle.
$$

若能对**实际算术系数**证明
$O_R(f)\le B_R D_R(f)$，则谱测度的 Hölder 不等式给

$$
\boxed{
|\langle f,Af\rangle|
\le\|f\|^{2-1/R}
\{(1+B_R)D_R(f)\}^{1/(2R)}.
}
\tag{8.7}
$$

只需单侧控制非对角项，不必先证明其绝对值很小。这是一个可用的严格引理；在目标系数上证明足够好的 $B_R$ 仍然未完成。

单纯把符号挪入对角酉矩阵 $U$，将 $A$ 换成 $U^*AU$，不改变谱、闭路径迹或原来的范数损失。闭路径中的相位会相消。新的节省必须来自对实际开路径的非对角相关估计。

对于沿用某类图展开的方案，还存在明确的尺度限制。若状态规模为 $S$，最大活跃素数的对数为 $M_p$，路径预算为 $RJM_p\lesssim L$、$\log S\asymp JM_p$，而粗截断要求 $M_p\ge L/u$，则 $R\lesssim u/J$。若相干损失仍为 $S^a$，要在取 $2R$ 次根后只付固定对数幂，必须

$$
a\lesssim\frac{u^2\log L}{J^2L}.
\tag{8.8}
$$

在 $u=(\log L)^2$ 的参数制度下，右端趋零；固定的平方根节省仍不够。此限制只针对这套路径预算，不能扩大成“所有图方法不可能成功”。

## 9. 已发现错误、单独不足和仍待研究的方向

### 9.1 路线审计总表

| 方向或主张 | 判定 | 原因或可保留内容 |
|---|---|---|
| 用已证正块直接补出孪生素数余量 | 推法错误 | §5 的正负层共享 $\mathcal P_U$，漏计负层会重复计算主项 |
| $B_{U,U}$ 在所有合数上非正 | 命题错误 | §5.4 的三素因子公式给实际正值 |
| 固定核阶数的渐近可直接用于增长阶数 | 推法错误 | 常数、Taylor 余项和归一化随阶数增长；正确增长阶数估计使头部变小 |
| 由某个 Cauchy 方差界直接逼出正性 | 本文具体形式错误或退化 | 式（8.5）在零素数质量上取等；式（8.6）反驳所需严格方差缩减 |
| 主特征中心化后任意算术相关都小 | 推法错误 | 单端测试须支付展开总质量，不能凭线性测试升级为双端相关 |
| 将高维整数点或 Zariski 稠密性限制到固定低维截面 | 推法错误 | 稠密集合可以避开某个指定真闭子集；固定差为 2 的截面需要独立分布定理 |
| 普通 Möbius/Chowla 平均足以处理所有粗筛权 | 单独不足 | 权改变支撑；式（8.1）给出精确信息不足的例子 |
| 加强局部算术级数分布就必能突破奇偶性 | 单独不足 | 反模型甚至匹配任意固定 $X^\theta,\theta<1$ 的局部规格 |
| 找到一个素性代数判据 | 正确但单独不足 | 点上分类不等于对移位素数集合的正均值估计 |
| 把有限域孪生结果直接搬到整数 | 尚无合法转移 | 有限域的 Frobenius、几何与参数平均不可直接用作整数定理 |
| 将两平滑变量行列式定理用于四个任意算术权 | 超出已核定理 | Poisson 使用的平滑性是真实前提，见 §10 |
| 对真实 Type II 做新单侧估计 | 应继续研究 | 直接瞄准式（1.3），但目前没有缺失引理的证明 |
| 保留实际端点符号、联合平均所有约束 | 有潜力、未完成 | 式（8.7）说明足够的目标，尚需非对角算术估计 |

### 9.2 原有代数思路中的两个可保留事实

**Fermat 通过率。** 对整数 $n>1$，定义单位群中满足
$a^{n-1}\equiv1\pmod n$ 的比例为 $W(n)$。素数上 $W(p)=1$。对不同素数 $q,r$，CRT 与循环群计数给

$$
W(qr)=
\frac{\gcd(q-1,r-1)^2}{(q-1)(r-1)}.
\tag{9.1}
$$

写 $q-1=gu,r-1=gv$，则 $W(qr)=1/(uv)$，而 $qr\le X$ 强迫
$g\le\sqrt{X/(uv)}$。去掉素数及互素限制后，

$$
\sum_{\substack{qr\le X\\q<r,\ q,r\in\mathbb P}}W(qr)
\le\sqrt X
\left(\sum_{u\ge1}u^{-3/2}\right)^2
=\zeta(3/2)^2\sqrt X.
\tag{9.2}
$$

素数平方可另付 $O(\sqrt X)$。因此在只含素数与半素数的陈氏候选集上，$W$ 的加权和确实接近真正素数个数，误差 $O(\sqrt X)$。困难转为：如何证明这个加权和具有正下界。局部整除统计没有自动给出这个均值。

**大素因子与 Euler 函数。** 若 $\ell$ 为素数、$\ell\mid n-1$、$\ell>\sqrt n$，则

$$
\ell\mid\varphi(n)\quad\Longleftrightarrow\quad n\ {\rm prime}.
\tag{9.3}
$$

正向证明：$\ell\nmid n$，所以 $\ell\mid\varphi(n)$ 必来自某个素因子 $r\mid n$ 的 $r-1$，故 $r>\sqrt n$。若 $n=rm$ 为合数，则 $1<m<\sqrt n<\ell$，但模 $\ell$ 有 $m\equiv n\equiv1$，矛盾。反向显然。

这也是素性判据，并没有证明目标移位序列中无穷多次出现其全部条件。新的数学表示只有带来新的平均、结构或转移定理，才会改变当前证明状态。

### 9.3 极端不平衡因子不能悄悄装进误差

设候选 $N=P^+(N)M$，$M\le X^\delta$。某些带平坦截断的卷积确实能把这一区域的合数负质量压到 $O(\delta X)$。但是 $M=1$ 时，$N$ 本身为素数，未知的 $\mathcal T$ 仍完整地留在这里。

因此，“极端不平衡合数可控”不能改写为“全部未知量已进入平衡双线性区”。若先排除这个区域，又没有单独保留 $M=1$ 的真实贡献，就会把目标本身删掉。

## 10. 近期定理可以提供什么

本节按公开的明确版本核查使用范围。外部论文的结果与本文自行推导分开；本文没有重新证明这些论文的全部内容。

### 10.1 普通二点相关性：重要突破，但权不能任意增加

OpenAI 的 2026 年 9 月 24 日修订稿，对每对固定、非比例的仿射式给出普通 Liouville 二点相关性的负对数幂节省。这里 $a_1,a_2\ge1$、$b_1,b_2\ge0$ 为整数，且 $a_1b_2\ne a_2b_1$。其量词是

$$
\exists c>0\ \forall(a_i,b_i)\ {\rm fixed}\ 
\exists C_{a_i,b_i}\ \forall X\ge3:
\quad
\left|\sum_{n\le X}\lambda(a_1n+b_1)\lambda(a_2n+b_2)\right|
\le C_{a_i,b_i}X/L^c.
\tag{10.1}
$$

同一稿还给出在明确一致非拟态条件下的普通 corrected Elliott 结论。[R7, R8]

本文的应用判断是：不能从式（10.1）删除“固定系数”，更不能加入任意 $X$-依赖的粗筛权或真实素数权。把目标用许多仿射式分解后，还必须支付隐常数和整个分解质量。普通全区间上的奇偶平衡，也不等于在陈氏候选或粗数末端上的奇偶平衡。

### 10.2 Lichtman：裸素数—Möbius 消去与典型支撑

Lichtman 的 2026 年 11 月 20 日预印本 v1 对固定 $0<\varepsilon<1/2$ 明文给出

$$
\sum_{n\le X}\mu(n)\mu(n+1)
\ll_\varepsilon X/L^{1-\varepsilon},
$$

$$
\sum_{p\le X}\mu(p+2)
\ll_\varepsilon\pi(X)/L^{1/2-\varepsilon}.
\tag{10.2}
$$

其特定加权接口允许第一端小素因子部分上的有界权，但保留指定的典型素因子支撑和参数条件。[R4]

对本文的粗末端，这个支撑条件是实质的：该版本所用的活跃素数低于
$\exp(2L^\beta)$、固定 $\beta<1/2$；而
$P^-(n)>e^{\sqrt L}$
的整数没有任何这样的素因子。相应活跃指标在目标支撑上为零。

若把活跃素数整体移到粗截断以上，需要重证因子唯一性、状态纤维、路径数量和每步节省。原文的定理不能直接覆盖这一改动。这是适用范围的判断，不是对该论文结果的否定。

### 10.3 Pascadi：真实的两平滑变量行列式接口

Pascadi 的 2026 年 11 月 25 日预印本 v1 提供 Kloosterman 分数和的估计；相应行列式推论处理

$$
\sum_{\substack{n_1,n_2\asymp N,\ m_1,m_2\in\mathbb Z\\
m_1n_2-m_2n_1=\Delta}}
f(m_1/N)g(m_2/N)\alpha_{n_1}\beta_{n_2},
\tag{10.3}
$$

其中 $n_i\asymp N$ 在此明确指 $N<n_i\le2N$，$f,g\in C_c^\infty((1,2))$ 为固定光滑紧支撑函数，$\alpha,\beta$ 为任意复系数。对
$0<|\Delta|\ll N^{4/3}$，其误差具有
$\|\alpha\|_2\|\beta\|_2N^{11/12+o(1)}$
的形式，另保留明确的零频主项。[R5]

本文判断：这是可用于实际 Type-I 组件的强工具。需要在精确卷积分解后确实剩下两个自由、光滑变量；不能将 $f,g$ 换成两个额外的任意 Möbius 或素数权，然后沿用同一结论。对于完整余项，反复展开 $\Lambda$ 会产生新的长系数，尚未证明它们都能落入式（10.3）的范围。

在较不平衡卷积中，满足原文 Siegel–Walfisz 与长度条件时，相关分布推论允许部分模数超过平方根；这能改善可计算组件。它没有消除仍带长除数的真实素数判别式，不能把“部分 Type I 已处理”写成“完整 Type II 已处理”。

### 10.4 Ford–Maynard：检查一个筛是否真的能产素数

Ford–Maynard 的 prime-producing sieve 框架要求：对比较序列差满足带除数权的 Type-I 估计，并在指定双线性范围内对**所有允许的系数对**满足 Type-II 估计；还要检查比较序列的素数质量、增长及素因子分布条件。[R6]

因此，式（1.1）中的一个特定 $\alpha_U$ 双线性和，不等于该框架的完整输入。§6 的 AP 平均估计也不能未经核对就当作全部条件已经满足。

该框架的实际价值是提供一套严格的范围检验：证明究竟允许哪一段因子长度、哪一类系数、哪些凸区域与权。如果需要的范围存在空隙，不能用“已经有双线性结构”来跨过它。

### 10.5 已有破除某些奇偶障碍的先例说明什么

Friedlander–Iwaniec 对 $a^2+b^4$ 型素数的工作，表明特殊序列额外的双线性结构可以超越单纯局部筛信息。[R11] Sawin–Shusterman 在满足条件的有限域上建立孪生素数结果，则使用了该环境中的几何与特征和结构。[R12]

这些先例说明奇偶性障碍并非“所有数学方法的不可能定理”。但它们没有给出将对应结构直接移入整数固定移位 $n,n+2$ 的通用转移。继续借鉴时，需要写出具体的新对象及它与式（1.2）的等式或不等式关系。

## 11. 大模型证明数学的过程创新及其实际用法

### 11.1 借鉴消去顺序，而非只借鉴最终定理名称

普通二点相关性的最终论文中，有两处可直接核查的结构：

- 在某些逐素数平均中，返回边因子必须一直保留到有符号积分完成；提前逐点取绝对值会丢失所需消去。
- 多个删除见证必须在同一个配置中同时成立，才能把它们组织为可依次使用的算术约束；分别存在不够。[R7，Lemma 6.3、§16.3]

对本文最直接的启发，是在 Type-II 或图算子展开中同时保留真实端点权、同余约束与符号，先确定哪些变量可以联合平均，再选择绝对值或 Cauchy 步骤。

这一启发已经转化为式（8.7）的明确目标，但没有自动证明其中的 $B_R$ 界。保留信息是产生消去的前提，仍须给出消去发生的数学理由。

### 11.2 证明搜索、反例搜索和命题语义核查应共同工作

AlphaProof Nexus 的公开论文描述了自然语言推理、形式化搜索与 Lean 反馈的组合；子工具可以返回证明、反证或失败，并另行核对原命题及允许修改的证明范围。[R9]

对当前研究，这支持以下可执行流程：

1. 每个候选引理先写成完整量词，包括常数对 $X$、模数、频率、因子层数的依赖。
2. 独立寻找有限反例、极端参数和可以饱和不等式的模型。
3. 对通过上述筛查的引理，分别证明局部常数、主项和总误差。
4. 最后检查它是否真的适用于原来的真实素数权，能否产生式（1.3）的正间隙。

本文实际使用了独立推导与交叉核对，并据此修正共享素因子的局部项、广义 $V$ 范围、区间量词及正负层重复计数。有限整数检查用于排除逐点错误，没有被用作渐近证明。

**本报告没有完成 Lean 形式化。** 独立语言推理的交叉审查有助于发现错误，其证据强度不等于机器内核证明。后续形式化应先从有限恒等式、$\alpha_U$ 分类、核的逐点不等式和量词接口开始。

### 11.3 RH / Dirichlet GRH：公开核验记录与本报告的使用层级

截至本报告日期，Lean FRO／Mathlib 的联合声明及 Sutherland 的固定版本核验页，已经公开 RH 相关声明比较、独立构建和多内核通过记录；后者也列出了 Dirichlet $L$ 函数的具体声明。[R10a, R10b]

本文核对了展开声明和公开日志。压缩版本的固定提交为 **72fead10**；公开记录使用 Lean 4.35.0。本文没有在本地重新构建整个工程，也没有独立重建其全部自然语言证明，因此不把第三方核验表述为本报告自行完成的验证。[R10c, R10d]

展开声明所涉及的是所有模数、所有 Dirichlet 特征的 Dirichlet $L$ 函数，包括非本原特征。不能把它扩大成一般自守 $L$ 函数的零点定理。本文 §6.4 正是按这个 Dirichlet 输入陈述，§3 的主要归约另有无条件证明。

从证明过程看，Alpöge 的作者说明回顾了先计算提升成本、再寻找不同 Hecke 特征之间共同整结构以争取额外平均的思路。作者同时说明，部分时间线由 Claude 从记录重建、描述可能修订；它应作为过程材料阅读，不代替最终定理。[R10e]

Rubinstein 对缩短版的导读把关键比较写得更明确。同一个算术对象的上、下界含有同一个巨大的主项，比较时可直接消去它。对本项目，相应的检验是先给同一批真实候选找两个独立的约束，说明共同项如何消去，以及剩余的带符号量如何排除零素数对。跨尺度矩阵、双半素数加回、两题共用替代权和平方根频率的试验及各自的限制已集中归入配套审计。 [Rubinstein 的导读，步骤 8–10](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf) · [路线审计](parity_route_audit.md#8-跨尺度矩阵与双半素数)

RH 型误差改善的是单个 $L$ 函数及相关线性素数和。固定移位的两素数条件还包含联合结构。式（6.13）的小误差可以作为输入，但只有证明展开总质量和联合相关可支付后，才会对孪生问题产生额外结论。

### 11.4 先固定反例并选择能暴露它的辅助参数

缩短版的解析归约先固定假想的离线零点，再用零密度估计选择一个二次扭曲，使辅助 $L$ 函数在指定区域内没有可抵消其贡献的零点。选定辅助参数以后将它固定，再用单侧界排除反例。这一顺序可用于指导本项目。先问零素数对假设是否强制出现某项可区别于已有局部统计的现象，再找独立方法限制该现象。 [Rubinstein 的导读，§1–4](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf)

固定正阻尼给出了可用的负面对照。其配对级数在 $s=1$ 的极点有正确的极限留数，但对每个固定参数，极点全部来自合数。共同加数也给出另一种校准。半素数和真重合共用小模数因子，邻域表示数不能排除孤立空缺。两项试验表明，证明所需的算术信息既要锁定配对，又要在同一尺度区别因子类型。 [解析奇性与新路线的验收顺序](parity_route_audit.md#解析奇性的反例检验)



## 12. 研究状态与路线取舍

### 12.1 保留的成果和悬而未决的条件

| 成果 | 目前的用途 |
| --- | --- |
| 式（1.1）的无条件归约 | 固定真实素数权下的主项、长因子范围和余项，给不同方法一个共同的比较标准。详见 [§3](#3-无条件核心归约及证明)。 |
| 正负因子层与粗数中心化 | 核对符号和总误差，分清可独立计算的线性项与仍需联合估计的部分。详见 [§4](#4-剩余系数的精确符号结构)、[§5](#5-已算出的正块为何没有产生净增益)、[§6](#6-粗数中心化无条件平均版本与-grh-强版本)。 |
| 真实素数上的指定因子计数 | 在固定差 $2$ 下，多个指定因子时可以分别计数两种精确的奇偶层。单个指定素因子的渐近式仍待证明。详见[审计 §20](parity_route_audit.md#20-固定差-2-上提取指定因子后的奇偶性)、[§27](parity_route_audit.md#27-单个指定素因子的异因子项)。 |
| 反模型和有限核验 | 检验单端分布、局部权、矩估计和重加权究竟能推出什么。详见 [§8](#8-奇偶性反模型与矩方法的严格限制) 和[审计总表](parity_route_audit.md#一览)。 |

孪生素数侧的一个充分目标仍是在无界尺度上独立给出 $\mathcal B_\tau+C_2X\gg X/L^A$。哥德巴赫侧要求对指定偶数 $N$ 保留反射 $N-p$。这两个目标都缺少能直接约束固定配对的算术结论。

### 12.2 已停止的推法

| 路线 | 判定依据 |
| --- | --- |
| 从单端分布、局部同余或更高筛水平推出双素数 | 已有对照能保留相应的数据并让目标质量为零。详见[审计 §7](parity_route_audit.md#7-两个反模型的构造与检验)、[§19](parity_route_audit.md#19-圆分域方案的下界检验与取舍)。 |
| 从方差、跨尺度谱或更高阶同余抽出孪生对 | 半素数可产生同阶正谱，联合倒数矩也可由因子标号与边密度得到。详见[审计 §21–25](parity_route_audit.md#21-因子矩阵的谱分离与乘法矩形)。 |
| 从移位 Möbius 总体消去推出按长因子分组的消去 | 保留真素数支撑及每个固定模数的带符号和不带符号总量，分组绝对和仍可达 $X$。详见[审计 §26](parity_route_audit.md#26-固定差-2-的带符号双线性估计)。 |
| 把已知多因子行列式估计直接降到单因子 | 对角和小分母可处理，大分母仍需在同一个余因子上做符号抵消。只是逐个指定因子总和为零的信息不足。详见[审计 §27](parity_route_audit.md#27-单个指定素因子的异因子项)。 |
| 利用其他和差的统计恢复指定配对 | 删点和重加权对照可抹去指定目标而保留测试精度内的其他统计。详见[审计 §15](parity_route_audit.md#15-反例传播的检验)、[§16](parity_route_audit.md#16-共同加数的陈氏重合与半素数扣减)。 |

暂停的是表中明确的推法。真实 Type-II 单侧界、长因子上的带符号抵消和固定目标的半素数扣减仍是待证命题。后续只有增加独立算术输入，才重开相应估计。

### 12.3 新路线的验收条件

1. 固定要排除的反例情形，例如一段陈氏候选全部是半素数，或指定偶数没有素数表示。
2. 写出这个情形会强制出现的现象，说明现有的纯半素数或删点对照能否同时模拟它。
3. 给出独立的估计入口，并核对它能否保留差 $2$ 或指定的和 $N$。平均化和扩大变量范围时，须明确目标条件的变化。
4. 先验证一个会改变主问题的中间结论。有限计算适合核验恒等式、常数和反例，渐近估计需另外证明。

费马大定理提供的是一个证明结构的参照。含假想反例的 Frey 曲线受到 Ribet 降级和半稳定模性两方面约束，矛盾落在同一个算术对象上。项目的检验标准是寻找类似的独立约束并说明它作用在哪里。黎曼猜想相关公开证明的启发和核验入口见 [§11](#11-大模型证明数学的过程创新及其实际用法) 与[审计 §17](parity_route_audit.md#17-阶段结论与黎曼猜想的启发)。 [Ribet 原文](https://math.berkeley.edu/~ribet/Articles/invent_100.pdf#page=3) · [Wiles 原文](https://annals.math.princeton.edu/1995/141-3/p01)

### 12.4 新检验：固定配对的傅里叶信息

尝试用圆法的指数和统一看待指定差与指定和。真素数支撑上的重加权可以同时抹掉差 $2$ 和任意指定偶数 $N$ 的表示，指数和在所有频率上的改变量仍为 $O(\sqrt X\log X)$，两个目标在常用小测度主弧上的贡献保留到任意固定对数精度。由此定位的额外条件是针对真实素数权的、保留固定目标相位的小弧积分控制。 [审计 §28 的构造和有限核验](parity_route_audit.md#28-固定配对的傅里叶检验)

把素数定理给出的零移位平方和加入后，保留原有素数支撑并抹掉自然数量级的匹配，会迫使平方和或线性总量改变。进一步的粗数对照则能同时保留线性总量、平方和、小模数分布与全频率上的任意固定对数精度，并让两个指定目标都为零。因而新参照可排除之前的真素数重加权，却无法单靠这些统计给出次弧的单侧界。 [审计 §29](parity_route_audit.md#29-加入零移位平方和后的检验)

---

## 13. 附录与参考文献

### 附录 A：Buchstab 收敛的统一估计

为避免把固定参数渐近用于增长参数，证明式（6.2）。令

$$
D_j=\operatorname*{ess\,sup}_{j<u<j+1}
|\omega_{\mathrm B}'(u)|.
$$

在 $(1,2)$，$D_1\le1$。对 $u>2$，延迟方程给

$$
\omega_{\mathrm B}'(u)
=-\frac1u\int_{u-1}^{u}\omega_{\mathrm B}'(v)\,dv.
$$

因此
$D_j\le j^{-1}\max(D_{j-1},D_j)$。
当 $j\ge2$，若 $D_j>D_{j-1}$，上式会强迫 $D_j=0$，矛盾；故
$D_j\le D_{j-1}/j\le1/j!$。
导数的尾积分绝对收敛，函数存在极限 $c_\infty$，并且

$$
|\omega_{\mathrm B}(u)-c_\infty|
\le\sum_{j\ge\lfloor u\rfloor}1/j!
\le2/\lfloor u\rfloor!.
$$

将 $\omega_{\mathrm B}$ 在 $u<1$ 延为零。其 Laplace 变换
$\Omega(\sigma)$ 满足

$$
-\sigma\Omega'(\sigma)
=e^{-\sigma}(1+\Omega(\sigma)),
$$

其中 $u=1$ 的跳跃提供右侧的常数项。因此

$$
\Omega(\sigma)=
\exp\!\left(\int_1^\infty\frac{e^{-\sigma t}}t\,dt\right)-1.
$$

内积分在 $\sigma\downarrow0$ 时为
$-\gamma-\log\sigma+O(\sigma)$。
结合已证的极限存在性，得
$c_\infty=\lim_{\sigma\downarrow0}\sigma\Omega(\sigma)=e^{-\gamma}$。
这证明式（6.2）。

由
$b_z'(v)=(b_z(v-T_z)-b_z(v))/v$
和 $1/(2T_z)\le b_z\le1/T_z$，还得到
$|b_z'(v)|\le1/(T_zv)$。
在 $v\in[\log(X/2),\log X]$ 上，
$\operatorname{Var}(1/b_z)\ll T_z/L$，
从而式（6.3）成立。

### 附录 B：核平均的统一因子层界

定义

$$
W_k(X)=
\sum_{\substack{N\in I_X\\\mu^2(N)=1,\ \omega(N)=k}}
\Lambda_{\mathbb P}(N-2)\prod_{p\mid N}\log p.
$$

存在绝对 $A_0,B_0>0$，同时对 $X\ge16$、所有 $k\ge2$，

$$
\boxed{
W_k(X)\le
A_0kB_0^{k-1}X
\frac{L^{k-1}}{((k-1)!)^2}.
}
\tag{B.1}
$$

**第一步：最大素因子分解。** 唯一写 $N=Mq$，$q=P^+(N)$。
若有实际贡献，$M$ 为奇数，$\omega(M)=k-1$。取 $Y=X/M$，则
$Y/2<q\le Y$，且
$\log Y\ge (L-\log2)/k\ge L/(2k)$。

对两线性形式 $q,Mq-2$，标准 Selberg 上界筛给出

$$
\#\{Y/2<q\le Y:q,Mq-2\in\mathbb P\}
\ll 3^{\omega(M)}Y/(\log Y)^2.
\tag{B.2}
$$

这个界对任意大的奇数 $M$ 一致。其一致性可从筛的局部根数直接看出：$p=2$ 或 $p\mid M$ 时只有一个禁根，其他奇素数有两个。采用支撑 $d\le Y^\eta$、固定充分小 $\eta>0$ 的短 Selberg 权，CRT 取整余项与 $M$ 的大小无关；每个坏素因子造成的局部乘积代价可由 3 控制。有限小 $Y\ge3$ 通过调整绝对常数处理。无需假设 $M\le Y^A$。

对式（B.2）乘上 $\Lambda_{\mathbb P}(Mq-2)\le L$ 和
$\log q\le\log Y$，得到

$$
W_k(X)\ll
k3^{k-1}X
\sum_{\substack{M\le X\\\mu^2(M)=1,\ \omega(M)=k-1}}
\frac{\prod_{p\mid M}\log p}{M}.
\tag{B.3}
$$

**第二步：两个阶乘。** Chebyshev 界及部分求和给

$$
A(t):=\sum_{p\le e^t}\frac{\log p}{p}\le C_0t.
$$

对有序的 $r$ 个素数，Stieltjes 分部积分和归纳给出

$$
\int_{\substack{t_i\ge0\\t_1+\cdots+t_r\le L}}
dA(t_1)\cdots dA(t_r)
\le\frac{(C_0L)^r}{r!}.
$$

平方自由整数中的不同素因子无序排列，还要再除以 $r!$。因此

$$
\sum_{\substack{M\le X\\\mu^2(M)=1,\ \omega(M)=r}}
\frac{\prod_{p\mid M}\log p}{M}
\le\frac{(C_0L)^r}{(r!)^2}.
\tag{B.4}
$$

结合式（B.3）即得式（B.1）。它同时控制所有增长因子层。

**第三步：半素数层必须单独处理。** 由式（7.4），统一于 $0<c\le1$，

$$
0\le-K_c(pq)
\ll\frac{c^3}{L}(\log p)(\log q).
$$

式（B.1）的 $k=2$ 情形给该层 $O(c^3X)$。
只用粗界 $|K_c|\ll(L/c)F_N(c/L)$ 会在这一层得到较弱的 $O(cX)$，不足以证明式（7.3）。

对于 $k\ge3$，可以使用粗界和
$F_N(c/L)\le(c/L)^k\prod_{p\mid N}\log p$。
于是全部高层负贡献至多

$$
\ll X\sum_{r\ge2}
\frac{(r+1)(B_0c)^r}{(r!)^2}
\ll c^2X.
$$

这完成式（7.3），也说明几何放大的常数不随 $m$ 增长。

### 附录 C：核头部的平均及两种参数制度

本附录给出 §7.3 所用结果的自包含证明骨架，使用的外部分析输入仍是 BV 和经典零点自由区估计。

**C.1 平方自由局部密度。** 令

$$
A_{\rm sf}=\prod_{p>2}\left(1-\frac1{p(p-1)}\right),
\qquad
g(p)=\frac{(p-1)^2}{p(p-1)-1}.
$$

将 $g$ 乘法延拓到平方自由数。对任意绝对值至多 1、支持于奇平方自由
$d\le D=X^\theta$、固定 $\theta<1/2$ 的系数 $a(d)$，统一于 $X/2\le t\le X$，有

$$
\begin{split}
&\sum_{X/2<N\le t}
\Lambda_{\mathbb P}(N-2)\mu^2(N)
\sum_{\substack{d\mid N\\d\le D}}a(d)\\
&\quad=
A_{\rm sf}(t-X/2)
\sum_{d\le D}\frac{a(d)g(d)}{\varphi(d)}
+O_{A,\theta}(X/L^A).
\end{split}
\tag{C.1}
$$

证明中展开
$\mu^2(N)=\sum_{\ell^2\mid N}\mu(\ell)$，
先截 $\ell\le L^B$。平方除数尾乘上除数重数后的代价至多

$$
\ll XL^2\frac{\log^2(2L^B)}{L^B}.
$$

保留部分的模数 $[d,\ell^2]\le X^\theta L^{2B}$。每个模数的聚合重数可由 $\tau_3$ 控制；Cauchy、任意高对数精度的 BV 和平凡界

$$
\sum_{q\le X^\theta L^{2B}}\tau_3(q)^2
\left|\psi(t;q,-2)-t/\varphi(q)\right|
\ll XL^{10}
$$

支付这个重数。主项中延拓 $\ell$ 至无穷仅损失可由 $B$ 吸收的对数幂，Euler 乘积为

$$
\sum_{\ell\ {\rm odd}}
\frac{\mu(\ell)}{\varphi([d,\ell^2])}
=\frac{A_{\rm sf}g(d)}{\varphi(d)}.
$$

前驱的真素数幂清除成本是固定幂次小量。这证明式（C.1），也说明系数随 $m,c,X$ 改变但保持有界时仍可使用。

**C.2 增长阶数的正卷积估计。** 设

$$
a_0(d)=\mathbf1_{d\ {\rm odd}}\frac{\mu(d)g(d)}{\varphi(d)},
\qquad c_p=\frac{g(p)}{\varphi(p)}
=\frac{p-1}{p(p-1)-1}.
$$

因 $c_p=1/p+O(p^{-3})$，相应 Dirichlet 级数可写成
$H_1(s)/\zeta(1+s)$，其中 $H_1$ 的系数在一条负实部直线上绝对可和。因此

$$
U_0(Y):=\sum_{d\le Y}a_0(d)
\ll e^{-b\sqrt{\log Y}},\qquad U_0(Y)\ll1.
\tag{C.2}
$$

对 $p\le D$ 任取 $0\le\epsilon_p\le\epsilon\le1$，对 $p>D$ 令 $\epsilon_p=0$，并令
$a_\epsilon(d)=a_0(d)\prod_{p\mid d}(1-\epsilon_p)$。
局部生成函数恒等式给出正卷积

$$
a_\epsilon=a_0*h,\qquad
h(p^\ell)=\epsilon_pc_p^\ell\ge0.
$$

所有 $p\le D$ 的完整 Euler 乘积满足

$$
H_D:=\sum h(r)\le e^{C\epsilon\log\log(3D)},
\quad
\sum h(r)\log r\ll H_D\epsilon\log D.
$$

在 $\sum_{r\le D}h(r)U_0(D/r)$ 中分 $r\le\sqrt D$ 与其补集，前者用式（C.2），后者用正测度的一阶矩，得到

$$
\left|\sum_{d\le D}a_\epsilon(d)\right|
\ll
e^{C\epsilon\log\log(3D)}
\{e^{-b'\sqrt{\log D}}+\epsilon\}.
\tag{C.3}
$$

对 §7.3 的 $Q_\pm$，可取
$\epsilon=(1-e^{-c\theta})^m$。
固定 $c>0$、$m\le B\log L$ 时，外权满足

$$
\|W_\pm\|_\infty+\operatorname{Var}W_\pm
\ll_{c,B}L(1-e^{-c})^{-m}.
$$

这是固定次对数幂，式（C.1）可支付。将式（C.3）代入平均公式，得到式（7.6）。增长阶数的头部因而衰减。

**C.3 固定阶数的明确主项。** 现在固定 $m$，取 $j=m+1$、$c=L^{-3}$。
令

$$
C_j(D)=\sum_{d\le D}a_0(d)A_j(d).
$$

有

$$
C_1(D)=-H_1(0)+O(e^{-b\sqrt{\log D}}),
$$

$$
C_j(D)=
-H_1(0)(\log D)^{j-1}
+O_j((\log D)^{j-2}+1)\quad(j\ge2).
\tag{C.4}
$$

为证明这一点，定义只支撑于奇素数幂的系数

$$
b_j(p^\ell)=c_p^\ell(\log p)^j.
$$

局部系数相消给
$a_0*b_j=-a_0A_j$。并且

$$
b_j(n)=\frac{\Lambda(n)(\log n)^{j-1}}n+e_j(n),
\qquad
\sum_n|e_j(n)|n^{1/4}<\infty.
$$

PNT 与部分求和给

$$
\sum_{n\le t}\frac{\Lambda(n)(\log n)^{j-1}}n
=\frac{(\log t)^j}{j}+\beta_j
+O_j((1+\log t)^j e^{-b\sqrt{\log t}}).
$$

式（C.2）保证 $a_0$ 的每个固定对数矩收敛，且
$\sum a_0=0$、$\sum a_0(d)\log d=-H_1(0)$。
展开多项式主项，第一非零矩给出式（C.4）；误差与
$|a_0(d)|\ll1/d$
卷积仅付 $O_j(1)$。

有限 Taylor 展开给

$$
Q_-(d)=1-\tfrac12s^jA_j(d)+O_j((s\log d)^{j+1}),
$$

$$
Q_+(d)=1-s^jA_j(d)+O_j((s\log d)^{j+1}).
$$

为核定主项常数，令 $u_N=(\log N)/L$，准确地有

$$
W_+(N)=Lc^{-j}u_N^{-m}\{1+O_m(c)\},
\qquad
W_-(N)=\{4+O(c)\}W_+(N),
$$

$$
u_N^{-m}=1+O_m(1/L).
$$

因此归一化外权的量级是 $Lc^{-j}$。因为
$\sum_{d\le D}|a_0(d)|\ll L$，
上述误差乘回后的总成本为
$O_m(XcL^2)=O_m(X/L)$。
基线 $\sum_{d\le D}a_0(d)$ 则由式（C.2）消去。

剩余主系数为 $-s^j C_j(D)$，且逐素数核算得到
$A_{\rm sf}H_1(0)=2C_2$。
乘区间长度 $X/2$，得到

$$
\mathcal H_{m,L^{-3}}(X;X^\theta)
=C_2\theta^mX+O_{m,\theta}(X/L).
$$

这里 $j,m$ 必须固定。增长 $m$ 时应使用 C.2 的方法，不沿用本 Taylor 余项。

### 附录 D：奇偶性反模型的证明

本附录证明式（8.2）—（8.4），不假设反模型具有真实移位素数支撑。

**D.1 基准权的局部密度。** 定义只支持奇平方自由数的非负乘法函数
$h(p)=1/(p-2)$。则

$$
\beta(n)=2C_2\mathbf1_{2\nmid n}\sum_{r\mid n}h(r),
\qquad
\sum_{r\le Y}h(r)\ll\log(2Y).
$$

对奇数 $d$，计数区间中奇数倍数给

$$
\sum_{\substack{n\in I_X\\d\mid n}}\beta(n)
=\frac{C_2X}{2}
\sum_{r\ge1}\frac{h(r)}{[r,d]}+O(L).
$$

将有限 $r$ 和延到无穷的误差同样为 $O(L)$，因为
$[r,d]\ge r$，可分倍增区间估计尾部。Euler 乘积给

$$
\sum_{r\ge1}\frac{h(r)}{[r,d]}
=\frac1{C_2\varphi(d)}.
\tag{D.1}
$$

所以基准局部主项恰为 $X/(2\varphi(d))$，所有 $d\le X^\theta$ 的总取整误差是 $O(X^\theta L)$。偶数 $d$ 上为零。

**D.2 粗 Möbius 消去。** 记 $z_*=X^{1/u}$、$u=(\log L)^2$。
有限卷积恒等式为

$$
\mu R_{z_*}=\mu*\mathbf1_{P^+(\,\cdot\,)\le z_*}.
\tag{D.2}
$$

对 $X^\delta\le Y\le X$ 和区间 $J\subseteq(Y/2,Y]$，按光滑因子
$b\le\sqrt Y$ 与 $b>\sqrt Y$ 分拆。前者用经典 Möbius 和估计，后者用 Rankin 方法：

$$
\sum_{\substack{b>\sqrt Y\\P^+(b)\le z_*}}\frac1b
\ll (\log z_*)e^{-\log Y/(2\log z_*)}.
$$

因此

$$
\sum_{n\in J}\mu(n)R_{z_*}(n)
\ll_\delta Ye^{-\delta u/8}.
\tag{D.3}
$$

常数中的松弛足以吸收固定对数幂。

**D.3 扰动的局部和。** 若 $d$ 含有 $p\le z_*$ 或不平方自由，
$\sum_{d\mid n}\beta(n)\mu(n)R_{z_*}(n)=0$。
其余 $d$ 为平方自由粗数。粗支撑上不同素因子个数至多 $u$，故

$$
\beta(n)=2C_2\{1+O(u/z_*)\}.
$$

写 $n=dk$，$Y=X/d\ge X^{1-\theta}$。
移去 $(k,d)=1$ 的成本至多

$$
\frac Xd\sum_{p\mid d}\frac1p
\ll\frac Xd\frac u{z_*}.
$$

使用式（D.3），再对 $d\le X^\theta$ 求和，扰动总误差不超过

$$
\ll_\theta XL
\{e^{-(1-\theta)u/8}+u/z_*\}
\ll_{\theta,A}X/L^A.
$$

与式（D.1）合并证明式（8.2）。在扰动支撑上，所有 $p\le y\le z_*$ 的估值向量恒为零，所以式（8.3）由 $d=1$ 的同一估计立即得到。

**D.4 裸奇偶平均。** 精确地

$$
\sum a_X(n)\mu(n)
=\sum\beta(n)\mu(n)
+\sum\beta(n)\mu^2(n)R_{z_*}(n).
$$

第一项有零点自由区级消去。一个直接验证方式是写
$\beta\mu=2C_2(\mu*\kappa)$，其中
$\kappa(2^j)=1$，
$\kappa(p^j)=-1/(p-2)$（$p>2,j\ge1$），并且
$\sum|\kappa(b)|b^{-1/2}<\infty$。
分 $b\le\sqrt X$ 与补集即可。

第二项非负；粗数上界
$\#\{n\le X:P^-(n)>z_*\}\ll X/\log z_*$
和粗支撑上 $\beta=O(1)$ 给出 $O(Xu/L)$。这证明式（8.4）。

### 参考文献与固定入口

下列链接用于追溯外部输入、定理范围和公开核验记录。本文自己的有限恒等式及核心归约在正文与附录中给出，整份报告可独立阅读。

- **[R1]** Terence Tao，*254A, Notes 3: The large sieve and the Bombieri–Vinogradov theorem*，2015。用于 BV、Vaughan 分解及相关标准估计。  
  [讲义原文](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)

- **[R2]** Terence Tao，*254A, Supplement 5: The linear sieve and Chen’s theorem*，2015，Theorem 2、式（11）。完整经典筛定理证明按该页更新所指：J. Friedlander 与 H. Iwaniec，*Opera de Cribro*，Theorem 11.12。本文使用定理，不依赖该网页中标明未修复的某段证明。  
  [定理陈述、筛函数与证明说明](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)

- **[R3]** Terence Tao，*254A, Notes 2: Complex-analytic multiplicative number theory*，2014。用于经典零点自由区、Möbius 和及 Dirichlet 显式公式的标准输入。  
  [讲义原文](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)

- **[R4]** Jared Duker Lichtman，*Improved bounds for the binary Chowla conjecture*，arXiv:2611.28392v1，2026-11-20。核查 Theorems 1.1–1.2、Proposition 7.1、Corollary 7.4 及图展开的支撑条件。  
  [固定版本 v1](https://arxiv.org/html/2611.28392v1)

- **[R5]** Alexandru Pascadi，*Sums of Kloosterman fractions and applications*，arXiv:2611.34917v1，2026-11-25。核查 Theorem 1.1、分布推论及两平滑变量行列式接口。  
  [固定版本 v1](https://arxiv.org/html/2611.34917v1)

- **[R6]** Kevin Ford、James Maynard，*On the theory of prime-producing sieves*，2024。用于 Type-I、Type-II 全系数输入及筛的范围限制。  
  [作者提供的论文](https://www.ford126.web.illinois.edu/wwwpapers/prime-producing-sieves.pdf)

- **[R7]** OpenAI，*Ordinary two-point correlations of multiplicative functions*，2026-09-24 修订稿。特别核查 Theorems 1.1–1.2、Lemma 6.3、§16.3；固定仿射系数的量词不可省略。  
  [2026-09-24 修订稿](https://mathcommunity.github.io/oai-math-revised/papers/Ordinary-two-point-correlations-of-multiplicative-functions-September-24-2026/final.pdf)

- **[R8]** OpenAI math 项目的 family007 形式化范围说明及最终定理入口。本文检查声明范围，未在本地重编译该工程。  
  [形式化范围说明](https://github.com/openai/math/blob/main/lean/docs/007.md)；[最终定理声明](https://github.com/openai/math/blob/main/lean/OAI/NumberTheory/TwoPointCorrelations/FinalMain.lean)

- **[R9]** *Advancing Mathematics Research with AI-Driven Formal Proof Search*，arXiv:2605.22763v2，2026-06-08。用于 AlphaProof Nexus 的证明／反证搜索流程与语义检查说明。  
  [固定版本 v2](https://arxiv.org/html/2605.22763v2)

- **[R10a]** Lean FRO 与 Mathlib Initiative，*Lean verification of the Riemann Hypothesis*，2026-11-21，联合声明。  
  [联合声明](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/)

- **[R10b]** Andrew Sutherland，*Verification files for the shorter Lean proof of RH and of GRH for Dirichlet L-functions*，固定提交 72fead10；页面更新至 2026-11-27。  
  [固定版本核验页](https://math.mit.edu/~drew/shortgrh/)

- **[R10c]** 上述版本的完整展开声明。用于核对模数、特征、临界带与极点例外。  
  [完整展开声明](https://math.mit.edu/~drew/shortgrh/explicit-statements.out)

- **[R10d]** 上述 compact 版本的公开多内核检查日志。它是第三方执行记录，不是本文本地重建的输出。  
  [详细检查日志](https://math.mit.edu/~drew/shortgrh/compact-lake-comparator-paranoid-remote.log)

- **[R10e]** Levent Alpöge，关于与 Claude 合作研究 RH 的作者说明。过程回顾含作者明确提示的时间线重建与修订限制。  
  [作者过程说明](https://alpo.ge/remark.pdf)

- **[R11]** John Friedlander、Henryk Iwaniec，*The polynomial $X^2+Y^4$ captures its primes*，1998。作为特殊序列额外双线性结构突破筛障碍的先例。  
  [论文入口](https://arxiv.org/abs/math/9811185)

- **[R12]** Will Sawin、Mark Shusterman，*On the Chowla and twin primes conjectures over $\mathbb F_q[T]$*，*Annals of Mathematics*，2022。有限域结果的适用条件不能省略，也不能直接转成整数定理。  
  [期刊原文入口](https://annals.math.princeton.edu/2022/196-2/p01)

- **[R13]** Andrew Wiles，*Modular elliptic curves and Fermat’s Last Theorem*，*Annals of Mathematics*，1995。用于讨论跨领域结构联系的历史先例。  
  [期刊原文入口](https://annals.math.princeton.edu/1995/141-3/p01)

---

**阅读提示：** 若只需要掌握当前数学状态，先读 §1、§3、§5 与 §13；若要复核为什么若干看似有效的方法没有给出证明，再读 §7—§10 及相应附录。本报告保留已得到的结论，也保留尚未支付的每个核心条件。

