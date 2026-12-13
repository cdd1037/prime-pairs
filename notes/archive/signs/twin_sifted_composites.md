# 筛后两组莫比乌斯和可以只在合数对上检验

[研究总纲](../../../RESEARCH.md) · [归档索引](../README.md) · [筛后样本](twin_factor_threshold.md) · [原换位不等式](parity_switch.md#2-为什么要用两次符号)　2026 年 12 月 13 日

**结论。** 保持两个整数的精确差值为 2。对两组样本，筛后的莫比乌斯和都可以换成两端各有两个大因子的相关和。按模数取绝对值再相加，替换误差仍有任意固定对数节省。进一步，若第 4 节的一个合数对加权和沿无界尺度不超过 $0.07V$，则孪生对数至少为 $(0.0035+o(1))V$。这个单向上界待证。本文沿用普通分布与线性筛，未用移位素数的新预印本，渐近推导待独立复核。

## 1. 两端的系数

记 $L=\log X,\ l=\log L,\ Y=\exp(L/l^2)$，$R(t)=\mathbf1_{P^-(t)>Y}$，$R(1)=1$，$f(t)=\mu(t)R(t)$。取 $X/2<p\le X-2,\ n=p+2$，允许 $p$ 为合数。$T$ 为孪生对数，$V=(X/2-2)\mathfrak S(2)/L^2$。定义两行及其指示函数 $A_i$。

| 行 | $u$ | $v$ | $A_i(u)=1$ 的条件 |
|---|---|---|---|
| $P$ | $p$ | $n$ | $u$ 素 |
| $G$ | $n$ | $p$ | $u=rsq$，三因子均素，$X^{0.1}<r\le X^{1/3}<s\le q$ |

取全部平方自由 $d\le X^{0.49}$，$R(d)=1$，包括 1。每行求和始终保留表中的方向和原窗口。记
$$
 M_i^Y(d)=\sum_{d\mid v} A_i(u) f(v),\qquad
 U_d=(X/d)^{0.249},\qquad Z_d=X^{0.246}/\sqrt d .
$$
令 $\Lambda$ 含素数幂。固定类型一端的替代系数为
$$
 B_{P,d}(u)=\frac{\mathbf1_{2\nmid u}}{\log u}
 \sum_{\substack{ab=u\\a,b>U_d}}\Lambda(b)
 \sum_{\substack{j\mid a\\j>U_d}}\mu(j),
 \qquad B_{G,d}(u)=A_G(u).
$$
另一端写成 $v=dt$，定义
$$
 K_d(t)=R(t)\sum_{\substack{bc\mid t\\b,c>Z_d}}\mu(b)\mu(c),\qquad
 H_i(d)=\mu(d)\sum_{v=dt} B_{i,d}(u) K_d(t).
$$
这里 $b,c$ 有序。$U_d\ge X^{0.12699}$，$Z_d\ge X^{0.001}$。$d=1$ 时两个截点分别为 $X^{0.249},X^{0.246}$。即使模数为 1，$H_i(d)$ 也只在两端都为合数时有贡献。

**替换公式。** 对任意固定 $A>0$，
$$
 \boxed{\displaystyle\sum_d |M_i^Y(d)-H_i(d)|\ll_A XL^{-A}\qquad(i=P,G).} \tag{1}
$$
它不要求预先知道任何孪生素数计数。以下给出两步消去。

## 2. 固定类型一端的短项

先将 $f(dt)$ 换成 $\mu(d)f(t)$。只有 $v$ 被某个大于 $Y$ 的素数平方整除时可能出错，这样的 $v$ 至多 $O(X/Y)$ 个。计入模数重数，用柯西及 $\sum_{v\le X}\tau(v)^2\ll XL^3$ 仍有任意对数节省，$\tau$ 为约数个数。

$G$ 行不动。$P$ 行先把 $A_P(u)$ 换成 $\mathbf1_{2\nmid u}\Lambda(u)/\log u$。高次素数幂合计损失 $X^{1/2+o(1)}$。由 [Vaughan 恒等式](../../core/unified_pairs.md#21-分解及小分母系数)，新系数与 $B_{P,d}$ 之差为
$$
 \frac{\mathbf1_{2\nmid u}}{\log u}\sum_{\substack{e\mid u\\e\le U_d^2}} c_e(u),
 \quad c_e(u)=\mathbf1_{e\le U_d}\mu(e)\log(u/e)
 -\sum_{\substack{ab=e\\a,b\le U_d}}\mu(a)\Lambda(b).
$$
$c_e(u)/\log u$ 的高度与总变差均为 $O(1)$。由于 $f(t)$ 支撑在奇数上，$e$ 只需取奇数。

固定 $d$，记 $N=X/d$。用狄利克雷卷积
$$
 f=\mu*\mathbf1_{P^+\le Y},\qquad t=sw,\quad P^+(s)\le Y .
$$
取 $\sigma=1/\log Y$。对任意固定 $\epsilon>0$，
$$
 \sum_{s>X^\epsilon,\ P^+(s)\le Y}1/s
 \le e^{-\epsilon l^2}\prod_{r\le Y}(1-r^{-1+\sigma})^{-1}
 \ll e^{-\epsilon l^2}L^{O(1)} , \tag{2}
$$
乘积取素数，约定 1 为光滑数。对 $s>X^{0.001}$，每个 $t$ 记这样的光滑约数个数为 $m(t)$。式（2）给 $\sum_{t\le N}m(t)\ll_C NL^{-C}$。带上 $e$ 的重数后用
$$
 \sum_t m(t)\tau(dt-2)
 \le \Big(\sum_t m(t)\Big)^{1/2}
     \Big(\sum_t\tau(t)\tau(dt-2)^2\Big)^{1/2}.
$$
这里 $t$ 在原窗口内。对 $d$ 再用柯西，将两个根号内的和都对 $d$ 累加后再开方。后一总和至多 $\sum_{v\le X,\ v>2}\tau(v)^2\tau(v-2)^2\ll XL^{O(1)}$，只用整数上的四次矩。

对 $s\le X^{0.001}$，$dsw\equiv2\bmod e$ 无解或给出既约类。因为 $N\ge X^{0.51}$，
$$
 e\le N^{0.498}\le (N/s)^{1/2}X^{-0.00052}.
$$
在 $N/s$ 尺度用[莫比乌斯版 Bombieri–Vinogradov 定理](https://arxiv.org/pdf/1607.01814#page=1)，对 $e$ 求绝对值和得 $\ll_C(N/s)L^{-C}$。按模数二分，例外模数直接计数，均值用莫比乌斯和估计。对区间端点可取间距 $(N/s)L^{-B}$ 的网格，间隙按进程计数，增大初始对数精度再偏和。乘回系数后用 $\sum_{d,s\le X}1/(ds)\ll L^2$ 收尾。于是两行都可换成 $\mu(d)\sum_{v=dt}B_{i,d}(u)f(t)$。

## 3. 待筛一端的短项

**先核对另一端可用的普通分布。** 令 $J_i$ 为 $u$ 的窗口，$C_P=0,\ C_G=\sum_{u\in J_G} A_G(u)$。对奇数 $q\le X^{0.495}$，有
$$
 \sum_{q}\tau_4(q)\sup_d
 \left|\sum_{q\mid v} B_{i,d}(u)-\frac{C_i}{\varphi(q)}\right|
 \ll_A XL^{-A}. \tag{3}
$$
$\tau_j$ 表示有序 $j$ 因子分解数。$G$ 行由[三素数乘积的普通分布](parity_switch.md#3-普通分布与带符号分布的分工)得到，水平换成 $0.495$ 后大导子项仍为 $O((X^{0.95}+X^{0.995})L^{O(1)})$。

$P$ 行对 $\Lambda(u)/\log u$ 用[素数的平均分布定理](https://kskedlaya.org/ant/chap-bombieri.html)。再对第 2 节的短项直接计数。$u$ 奇、$q\mid u+2$、$e\mid u$ 要求 $(e,2q)=1$，此时周期为 $2qe$。故短项在这个进程上的和为
$$
 \frac1{2q}\int_{J_P}\frac1{\log u}
 \sum_{\substack{e\le U_d^2\\(e,2q)=1}}\frac{c_e(u)}{e}\,du+O(X^{0.498}).
$$
内和为 $2q/\varphi(q)+O_A(L^{-A})$。确实，将 $c_e$ 两部分展开，记
$M_j=\sum_{a\le U_d,(a,2q)=1}\mu(a)(\log a)^j/a$，内和等于
$$
 M_0\left(\log u-\sum_{b\le U_d,(b,2q)=1}\Lambda(b)/b\right)-M_1 .
$$
[调和莫比乌斯和的卷积证明](../../core/unified_pairs.md#21-分解及小分母系数)在此给出 $M_0\ll_A L^{-A},\ M_1=-2q/\varphi(q)+O_A(L^{-A})$。这里只用该证明中的互素限制，截点 $U_d$ 不除以 $q$。对 $2q\le2X^{0.495}$ 仍只有 $O(L)$ 个素因子，用该稿的光滑尾界即可，估计对 $d$ 一致。短项主项与素数主项相消，取整损失总计 $O(X^{0.993}L^{O(1)})$。两行加上 $\tau_4$ 都可用柯西、未加权的任意对数精度与单模数平凡界 $O((X/q)L^{O(1)})$，因为 $\tau_4^2\le\tau_{16}$。$P$ 行的单模数界也可直接由上述积分公式得到。

**再拆 $f$。** 记 $f_0=f\mathbf1_{[1,Z_d]}$。由 $f*R=\mathbf1_{\{1\}}$，
$$
 K_d=(f-f_0)*(f-f_0)*R=f-2f_0+f_0*f_0*R.
$$
窗口上 $t>Z_d$，故只须估计 $f_0*f_0*R$。写 $t=bcw$，其中 $b,c\le Z_d$，$R(bc)=1$。因两行系数均限奇数，$w$ 自动为奇数。对 $R(w)$ 作奇素数的容斥，取 $h=\lfloor l^{3/2}\rfloor$ 阶。出现的模数为 $q=dbcs$，$s$ 是至多 $h+1$ 个不超过 $Y$ 的奇素数的乘积，故
$$
 q\le d Z_d^2 Y^{h+1}=X^{0.492+o(1)}\le X^{0.495}.
$$
每个 $q$ 的重数至多 $\tau_4(q)$，可用式（3）。

这里 $B_{P,d}$ 有正有负，需另核对截断损失。设 $m_v$ 为所有 $d,b,c,s$ 中 $dbcs\mid v$ 且 $\omega(s)=h+1$ 的项数。由容斥余项的逐点界，损失至多常数倍的 $\sum_v m_v\tau(u)^2$。有
$$
 m_v\le\tau_5(v),\qquad
 \sum_v m_v\ll XL^3\frac{(\sum_{r\le Y,\ r\ {\rm prime}}1/r)^{h+1}}{(h+1)!}
 \ll_A XL^{-A}.
$$
再用柯西及固定阶约数矩即可。$G$ 行同样适用。

$P$ 行的主项为零。$G$ 行用 $(s,dbc)=1$ 分离 $s$，再用
$1/\varphi(dbc)=(1+O(L/Y))/(dbc)$，因为 $dbc$ 的素因子全大于 $Y$。截断主项也可由同一阶乘尾补全。于是对各 $d$，除去绝对值合计 $\ll_A XL^{-A}$ 的误差，只剩
$$
 \frac{C_G}{d}\prod_{2<r\le Y,\ r\ {\rm prime}}(1-1/(r-1))
 \left(\sum_{b\le Z_d} f(b)/b\right)^2.
$$
括号内为 $O_A(L^{-A})$。用第 2 节的光滑卷积，$s\le\sqrt{Z_d}$ 时对 $\sum_{w\le Z_d/s}\mu(w)/w$ 用经典零点自由区估计，其余由式（2）控制。因 $Z_d\ge X^{0.001}$，界对 $d$ 一致。至此得到式（1）。

## 4. 只留下一个单向上界

令 $\theta=0.4899,\ D=X^\theta,\ z=X^{0.1},\ y=X^{1/3},\ w=X^{\theta/2}$。用[线性筛的标准上下权，式（3.1）](https://arxiv.org/pdf/2109.02851#page=9)，记 $\lambda^\pm(E,c;d)$ 的水平为 $E$，只筛 $Y<r\le c$ 的素数。权在 1 处为 1，非平方自由数处为零。在 $d=r_1\cdots r_j$、$c\ge r_1>\cdots>r_j>Y$ 时，上权要求每个奇数 $k\le j$、下权要求每个偶数 $k\le j$ 都满足
$r_1\cdots r_{k-1}r_k^3<E$，满足则取 $\mu(d)$，否则为零。这里下筛只用于 $c<\sqrt E$，上筛的首因子已受立方条件限制。

定义
$$
 \begin{aligned}
 a_P(d)&=\lambda^-(D,z;d)
 -\tfrac12\sum_{\substack{z<r\le y\\r\mid d,\ r\ {\rm prime}}}
 \lambda^+(D/r,z;d/r),\\
 a_G(d)&=-\tfrac12\lambda^+(D,w;d),\\
 \mathcal H&=\sum_d\big(a_P(d)H_P(d)+a_G(d)H_G(d)\big).
 \end{aligned}
$$
第二项非零时 $r$ 唯一，且与第一项的支撑不交，故 $|a_i(d)|\le1$。记
$$
 \mathcal U=\sum_{i,d}a_i(d)\sum_{d\mid v} A_i(u)R(v).
$$
对非负权 $(1-\mu(v))/2$，依次在[逐点换位式（4）](parity_switch.md#2-为什么要用两次符号)中对第一项用下筛、两项扣减用上筛。因为所有最终筛点均超过 $Y$，可先乘 $R(v)$，再用上述权。由式（1），
$$
 2T\ge \mathcal U-\sum_{i,d}a_i(d)M_i^Y(d)+o(V)
       =\mathcal U-\mathcal H+o(V). \tag{4}
$$

**普通主项。** 对 $R(v)$ 用第 3 节的相邻阶容斥。小素因子与 $d$ 唯一拆分，合并模数最终不超过 $X^{0.49}$。[前稿的单位权分布](twin_factor_threshold.md#1-放宽所需的误差精度)给出每个模数主项
$\sum_u A_i(u)\prod_{2<r\le Y,\ r\ {\rm prime}}(1-1/(r-1))/\varphi(d)$，误差绝对值合计 $o(V)$。使用[线性筛函数界及指定素数积分](twin_factor_order.md#2-用平方权处理最小的素因子)，小素数乘积与剩余筛积合并。此处普通权没有除以 2，故取 $a=0.1$ 得
$$
 \frac{\mathcal U}V\ge
 \frac{2\log(\theta/a-1)}{\theta}
 -\frac1\theta\log\frac{\theta-a}{a(3\theta-1)}
 -\frac{(\theta-4a)^3}{12a^3(\theta-a)}
 -\frac{0.49117}{\theta}+o(1)
 \ge 0.077+o(1).
$$
因此沿无界尺度有
$$
 \boxed{\mathcal H\le0.07V\quad\Longrightarrow\quad T\ge(0.0035+o(1))V.} \tag{5}
$$
若孪生素数只有有限多对，则每个充分大的窗口必有 $\mathcal H\ge(0.077+o(1))V$。常数 $0.07$ 只是给正余量留出间隔。

**现有界在哪里停下。** 沿用上述普通分布，无需假设符号消去就有 $\mathcal H=O(V)$。先由式（1）换回 $M_i^Y$，按位置合并筛权。上筛权的除数和非负，下筛权的除数和可能为负。写 $L_-,L_+$ 为同一筛点的下权与上权除数和，由 $L_-\le\mathbf1_{\rm 过筛}\le L_+$ 得 $|L_-|\le2L_+-L_-$。因此绝对值由同一组普通筛上下界控制，指定 $r$ 的费用是有限积分。相比之下，单是 $d=1$ 的 $P$ 行，直接对筛后样本计数就有 $\asymp Vl^2$ 个位置。这一节省来自组合筛权，尚未得到单行的莫比乌斯抵消，也不能确定式（5）的常数。

## 5. 哪些合数对能贡献正值

可以针对符号另选截点。固定 $U=X^{1/8}$ 代替所有 $U_d$，$G$ 行固定 $Z=X^{0.004}$ 代替 $Z_d$，$P$ 行则取 $Z=Y$。记改动后的和为 $\mathcal H_*$。式（1）仍成立，因而 $\mathcal H_*-\mathcal H\ll_A XL^{-A}$，式（4）、（5）同样适用。理由有三点。

1. $U\le U_d$，第 2 节的模数仍在范围内，第 3 节的调和和截点仍是固定正次幂。
2. $G$ 行合并模数现在至多 $X^{0.498+o(1)}$。只对这一行把式（3）的水平改为 $X^{0.499}$，大导子末项变为 $X^{0.999}$ 乘固定对数幂，仍可用。
3. $P$ 行式（3）的主项为零，根本不需要 $\sum_{b\le Z} f(b)/b$ 小。在 $Z=Y$ 时 $f_0$ 只有 1 处非零，故在 $t>Y$ 上 $K_d(t)=R(t)(1+\mu(t))\ge0$。此版本保留了 $t$ 为合数的限制，但不再保证它的两个因子都超过固定正次幂。

由于上、下筛权都在各自支撑上等于 $\mu$，标记一枚素数又翻一次号，故
$$
 a_P(d)\mu(d)\ge0,\qquad a_G(d)\mu(d)\le0.
$$
因此可对每个位置作如下判断。

* **$P$ 行。** 写 $m=\prod_{r\mid p,\ r\le U}r^{v_r(p)}$，即首端 $p$ 的全部小素因子之积，计重。若 $m=1$，则奇数 $p$ 的 $B_{P,d}(p)=\Lambda(p)/\log p-1\le0$。若 $1<m\le U$，则 $B_{P,d}(p)=0$。确实，Vaughan 短项第一部分为 $\sum_{a\mid m}\mu(a)\log(p/a)=\Lambda(m)$，第二部分为 $\sum_{ab\mid m}\mu(a)\Lambda(b)=\Lambda(m)$，且此时 $\Lambda(p)=0$。偶数 $p$ 的系数恒为零。故正贡献要求 $m>U$，至少有两枚计重的小素因子。
* **$G$ 行。** 若 $p$ 有不超过 $Y$ 的素因子，则 $K_d(p/d)=0$。若最小素因子超过 $X^{0.004}$，则 $p/d>Z$ 且也通过该筛点，卷积公式同样给出 $K_d(p/d)=1+\mu(p/d)\ge0$。故正贡献要求 $Y<P^-(p)\le X^{0.004}$。

## 6. 只保留可能为正的部分会损失多少

把 $\mathcal H_*$ 的两行分别限于上述必要条件，保留项内原符号，所得和记作 $\mathcal H_{\rm cut}$。可以证明
$$
 \mathcal H_{\rm cut}-\mathcal H_*\gg V l^2,\qquad
 \mathcal H_{\rm cut}\gg V l^2. \tag{6}
$$
故即使精确算出这个上界，也无法拿它代替式（5）中的和。

只看被删掉的 $P$ 行。取 $p$ 为最小素因子超过 $U$ 的合数，排除素数幂，且 $n=p+2$ 平方自由、$Y<P^-(n)\le z$。此时 $B_{P,d}(p)=-1$。令 $r=P^-(n)$。下权在 $d=1,r$ 处分别为 $1,-1$，两个位置均无标记扣减。由于 $\mu(n/r)=-\mu(n)$，这两个模数合给
$$
 -(1+\mu(n))-(1+\mu(n/r))=-2.
$$
同一对的其他模数贡献也非正。

**这类位置有多少。** 记 $W=(X/2-2)\prod_{r\le Y}(1-1/r)$，乘积取素数。先只要求 $R(n)=1$。对奇平方自由 $e\le X^{0.49}$，满足 $e\mid p$ 的位置数主项为 $Wg_Y(e)$，其中
$$
 g_Y(r)=\begin{cases}1/(r-1),&2<r\le Y,\\1/r,&r>Y.\end{cases}
$$
这是因为 $n\equiv2\bmod e$。在此进程中只须排除不整除 $e$ 的小素数。用第 3 节相邻阶容斥，取整误差合计 $X^{0.49+o(1)}$，阶乘尾乘 $\sum_e1/e$ 仍有任意对数节省。$p$ 自动为奇数。

用水平 $X^{0.49}$ 下筛 $p$ 到 $U=X^{1/8}$，筛参数 $3.92$。由梅滕斯乘积，
$$
 W\prod_{2<r\le U}(1-g_Y(r))
 \sim \frac{e^{-2\gamma}(X/2-2)\mathfrak S(2)}{\log Y\log U}.
$$
由 $sf_{\rm lin}(s)\ge2e^\gamma\log(s-1)$，总数至少为
$$
 \left(\frac{2}{0.49}\log(3.92-1)+o(1)\right)e^{-\gamma}Vl^2 .
$$
括号内常数大于 4。由第 4 节普通分布，减去 $p$ 素的损失为 $(1+o(1))e^{-\gamma}Vl^2$。素数幂及 $R(n)=1$ 下的非平方自由数共 $O(\sqrt X\log X+X/Y)$ 个。

最后，若 $P^-(n)>z$，则 $p,n$ 都避开不超过 $z$ 的素数。这类位置只有 $O(V)$ 个。具体地，对 $p(p+2)$ 用[平方上权](twin_factor_order.md#2-用平方权处理最小的素因子)，将独立模型改为各奇素数 $r\le z$ 以概率 $2/r$ 入选，将集合截断条件改为乘积不超过 $X^{0.4}$。入选乘积对数的期望为 $2\log z+O(1)$，由马尔可夫不等式，保留概率至少 $1/2+o(1)$。故平方权期望 $\ll\prod_{2<r\le z}(1-2/r)\ll L^{-2}$。展开平方前，单个除数系数的绝对值至多 1，因为[系数概率公式](twin_factor_threshold.md#1-放宽所需的误差精度)的分子是强制加入该除数的全部素因子后仍满足截断的概率。展开平方后，任意两个除数的最小公倍数 $k$ 给出 $2^{\omega(k)}$ 个剩余类。取整损失合计 $O(X^{0.8+o(1)})$，得到所需上界。

因此所取位置数 $\gg Vl^2$。配合 $\mathcal H_*=O(V)$ 得式（6）。**停止单独估计正贡献。** [后续稿第 3 节](../../core/composite_weight_floor.md#3-回到差-2-的正负贡献)用平方上权合并两类贡献，将剩余项的绝对值总和控制到 $O(V)$。

**有限复算。** 取整数至 20000。对 $U=4,11,35$ 检查 $u>U$ 的 59950 个 Vaughan 恒等式，对 $(Y,Z)=(2,4),(3,9),(5,15)$ 检查 $t>Z$ 且 $R(t)=1$ 的 21992 个卷积恒等式。另对 $3$ 至 $23$ 的八枚奇素数全部子集和五个水平 $24,121,2000,25000,10^6$ 检查 1280 个上下筛不等式。用 $U=11,35,85$ 检查 38482 个 $m\le U$ 的情形，用 $Z=4,9,15$ 检查 15073 个最小素因子超过 $Z$ 的卷积值。这里截点独立选取，只检查代数，未检验渐近误差或式（5）的前提。
