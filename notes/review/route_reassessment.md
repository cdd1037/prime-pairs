# 对先前研究取舍的复核

> [项目首页](../../README.md) · [研究总纲](../../RESEARCH.md)　阶段复核。文中建议重开的两项已有[半素数上界](../sieve/switch_band.md)和[相位检验](../phases/hughes_window.md)跟进。

2026 年 12 月 12 日。对照[本地研究报告](../core/twin_prime_research.md)、[路线审计](../core/parity_route_audit.md)和 [Goldbach Research 仓库快照](https://github.com/CGandGameEngineLearner/goldbach-proofs/tree/95fbfe4c875259ec2e395959d862477245676d05)。以下节号指本地路线审计。网站状态按公开题面、任务状态及关键 Lean 定理核对。本次未重编译依赖，也未逐行复审本地两份长文的所有证明。

**结论。** 保留真实素数权和指定配对、寻找有符号单侧下界、用反模型审查输入，这三个选择都有依据。没有发现需要撤销原有代数反例的结果。值得重开的工作是半素数分带上界和阻尼分层。它们能产出可核验的中间结论，离两项猜想仍有明确差距。

## 1. 哪些停法仍然合理

| 原路线 | 本次判定 | 判定依据及重开条件 |
|---|---|---|
| §1–3、7 的单端分布、正层累加、素性核头部和方差 | 保留归约，继续停用旧推法 | 复核了主报告式（3.6）到（3.14）的分解结构。$UV=X^{2\tau}$ 在平均分布范围内，合并 $r=ac$ 后仍要保住 $\Lambda_{\mathbb P}(rp+2)$。网站 [Vaughan 短项界](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/VaughanActualShortTermBudget.lean#L445)处理的是模数和中的中心化核，没有替我们证明式（1.3）。 |
| §4、16 的陈氏候选减半素数 | 重开一个具体因子带 | [全范围陈氏计数](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/ChenAllRangeGrh.lean#L708)带有零点条件及有限计数表前提，允许 $p+2$ 为两素数乘积。[切换后的分布估计](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/SwitchThroughSquareRoot.lean#L4)可用于第 2 节的具体计算。共同加数的其他因子区间仍需另估。 |
| §5、20、26–27 的移位 Möbius、指定因子和共同余因子 | 保留多因子成果，单因子问题仍开放 | 网站的[因子个数渐近式](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/Goldbach/KcOmegaShift2SatheLimit.lean#L1945-L1955)要求 $j(X)\to\infty$ 且 $j=o(\log\log X)$。不能取 $j=1,2$，也没有固定因子位置。网站[小素因子带问题](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-weak-chen-105-small-prime-band-correlation)指定 $X^{1/42}\le r\le X^{1/24}$，与 §27 的次幂尺度不同。 |
| §6、9–13 的代数判据、替代权、额外平方根、格与仿射构造 | 继续停用已排除的推法 | 点上判据须另给固定差或固定和的联合平均。额外根等分布本身仍不能恢复四格缺项。有限域结果和有界间隔结果没有指定整数差 2。未见填补这些具体条件的证明。 |
| §8、11、17 的双半素数与四格 | 保留恒等式，暂不将单调性当作突破 | [DeepSieveSignedMargin](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/DeepSieveSignedMargin.lean#L39)给出 $P_1+P_2-Q=T-B$ 及其单调性。提高筛点让双半素数 $B$ 减少，$T=0$ 时也能单调趋近零。[严格正余量](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-deep-sieve-uniform-positive-margin)仍缺。哥德巴赫侧已有[双半素数分区平均](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/Goldbach/FareySemiprimeFactorRectangle.lean#L21842)，其平均误差允许指定偶数例外。 |
| §14 的联合尺度阻尼 | 重开系数分离，停用仅凭峰值或均方推素性 | 网站使用 $\mu(m)t^{\Omega(m)}$，本地使用带补偿的除数和。可借鉴其分层估计，需重新证明换权后的适用性。见第 3 节。 |
| §15、28–29 的配对传播、主弧和傅里叶控制 | 继续停用由其他系数恢复指定系数的做法 | [差二反模型](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/RedAGapTwoPairShadow.lean#L2268)对同一个非负素数权消去差二，保留其他差及多类相位测试。[反射阻尼反模型](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/Goldbach/RedTeamALiouvilleFamilyShadow.lean#L1711)对给定目标选半数子集并重标度。这两条与我们的构造相互印证，量词各有不同。 |
| §18–19 的圆分域逐因子分裂 | 保持辅助用途 | 网站[分裂偏差题](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-red-team-split-switch-bias)在固定三次多项式下标记半素数的较小因子。我们要求增长模数下所有因子同时分裂。即使前者成立，后者的候选下界及 $N\equiv1\bmod\ell$ 障碍依然存在。 |
| §21–25 的矩阵、谱、整除和倒数矩 | 继续暂停原估计 | [共同支撑容量](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/QuadraticFieldsTwoFactorBinomialCapacity.lean#L3)迫使因子集合够大，未证明这种规模不可能。[实际半素数背景下界](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/VaughanProductBackgroundObstruction.lean#L252)也警示取绝对值的代价。两者都没有排除带符号的方法。 |

**对上次比较的一处修正。** 本地式（1.3）的对数级余量比网站 TP-0038 的固定比例余量要求低，这句话只在两条具体路线之间成立。网站另有 [TP-0005 的窄窗判据](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/research/twin-primes.md)，容许更稀疏的素数对。其[高次幂污染界](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/WindowContaminationSquareRoot.lean#L9378)还把未归一化的污染降到了 $O(\sqrt X)$。若直接控制完整 Mangoldt 相关，沿无界窗口超过任意固定倍数的 $\sqrt X$ 即足够。我们短段的任意固定对数精度不足以自动处理这个尺度。

## 2. 重新计算陈氏切换带的常数

取 $X/2<rq\le X$，其中 $r,q$ 为素数、$X^{0.47}\le r\le X^{0.49}$，记这批数对为 $\mathcal B$。我们要求其中 $rq-2$ 也为素数的数对数量的上界。这里先生成乘积再筛 $rq-2$，与本地 §4 固定 $r$ 后筛另一变量的次序不同。

由素数定理和偏和，令 $L=\log X$，有

$$
|\mathcal B|\sim\frac{X}{2L}H,\qquad
H=\int_{0.47}^{0.49}\frac{du}{u(1-u)}
=\log\frac{0.49\cdot0.53}{0.47\cdot0.51}=0.0801389772\ldots .
$$

对奇平方自由模数取 $D=X^\theta$，$z=\sqrt D$。当 $\theta=1/2$ 时可用网站的 SwitchThroughSquareRoot。筛权涉及的 $d$ 只含小于 $z$ 的素因子，因此 $(rq,d)=1$，题面的真实互素主项就是 $|\mathcal B|/\varphi(d)$。二维乘积在这一步只筛一个线性条件，局部排除率为 $1/(\ell-1)$。由 [一维线性上筛](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/) 的 $F(2)=e^\gamma$ 和 Mertens 乘积，

$$
\#\{(r,q)\in\mathcal B:rq-2\ {\rm prime}\}
\le |\mathcal B|\,(e^\gamma+o(1))
\prod_{2<\ell< z,\ \ell\ {\rm prime}}\left(1-\frac1{\ell-1}\right)
=\left(\frac{2H}{\theta}+o(1)\right)\frac{C_2X}{L^2}.
$$

表中单位为网站的 $M(X)/2=C_2X/L^2$。

| 可用的完整分布水平 | 该上筛给出的系数 | 与[目标 0.284](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-blue-balanced-switch-upper)的关系 |
|---|---:|---|
| $0.50$ | 0.320556 | 现有输入不够 |
| $0.564359\ldots$ | 0.284000 | 按此方法需要达到的水平 $2H/0.284$ |
| $0.57$ | 0.281189 | 如果取得足够的分布输入，常数可达标 |

网站[额外模数题](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-switch-extra-middle-divisor-remainder)只取带 $X^{1/5}$ 至 $X^{1/4}$ 中间因子的部分模数。第三行需要对实际筛权证明足够覆盖，不能直接代入该子族的指数。这里给出的门槛限于这次具体计算。即使达到 0.284，其他因子带和同支撑的候选下界仍需另算。

## 3. 小阻尼均方为何可以很大

网站的[峰值定理](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/RedBFiniteTwinsDampedCurvature.lean#L464-L488)题面有“孪生素数有限”的前提。源码用 intro _ 略去它，随后直接调用移位素数的 Sathe 型因子计数。这与上次检查的矛盾前提情形不同。这里得到的峰值本来就无须有限孪生假设。

以下是本次推导。采用同一份源码的 [uniform_band](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/RedBFiniteTwinsDampedCurvature.lean#L153) 和 [coeff_window](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/95fbfe4c875259ec2e395959d862477245676d05/lean/Conjectures/TwinPrimes/RedBFiniteTwinsDampedCurvature.lean#L377-L419) 所给系数界为输入。设

$$
\ell=\log\log X,\quad L_0=\log\log(X+16),\quad D_X=\frac{X}{(\log X)^2\ell},
\quad P_X(u)=\sum_{p\le X}\mu(p+2)(u/L_0)^{\Omega(p+2)}.
$$

记 $a_j$ 为 $p\le X$ 中 $p+2$ 平方自由且恰有 $j$ 个素因子的素数 $p$ 的个数。写

$$
P_X(u)/D_X=\sum_j b_j u^j,\qquad
b_j=\frac{(-1)^j a_j}{D_X L_0^j}.
$$

上述源码给出固定 $K\ge2$ 和常数 $c_0,C>0$，使充分大的 $X$ 上 $|b_K|\ge c_0$，且所有 $j>K$ 都有 $|b_j|\le C$。源码分母中的 $\ell^j$ 改为 $L_0^j$ 后，上界只会变小，固定 $K$ 的下界只损失趋于 1 的因子。这里不能指定 $K=2$。

**推论。** 接受上述系数界后，对于任何次数小于 $K$ 的实多项式 $R_X$，都有

$$
\int_0^1 |P_X(u)-R_X(u)|^2\,du\gg D_X^2 .
$$

**证明。** 在 $L^2[0,1]$ 中将 $v^K$ 减去其在次数小于 $K$ 的多项式空间上的正交投影，得到 $h(v)$。于是 $h$ 消去所有低次项，且 $m=\int_0^1 h(v)v^K\,dv=\|h\|_2^2>0$。取充分小的固定 $0<\delta<1/2$ 使 $C\|h\|_1\delta/(1-\delta)\le c_0m/2$。将多项式代入，得到

$$
\left|\int_0^1 h(v)\frac{P_X(\delta v)-R_X(\delta v)}{D_X}\,dv\right|
\ge c_0m\delta^K-C\|h\|_1\frac{\delta^{K+1}}{1-\delta}
\ge c_0m\delta^K/2.
$$

用 Cauchy–Schwarz 再作 $u=\delta v$ 换元即得，隐常数与 $X,R_X$ 无关。

取 $R_X=0$，所得尺度比平台[小阻尼均方任务](https://www.goldbach.tech/problems/twin-primes/?lemma=L-twin-primes-red-b-mean-square-damping)要求的更强，且不需要有限孪生假设。取 $R_X(u)=-a_1u/L_0$，即把所有真孪生项精确扣除，结论依然成立。这说明高因子层自身已经足以造成显著均方。推导未经 Lean 核验或平台验收。

真正有区分力的是一次项 $P_X'(0)=-a_1/L_0$，直接求其符号和非零性与原计数同难。若继续本地 §14，应先写出一个能排除 $a_1=0$ 的独立带符号估计，并在扣去一次项的多项式上检验它。仅仅提高总均方下界不会完成这一步。
