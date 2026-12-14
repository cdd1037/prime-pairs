# 研究归档

[项目首页](../../README.md) · [研究总纲](../../RESEARCH.md) · [全部稿件](../README.md) · [校验脚本与数据](../../checks/README.md)

归档稿件保留当时的假设与判断。反例只针对文中指定的模型，各稿的窗口和单位也有区别。若要重开一条路线，先指出新增的估计能排除哪一种旧情况。

**判定范围。** [逐条复核](route_limits.md)修正了早期审计中过宽的说法。推法有误时，具体推理被恒等式或反例否定。输入不足时，这组信息仍允许零配对。估计未得时，所需界保持开放。允许合数的模型无法直接否定要求真实素数支撑的论证。

| 遇到的障碍 | 从哪里查 |
|---|---|
| 近期差 2 推导停在哪里 | [单向改权对照](../current/twin_transfer_stop.md#4-原有输入的边界) · [清空代价](../current/gap_relocation.md#4-加入全体素数的完整性检验) · [删点后的位置重建](../current/window_rigidity.md) |
| 乘法函数高阶矩为何收口 | [局部消去的局限和两项保留结果](../../RESEARCH.md#乘法函数高阶矩已收口) |
| 方向 A 的固定目标能否改成增长目标 | [树容量与量词限制](../papers/shifted-closure/status.md) |
| 想用符号、半群或更长的乘积等式区分素数 | [乘法结构与传播](multiplication.md) |
| 查跨窗口偏差、合数扣减或二次型的具体常数 | [数值门槛与适用条件](thresholds.md) |
| 继续调筛点、改筛权或压低尾部常数 | [筛法与窗口路线](#筛法与窗口路线) |
| 条件越来越严格，合数仍可全部满足 | [欧拉函数与合数误收](#欧拉函数与合数误收) |
| 能控制附近目标，却无法回到原目标 | [例外集合、系数与结式](#能否从附近目标或替代条件回到指定目标) |
| 估计代回后，真配对数被消去 | [合数与符号估计](#合数与符号估计还差多少) |
| 平均数或局部频率不能决定指定配对 | [相关与反演](#从汇总量恢复配对) |
| 查早期证明、外部材料或专题模型 | [专题与早期记录](#专题与早期记录) |

## 乘法关系与位置标记

[乘法路线的七篇稿件](multiplication.md)保留原路径。暂停仅凭乘法关系、不可约性或最短表示长度推出孪生下界。[同一窗口的对照](../core/window_products.md)中，交换一枚素数与一个合数仍能保留全部乘积等式。若引入新的加法输入，先检查[同组内的反例和总误差](../current/position_tests.md)。单个 6 步标记的逐点判据也已有反例。

## 筛法与窗口路线

以下暂停的是表中列出的推法。原文仍可用于检查候选误收、建立恒等式或构造反例。

| 暂停的推法 | 现有检验 | 什么信息能改变判断 |
|---|---|---|
| 增加单端整除主项或提高同类分布精度 | [联合反例及其适用范围](route_limits.md#一个联合结论能覆盖哪些要求)允许首端为合数 | 保留真实素数支撑，并证明旧替代权无法满足的双端估计 |
| 移动筛点、细分因子层、在同一权类内调系数 | [连续模型](../sieve/model_summary.md)只解决辨识问题，[非负权](../core/composite_weight_floor.md)有明确的常数限制 | 同一窗口中可独立估计的新增交叉项，且扣完合数后仍有正余量 |
| 仅凭跨行偏差重复或两端加深试除 | [奇偶数组](../core/signed_window_correlation.md#5-短整除估计还允许多大的相关)保留短整除信息，[试除稿式（6）](../core/rough_window_transfer.md#5-对相隔窗口的影响)包含未知目标缺额 | 不补回 $a=1$，直接约束大系数上的联合偏差 |
| 只改截点，或由换位前后差异小推断总能量小 | [局部反例](../core/local_parity.md)和[因子交换](../core/factor_swap.md)先后检验了局部数组和稀疏标记 | 利用 $p$ 的真实素性控制换位后保持不变的部分，且不依赖配对数下界 |
| 以二次型五类候选的合计下界代替素数类 | [五类合计](../core/split_norms.md)尚未隔离第一类，[逐点奇偶](../core/quadratic_pair_parity.md)另有限制 | 对其余四类给出同窗联合界，或独立估计逐点候选数 |

## 欧拉函数与合数误收

[单次命中](totient/totient_hits.md)计算了 $\gcd(q-1,\varphi(q))$ 恰有一个超过 $c\log X$ 的素因子时的合数贡献。[多次命中](totient/totient_multiple.md)将计算推广到任意固定 $k\ge2$。即使一端已是素数，在精确差 2 和每个充分大的偶数和上，另一端为合数的命中数仍随尺度趋于无穷。

**重开条件。** 独立给出超过合数主项的总数下界。只增加固定次数达不到这一点。若让次数随尺度增长，须重新证明误差的一致性。

## 能否从附近目标或替代条件回到指定目标

| 推导 | 得到什么 | 重开条件 |
|---|---|---|
| [例外集合的能量](targets/exception_energy.md) | 在预印本假设下能控制许多非零平移。删点子集仍能同时清空指定和与差 2。 | 输入能区分全体素数与删点子集，并限制未平移的位置。 |
| [改变系数](targets/exceptional_coefficients.md) · [算术张量几何](targets/exceptional_coefficients.md#7-算术张量几何能否控制共用系数) | 目标行清零时 $J\ge W+7/4-o(1)$。对角编码加强了必要下界，仍容许整行缺失。 | 独立证明足够小的上界，例如 $J\le W+1$。 |
| [结式](targets/pair_resultant.md) · [跨行行列式](targets/cross_determinant.md) | 整除增量与删去的公因子在主项上相抵。 | 新构造能区分目标并留下净增量，或证明结式稿式（4）所需的完整同余计数下界。 |
| [幂剩余](targets/power_residues.md) · [模 421 的受限表示](targets/restricted_pairs.md) | 有界间距可与几乎所有偶数的表示共用一个素数。强制差 2 并过滤三端会排除 8 个模 2526 的偶数类。 | 对指定差或和独立估计双端偏差，避免三端共同过滤。 |

## 合数与符号估计还差多少

| 推导 | 缺口与重开条件 |
|---|---|
| [两个筛点](signs/band_margin.md) · [数值试算](signs/band_margin.md#4-两个筛点的数值试算) | 细分最小素因子区间仍可达到原下界。需要能排除这类分配的交叉项估计。 |
| [陈氏换位](signs/parity_switch.md) | 两次带符号的分布估计均待证。指定和另需均值条件。消去配对数后的简化下界无法单独覆盖全部大偶数。 |
| [差 2 的单侧符号和](signs/twin_signed_sum.md) · [合数下界](signs/twin_composite_bound.md) | 需要 $C_C\ge-0.020V$，现有 $C_C\ge1.5T-3.522V+o(V)$。只保留单端整除统计的模型允许零配对。 |
| [模数的因子个数](signs/twin_factor_order.md) · [误差门槛](signs/twin_factor_threshold.md) | 两组误差和在同一无界尺度上各不超过 $X/\log^{2.6}X$ 是充分条件。模型放松了精确差 2，需在真整数上控制联合符号。 |
| [筛后两组莫比乌斯和](signs/twin_sifted_composites.md) · [合并正负贡献](../core/composite_weight_floor.md#3-回到差-2-的正负贡献) | 已有 $\mathcal H=O(V)$。若能独立证明 $\mathcal H\le0.07V$，则 $T\ge(0.0035+o(1))V$。 |
| [差 2 的对数平均](signs/twin_log_average.md) · [真因子和](signs/twin_proper_divisors.md) | 改动少数素数上的符号仍能保留普通平均。需在真实莫比乌斯函数下独立控制筛后平均。 |
| [半素数超额与补偿](signs/twin_joint_balance.md) | 主项的积分修正放宽了充分门槛，但联合下界代回时两侧的 $2T$ 消掉。重开需用精确差 2 限制奇偶偏差。 |

## 从汇总量恢复配对

| 推导 | 不能从现有输入得到什么 |
|---|---|
| [反射反演](correlations/reflection_transfer.md) · [误差抵消](correlations/reflection_errors.md) · [单位权](correlations/unit_support.md) | 完整数据可以反演。平均误差与补位模型仍容许指定差缺失，需要带符号的误差控制。 |
| [跨行共用标记](correlations/shared_labels.md) · [周期标记](correlations/periodic_labels.md) | 逐行次数不能确定重合数。重开需把额外的跨行约束证明到真实整数上。 |
| [筛点与偏差](correlations/residual_pairs.md) · [行内频率](correlations/row_spectrum.md) | 可剥离部分小分母频率，仍需剩余相关的下界和能配合使用的扣减量上界。 |

也可对 $m,n>1$ 的窗口配对写出生成函数 $\sum u^{\Omega(m)}v^{\Omega(n)}$，其中 $\Omega$ 按重数计素因子。$uv$ 和 $uv^2$ 的系数分别计素数对与首端为素数、次端为半素数的配对。仍需独立约束这两个系数之间的关系。

## 专题与早期记录

以下专题沿用原目录。各层推导、独立补证和数据可从[专题与校验索引](../../checks/README.md)逐项查找。

- **筛法。** [联合筛选](../sieve/joint_sieve.md)与[重算](../sieve/refit.md)保留原窗口下的条件结论。[连续指数模型](../sieve/model_summary.md)汇总各因子层，[显式约数权重](../sieve/visible_weights.md)给出逐点恒等式。
- **反例与相位。** [联合反例](../models/joint_obstruction.md)和[增长阶约数矩](../models/growing_moments.md)讨论替代权能保留的统计量。[相位判据](../phases/hughes_window.md)与[大素因子审计](../phases/large_prime_audit.md)检查奇偶偏差。
- **外部材料。** [goldbach.tech 与 Lean 仓库核对](goldbach_tech_comparison.md)保留当时的检查范围。项目中的[反射相关推导](../core/composite_pairs.md#7-完整反射相关能处理哪些筛素数)还需区分例外集合内的素数与半素数。
- **早期记录。** [原始长稿](twin_prime_research.md) · [奇偶性审计](parity_route_audit.md) · [阶段复核](route_reassessment.md) · [逐条判定](route_limits.md)
