# 有限核验

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [运行入口](run_all.py)

在仓库根目录用 Python 3.10+ 标准库运行。三条命令依次覆盖主线、整个筛法组和全部专题。

~~~powershell
python checks/run_all.py mainline
python checks/run_all.py sieve
python checks/run_all.py
~~~

核验覆盖有限恒等式、分数消元、数值界与选定样本。连续密度构造及渐近误差需要另行论证。脚本不检查外部预印本的证明或 Lean 工程。

## 主线

运行 `python checks/run_all.py mainline` 可按下表顺序完成九项核验。各脚本和稿件的链接见下方专题表。

| 核验对象 | 脚本 |
|---|---|
| 双端分解、四部分恒等式和筛函数常数 | `check_unified_pairs`、`check_mixed_terms` |
| 筛点差分、两端合数配对的积分界和两组整数样本 | `check_composite_pairs` |
| 乘积方程的模逆枚举、单侧次数和重合范围 | `check_product_lines` |
| 跨行共用标记、模 2 消元和两套零重合证书 | `check_shared_labels` |
| 实际素因子对应的 12 项记录、固定差反演和替代权反例 | `check_joint_weights`、`check_reflection_errors`、`check_joint_obstruction` |
| 孪生侧重算的数值对照 | `check_refit` |

## 联合筛法

`sieve` 保留原有的 15 项。以下五项核对候选定义、筛权和积分。其余十项见下一节。

| 研究问题 | 稿件与核验脚本 |
|---|---|
| 同一批候选能否同时满足两项限制？ | [联合筛选](../notes/sieve/joint_sieve.md) · [check_joint_sieve.py](check_joint_sieve.py) |
| 12 项权重、分带组合、扩大项积分与筛点零点 | [固定筛权核算](../notes/sieve/li_liu_cutoff.md) · [check_li_liu.py](check_li_liu.py) |
| 分带扣减的常数 | [半素数上界](../notes/sieve/switch_band.md) · [check_switch_band.py](check_switch_band.py) |
| 真实整数例子、分带最小值、筛点零点与替换容量 | [整数例子](../RESEARCH.md#1-用两个整数说明缺少的信息) · [联合配权](../notes/sieve/joint_weights.md) · [跨带替换](../notes/sieve/band_exchange.md) · [check_joint_weights.py](check_joint_weights.py) |
| 从 $x^{1/9}$ 直接起筛的逐点权重、积分与余量 | [孪生侧重算](../notes/sieve/refit.md) · [check_refit.py](check_refit.py) |

## 深筛与连续指数模型

[模型专题](../notes/sieve/model_summary.md)区分约数的观察范围与实际筛点。[减少精确筛项](../notes/sieve/reduced_inputs.md)的输出中，$S$ 合计 $DE$ 和 $EE$ 两类半素数，$F_4$ 表示达标四标签块的两因子贡献。在相应区间内禁用 $DE$ 后，$S=V_3$，$F_4$ 对应的量由可见统计和禁令确定。

| 研究问题 | 稿件与核验脚本 |
|---|---|
| 余类、平方与互逆因子 | [分裂限制](../notes/sieve/deep_split.md) · [check_deep_split.py](check_deep_split.py) |
| 行标重数和同号边界 | [素数行](../notes/sieve/prime_rows.md) · [check_prime_rows.py](check_prime_rows.py) |
| 交集分区、各区域容量与零素数解 | [三因子区域](../notes/sieve/triple_regions.md) · [check_triple_regions.py](check_triple_regions.py) |
| 四因子重组、可见约数与最大差额 | [固定因子对](../notes/sieve/factor_pairs.md) · [check_factor_pairs.py](check_factor_pairs.py) |
| 五因子重组、成对指数和抵消与非负性 | [五因子重组](../notes/sieve/five_factors.md) · [check_five_factors.py](check_five_factors.py) |
| 六因子递推、12 项相同的反例与非负性 | [六因子重组](../notes/sieve/six_factors.md) · [check_six_factors.py](check_six_factors.py) |
| 七因子重组与固定筛点的全层充分界 | [七因子重组](../notes/sieve/seven_factors.md) · [check_seven_factors.py](check_seven_factors.py) |
| 全层分界、投影覆盖与恢复公式 | [全部因子层](../notes/sieve/full_model.md) · [check_full_model.py](check_full_model.py) |
| 精确筛项的取舍、分界和半素数加权扣减 | [减少精确筛项](../notes/sieve/reduced_inputs.md) · [check_reduced_inputs.py](check_reduced_inputs.py) |
| 可见约数加权和、各层误差与半素数扣减常数 | [显式约数权重](../notes/sieve/visible_weights.md) · [check_visible_weights.py](check_visible_weights.py) |

## 其他专题

| 组名 | 研究问题 | 脚本与对应稿件 |
|---|---|---|
| `pairs` | 平移、反射与双端 Vaughan 分解 | [统一归约](../notes/core/unified_pairs.md) · [check_unified_pairs.py](check_unified_pairs.py) |
| | 四部分分解、补充筛选与常数界 | [单侧含小因子](../notes/core/mixed_terms.md) · [check_mixed_terms.py](check_mixed_terms.py) |
| | 筛点差分、两端最小因子及积分上下界 | [合数配对](../notes/core/composite_pairs.md) · [check_composite_pairs.py](check_composite_pairs.py) |
| | 乘积方程、局部余类与逐行重合数 | [整数直线](../notes/core/product_lines.md) · [check_product_lines.py](check_product_lines.py) |
| | 合并两题的奇偶方程、留出行下界和误差 | [跨行检验](../notes/core/shared_labels.md) · [check_shared_labels.py](check_shared_labels.py) · [误差 1](line_flips_one.txt) · [误差 2](line_flips.txt) |
| | 模 6 分组与相位反演 | [反演](../notes/core/reflection_transfer.md) · [check_reflection_transfer.py](check_reflection_transfer.py) |
| | 全移位、四项分解与分段补权 | [正负抵消](../notes/core/reflection_errors.md) · [check_reflection_errors.py](check_reflection_errors.py) |
| | 单位权、补位与最小重合 | [素因子限制](../notes/core/unit_support.md) · [check_unit_support.py](check_unit_support.py) |
| `phases` | 平方节点与单位根投影 | [相位判据](../notes/phases/hughes_window.md) · [check_hughes_window.py](check_hughes_window.py) |
| | 协方差与偏置模型 | [相位分解](../notes/phases/phase_split.md) · [check_phase_split.py](check_phase_split.py) |
| | 生成函数与大约数分层 | [大约数](../notes/phases/large_divisor_phase.md) · [check_large_divisor_phase.py](check_large_divisor_phase.py) |
| | 整数恒等式、双重配平与权重越界 | [大素因子](../notes/phases/large_prime_audit.md) · [check_large_prime_audit.py](check_large_prime_audit.py) |
| `models` | 两段配平与抽样禁配 | [联合模型](../notes/models/joint_obstruction.md) · [check_joint_obstruction.py](check_joint_obstruction.py) |
| | 独立试除、反射目标与双线性相位 | [补证](../notes/models/joint_obstruction_review.md) · [多段构造](../notes/models/joint_obstruction_stress.md) · [audit_joint_checks.py](audit_joint_checks.py) |
| | 节点、矩、尾项和插值 | [增长阶约数矩](../notes/models/growing_moments.md) · [check_growing_moments.py](check_growing_moments.py) |

## 公共模块与运行方式

| 模块 | 职责 |
|---|---|
| [arithmetic.py](arithmetic.py) | 素数表、Möbius 函数、粗筛和整数幂截断 |
| [sieve_bounds.py](sieve_bounds.py) | 两题分带、12 项权重、有理数积分界与筛点二分 |
| [band_model.py](band_model.py) | 区域容量、共同背景、分项汇总与分数消元 |
| [partition_model.py](partition_model.py) | 集合分割、带符号递推、块和区间与投影树 |

`run_all.py` 可指定表中的组名。省略组名时自动发现以 `check_` 或 `audit_` 开头的脚本。每个脚本由独立进程启用断言运行，任一失败则整体返回非零退出码。单独运行脚本时也请保留断言。
