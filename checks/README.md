# 专题与有限校验

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [归档索引](../notes/archive/README.md) · [运行入口](run_all.py)

在仓库根目录用 Python 3.10+ 运行，只需标准库。★ 标出主线的 7 项。部分脚本也复算归档稿件中的例子，归档时保留了这些断言。

~~~sh
python -B checks/run_all.py mainline
python -B checks/run_all.py
python -B checks/run_all.py pairs -v
python -B checks/check_product_lines.py
~~~

不指定组时自动发现全部 `check_*.py` 和 `audit_*.py`。分组可选 [pairs](#配对)、[sieve](#筛法)、[phases](#相位) 和 [models](#反例模型)。每个脚本在独立进程中启用断言。失败时显示明细，继续运行其余脚本，最终以非零状态退出。单独运行时不要使用 `-O`。

脚本核对有限恒等式、样本、证书和数值界。渐近误差、连续密度构造、外部预印本和 Lean 工程需另行复核。

## 配对

| `pairs` 组 | 对应稿件 |
|---|---|
| ★ [unified_pairs](check_unified_pairs.py) | [双端 Vaughan 分解](../notes/core/unified_pairs.md) · [欧拉函数](../notes/archive/totient/totient_hits.md) · [多次命中的分配与重合](../notes/archive/totient/totient_multiple.md#4-校验与止损) |
| ★ [mixed_terms](check_mixed_terms.py) | [四部分分解](../notes/core/mixed_terms.md) |
| ★ [composite_pairs](check_composite_pairs.py) | [合数配对与反射相关](../notes/core/composite_pairs.md) · [筛函数积分](../notes/archive/signs/twin_proper_divisors.md#2-保留筛函数的积分修正) · [联合下界与对照比例](../notes/archive/signs/twin_joint_balance.md) |
| ★ [product_lines](check_product_lines.py) | [跨窗口共用系数](../notes/core/repeated_coefficients.md#5-有限核对) · [除数反演与平方权](../notes/core/signed_window_correlation.md) · [乘积直线](../notes/core/product_lines.md) · [跨行标记](../notes/archive/correlations/shared_labels.md) · [周期标记](../notes/archive/correlations/periodic_labels.md) · [素性偏差](../notes/archive/correlations/residual_pairs.md) · [行内频率](../notes/archive/correlations/row_spectrum.md) |
| ★ [local_parity](check_local_parity.py) | [局部奇偶数组与大系数偏差](../notes/core/local_parity.md) |
| ★ [factor_swap](check_factor_swap.py) | [因子交换与尾部能量](../notes/core/factor_swap.md) |
| [reflection_transfer](check_reflection_transfer.py) | [精确反演](../notes/archive/correlations/reflection_transfer.md) · [正负抵消](../notes/archive/correlations/reflection_errors.md) |
| [unit_support](check_unit_support.py) | [单位权与半素数补位](../notes/archive/correlations/unit_support.md) |

## 筛法

| `sieve` 组 | 对应稿件 |
|---|---|
| ★ [joint_sieve](check_joint_sieve.py) | [二次型筛选常数](../notes/core/split_norms.md) · [联合筛选](../notes/sieve/joint_sieve.md) · [逐因子分裂](../notes/sieve/deep_split.md) |
| [li_liu](check_li_liu.py) | [固定筛权](../notes/sieve/li_liu_cutoff.md) · [分带上界](../notes/sieve/switch_band.md) |
| [joint_weights](check_joint_weights.py) | [整数例子](../RESEARCH.md#1-用两个整数说明缺少的信息) · [联合配权](../notes/sieve/joint_weights.md) · [跨带替换](../notes/sieve/band_exchange.md) |
| [refit](check_refit.py) | [孪生侧重算](../notes/sieve/refit.md) |
| [prime_rows](check_prime_rows.py) | [素数行与同号边界](../notes/sieve/prime_rows.md) |
| [triple_regions](check_triple_regions.py) | [三因子区域与容量](../notes/sieve/triple_regions.md) |
| [factor_pairs](check_factor_pairs.py) | [四因子重组](../notes/sieve/factor_pairs.md) |
| [five_factors](check_five_factors.py) | [五因子重组](../notes/sieve/five_factors.md) |
| [six_factors](check_six_factors.py) | [六因子递推](../notes/sieve/six_factors.md) |
| [seven_factors](check_seven_factors.py) | [七因子重组](../notes/sieve/seven_factors.md) |
| [full_model](check_full_model.py) | [全部因子层](../notes/sieve/full_model.md) · [减少精确筛项](../notes/sieve/reduced_inputs.md) |
| [visible_weights](check_visible_weights.py) | [显式约数权重](../notes/sieve/visible_weights.md) |

## 相位

| `phases` 组 | 对应稿件 |
|---|---|
| [hughes_window](check_hughes_window.py) | [相位判据](../notes/phases/hughes_window.md) · [协方差与偏置](../notes/phases/phase_split.md) |
| [large_divisor_phase](check_large_divisor_phase.py) | [大约数分层](../notes/phases/large_divisor_phase.md) |
| [large_prime_audit](check_large_prime_audit.py) | [大素因子审计](../notes/phases/large_prime_audit.md) |

## 反例模型

| `models` 组 | 对应稿件 |
|---|---|
| [joint_obstruction](check_joint_obstruction.py) | [联合反例](../notes/models/joint_obstruction.md) |
| [audit_joint_checks](audit_joint_checks.py) | [独立补证](../notes/models/joint_obstruction_review.md) · [多段检验](../notes/models/joint_obstruction_stress.md) |
| [growing_moments](check_growing_moments.py) | [增长阶约数矩](../notes/models/growing_moments.md) |

## 共用代码与样本

[统一整数标记](../notes/models/shared_integer_labels.md#6-有限核对)由 [product_lines](check_product_lines.py) 逐个检查分解符号和互补位置的标记冲突。[立方根试除](../notes/core/rough_window_transfer.md#6-有限核对)复用同一张约数表，分别核对放宽一端和两端时新增的计数。有限样本不检验渐近概率。

[整数筛表](arithmetic.py) · [筛权与积分](sieve_bounds.py) · [分带与分数消元](band_model.py) · [集合分割与投影](partition_model.py)

[乘积直线校验](check_product_lines.py)读取两份标记变更清单。[第一份](line_flips_one.txt)变更 1029 个标记，外部计数误差最多为 1。[第二份](line_flips.txt)变更 2461 个标记，外部计数误差最多为 2。两份样本都能使目标配对数变为零，适用范围见[跨行标记](../notes/archive/correlations/shared_labels.md)。
