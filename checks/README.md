# 专题与有限校验

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [归档索引](../notes/archive/README.md) · [运行入口](run_all.py)

在仓库根目录用 Python 3.10+ 标准库运行。每个脚本独立执行，失败时打印明细并继续，结束后若有失败则返回非零退出码。

~~~powershell
python checks/run_all.py mainline     # 核心配对与二次型筛选常数
python checks/run_all.py              # 全部专题，含归档
python checks/run_all.py sieve -v     # 显示筛法组的计算过程
python checks/check_product_lines.py  # 单独运行一个脚本
~~~

**★** 标出 `mainline` 的 5 项。其余脚本仍可按 `pairs`、`sieve`、`phases`、`models` 分组运行。脚本只核对有限恒等式、样本、证书和数值界。渐近误差、连续密度构造、外部预印本和 Lean 工程需另行复核。

| 组 | 校验脚本 | 对应稿件与数据 |
|---|---|---|
| `pairs` | ★ [unified_pairs](check_unified_pairs.py) | [双端 Vaughan 分解](../notes/core/unified_pairs.md) · [欧拉函数](../notes/core/totient_hits.md) · [多次命中的分配与重合](../notes/core/totient_multiple.md#4-校验与止损) |
| | ★ [mixed_terms](check_mixed_terms.py) | [四部分分解](../notes/core/mixed_terms.md) |
| | ★ [composite_pairs](check_composite_pairs.py) | [合数配对与反射相关](../notes/core/composite_pairs.md) · [筛函数积分](../notes/core/twin_proper_divisors.md#2-保留筛函数的积分修正) · [联合下界与对照比例](../notes/core/twin_joint_balance.md) |
| | ★ [product_lines](check_product_lines.py) | [乘积直线](../notes/core/product_lines.md) · [跨行标记](../notes/archive/correlations/shared_labels.md) · [周期标记](../notes/archive/correlations/periodic_labels.md) · [素性偏差](../notes/archive/correlations/residual_pairs.md) · [行内频率](../notes/archive/correlations/row_spectrum.md) · [误差 1](line_flips_one.txt) · [误差 2](line_flips.txt) |
| | [reflection_transfer](check_reflection_transfer.py) | [精确反演](../notes/archive/correlations/reflection_transfer.md) · [正负抵消](../notes/archive/correlations/reflection_errors.md) |
| | [unit_support](check_unit_support.py) | [单位权与半素数补位](../notes/archive/correlations/unit_support.md) |
| `sieve` | ★ [joint_sieve](check_joint_sieve.py) | [二次型筛选常数](../notes/core/split_norms.md) · [联合筛选](../notes/sieve/joint_sieve.md) · [逐因子分裂](../notes/sieve/deep_split.md) |
| | [li_liu](check_li_liu.py) | [固定筛权](../notes/sieve/li_liu_cutoff.md) · [分带上界](../notes/sieve/switch_band.md) |
| | [joint_weights](check_joint_weights.py) | [整数例子](../RESEARCH.md#1-用两个整数说明缺少的信息) · [联合配权](../notes/sieve/joint_weights.md) · [跨带替换](../notes/sieve/band_exchange.md) |
| | [refit](check_refit.py) | [孪生侧重算](../notes/sieve/refit.md) |
| | [prime_rows](check_prime_rows.py) | [素数行与同号边界](../notes/sieve/prime_rows.md) |
| | [triple_regions](check_triple_regions.py) | [三因子区域与容量](../notes/sieve/triple_regions.md) |
| | [factor_pairs](check_factor_pairs.py) | [四因子重组](../notes/sieve/factor_pairs.md) |
| | [five_factors](check_five_factors.py) | [五因子重组](../notes/sieve/five_factors.md) |
| | [six_factors](check_six_factors.py) | [六因子递推](../notes/sieve/six_factors.md) |
| | [seven_factors](check_seven_factors.py) | [七因子重组](../notes/sieve/seven_factors.md) |
| | [full_model](check_full_model.py) | [全部因子层](../notes/sieve/full_model.md) · [减少精确筛项](../notes/sieve/reduced_inputs.md) |
| | [visible_weights](check_visible_weights.py) | [显式约数权重](../notes/sieve/visible_weights.md) |
| `phases` | [hughes_window](check_hughes_window.py) | [相位判据](../notes/phases/hughes_window.md) · [协方差与偏置](../notes/phases/phase_split.md) |
| | [large_divisor_phase](check_large_divisor_phase.py) | [大约数分层](../notes/phases/large_divisor_phase.md) |
| | [large_prime_audit](check_large_prime_audit.py) | [大素因子审计](../notes/phases/large_prime_audit.md) |
| `models` | [joint_obstruction](check_joint_obstruction.py) | [联合反例](../notes/models/joint_obstruction.md) |
| | [audit_joint_checks](audit_joint_checks.py) | [独立补证](../notes/models/joint_obstruction_review.md) · [多段检验](../notes/models/joint_obstruction_stress.md) |
| | [growing_moments](check_growing_moments.py) | [增长阶约数矩](../notes/models/growing_moments.md) |

全量运行自动发现 `check_*.py` 和 `audit_*.py`，每个脚本在独立进程中启用断言。单独运行时也请保留断言。共用计算见[整数筛表](arithmetic.py)、[筛权与积分](sieve_bounds.py)、[分带与分数消元](band_model.py)、[集合分割与投影](partition_model.py)。
