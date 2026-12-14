# 专题与有限校验

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [全部稿件](../notes/README.md) · [归档索引](../notes/archive/README.md) · [运行入口](run_all.py)

在仓库根目录用 Python 3.10+ 运行，只需标准库。[文档检查](validate_docs.py)单独核对内部链接、文章目录、分组和样本索引，不访问外网。

~~~sh
python -B checks/validate_docs.py
python -B checks/run_all.py current
python -B checks/run_all.py closure
python -B checks/run_all.py --list
python -B checks/run_all.py current --list
python -B checks/run_all.py
~~~

[运行程序](run_all.py)不指定组时自动发现全部 `check_*.py` 和 `audit_*.py`，每个脚本只运行一次。加 `-v` 显示明细。各脚本在独立进程中启用断言，失败时继续运行其余脚本，最后以非零状态退出。单独运行脚本时不要使用 `-O`。

## 如何选择校验

| 选择 | 核对内容 | 范围 |
|---|---|---|
| `current` | 零点公式与正弦核、跨尺度整除、差 2 的传递检验、双截点抵消、带符号余项、混合项、同余补点、指定差、完整性、统一归约和对照实验 | [当前方向](../notes/README.md#当前方向)的十七组样本 |
| `closure` | 一般移位、终点截断、递推终点、双侧下降、因子闭合与单侧树容量 | [方向 A 暂存](../notes/closure/README.md)的五组样本 |
| `multiplication` | 同尺度乘积、半群、比值、符号和素因子树 | [乘法路线复盘](../notes/archive/multiplication.md)的六组样本 |
| `mainline` | 原有常用样本，下方以 ★ 标记 | 保留旧命令和原成员，不代表研究优先级 |

以上选集允许交叉。按专题运行可选 [pairs](#配对)、[sieve](#筛法)、[phases](#相位) 和 [models](#反例模型)，每个脚本归入一个专题。校验覆盖有限恒等式、反例、证书和数值界。渐近误差、连续密度构造、外部预印本和 Lean 工程需另行复核。

## 如何解读结果

| 想核对的内容 | 运行方式 | 不能据此推出 |
|---|---|---|
| 展开、归一化和窗口边界 | `python -B checks/run_all.py pairs -v` | 真实素数的渐近相关界 |
| 分层、积分与筛权常数 | `python -B checks/run_all.py sieve` | 扣完合数后有正余量 |
| 带符号检验和替代模型 | 分别运行 `phases` 和 `models` 组 | 允许合数的反例也满足真实素性 |

## 配对

| `pairs` 组 | 对应稿件 |
|---|---|
| ★ [unified_pairs](check_unified_pairs.py) | [双端 Vaughan 分解](../notes/core/unified_pairs.md) · [欧拉函数](../notes/archive/totient/totient_hits.md) · [多次命中的分配与重合](../notes/archive/totient/totient_multiple.md#4-校验与止损) |
| ★ [mixed_terms](check_mixed_terms.py) | [四部分分解](../notes/core/mixed_terms.md) |
| ★ [composite_pairs](check_composite_pairs.py) | [合数配对与反射相关](../notes/core/composite_pairs.md) · [筛函数积分](../notes/archive/signs/twin_proper_divisors.md#2-保留筛函数的积分修正) · [联合下界与对照比例](../notes/archive/signs/twin_joint_balance.md) |
| ★ [product_lines](check_product_lines.py) | [跨窗口共用系数](../notes/core/repeated_coefficients.md#5-有限核对) · [除数反演与平方权](../notes/core/signed_window_correlation.md) · [乘积直线](../notes/core/product_lines.md) · [跨行标记](../notes/archive/correlations/shared_labels.md) · [周期标记](../notes/archive/correlations/periodic_labels.md) · [素性偏差](../notes/archive/correlations/residual_pairs.md) · [行内频率](../notes/archive/correlations/row_spectrum.md) |
| ★ [local_parity](check_local_parity.py) | [局部奇偶数组与大系数偏差](../notes/core/local_parity.md) |
| ★ [factor_swap](check_factor_swap.py) | [因子交换与尾部能量](../notes/core/factor_swap.md) |
| [zero_sine](check_zero_sine.py) | [正弦核的傅里叶变换、平移抵消和模型积分](../notes/current/zero_sine_stop.md) |
| [zero_pairs](check_zero_pairs.py) | [差 2 的零点和](../notes/current/zero_pairs.md) · [70 个候选差的傅里叶读数](../notes/current/zero_sine_stop.md#31-原频段内的固定差对照) · [前 400 个正纵坐标近似值](zeta_ordinates.txt) |
| [global_marks](check_global_marks.py) | [跨尺度标记、整除冲突和有限尾部代价](../notes/current/global_marks.md) |
| [twin_gram](check_twin_gram.py) | [九个相关、矩阵分解与单窗整数证书](../notes/current/twin_gram.md) |
| [twin_transfer](check_twin_transfer.py) | [从 U 到 V 的停止点、整除换元、最小素因子和改权对照](../notes/current/twin_transfer_stop.md) |
| [twin_band](check_twin_band.py) | [两个截点之间的除数、合数对抵消和局部二次型下界](../notes/current/twin_band.md) |
| [twin_projection](check_twin_projection.py) | [差 2 的两端大素因子标记](../notes/current/twin_projection.md) |
| [general_shifts](check_general_shifts.py) | [一般移位、有限矩阵列和、通往零列的路径与提升](../notes/closure/general_shifts.md) |
| [terminal_cutoff](check_terminal_cutoff.py) | [模 35 整数权、增长终点与合数行的分组](../notes/closure/terminal_cutoff.md) |
| [closure_power](check_closure_power.py) | [模 35 矩阵、原根排除和固定终点的生成](../notes/closure/closure_power.md) |
| [two_sided_closure](check_two_sided_closure.py) | [单侧与双侧真素因子、不同端点去重及下降链线性式](../notes/closure/two_sided_closure.md) |
| [factor_closure](check_factor_closure.py) | [因子分配、正反向路径搜索和下降闭包](../notes/closure/factor_closure.md) · [单侧树容量](../notes/papers/shifted-closure/status.md) |
| [gap_relocation](check_gap_relocation.py) | [同余补点、分段相邻间距和阶乘检验](../notes/current/gap_relocation.md) |
| [fixed_gaps](check_fixed_gaps.py) | [指定差、平移组、局部因子和删点](../notes/current/fixed_gaps.md) |
| [gap_cover](check_gap_cover.py) | [外层差值、阶乘标记及指定目标的最小删点代价](../notes/current/gap_cover.md) |
| [position_labels](check_position_labels.py) | [6 步标记与同标签反例](../notes/current/position_tests.md) |
| [window_rigidity](check_window_rigidity.py) | [整张近邻表](../notes/current/nearby_offsets.md) · [远距离等和与删点后的有限条件](../notes/current/window_rigidity.md) |
| [window_products](check_window_products.py) | [乘积枚举、素因子出现次数与精确秩](../notes/core/window_products.md) |
| [shift_monoid](check_shift_monoid.py) | [半群分解、原子与内部整除](../notes/core/shift_monoid.md) |
| [composite_ratios](check_composite_ratios.py) | [移位合数比值、局部余类与相位差](../notes/core/composite_ratios.md) |
| [liouville_bias](check_liouville_bias.py) | [Liouville 卷积、正号分配与差 2 相关](../notes/core/liouville_bias.md) |
| [shift_ratios](check_shift_ratios.py) | [乘法关系、行列式与完全积性符号](../notes/core/shift_ratios.md) |
| [shift_tree](check_shift_tree.py) | [素因子树的递降、分块与路径计数](../notes/core/shift_tree.md) |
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
| [projective_roots](check_projective_roots.py) | [射影直线、模逆计数与重复列表](../notes/phases/projective_roots.md) |
| [prime_reentry](check_prime_reentry.py) | [两步整除、对称删边与重新换入](../notes/phases/prime_reentry.md) |
| [large_divisor_phase](check_large_divisor_phase.py) | [大约数分层](../notes/phases/large_divisor_phase.md) |
| [large_prime_audit](check_large_prime_audit.py) | [大素因子审计](../notes/phases/large_prime_audit.md) |

## 反例模型

| `models` 组 | 对应稿件 |
|---|---|
| [joint_obstruction](check_joint_obstruction.py) | [联合反例](../notes/models/joint_obstruction.md) |
| [audit_joint_checks](audit_joint_checks.py) | [独立补证](../notes/models/joint_obstruction_review.md) · [多段检验](../notes/models/joint_obstruction_stress.md) |
| [growing_moments](check_growing_moments.py) | [增长阶约数矩](../notes/models/growing_moments.md) |

## 更新索引

- 增加稿件时，在[稿件目录](../notes/README.md)的对应主题下列一次。若附有校验，在本页链接对应脚本和文章。
- 新增 `check_*.py` 或 `audit_*.py` 时，在 [run_all.py](run_all.py) 的一个专题组登记。选集可引用已有脚本。若加入 `mainline`，同步标注 ★。
- 修改标题或调整文件位置后运行 `python -B checks/validate_docs.py`。它按本仓库使用的行内链接和标题格式检查，外部论文和跨分支链接需另行核对。

## 共用代码与样本

[统一整数标记](../notes/models/shared_integer_labels.md#6-有限核对)由 [product_lines](check_product_lines.py) 逐个检查分解符号和互补位置的标记冲突。[立方根试除](../notes/core/rough_window_transfer.md#6-有限核对)复用同一张约数表，分别核对放宽一端和两端时新增的计数。有限样本不检验渐近概率。

[窗口分解、唯一大素因子与半群闭包](window_data.py) · [整数筛表](arithmetic.py) · [筛权与积分](sieve_bounds.py) · [分带与分数消元](band_model.py) · [集合分割与投影](partition_model.py)

[乘积直线校验](check_product_lines.py)读取两份标记变更清单。[第一份](line_flips_one.txt)变更 1029 个标记，外部计数误差最多为 1。[第二份](line_flips.txt)变更 2461 个标记，外部计数误差最多为 2。两份样本都能使目标配对数变为零，适用范围见[跨行标记](../notes/archive/correlations/shared_labels.md)。
