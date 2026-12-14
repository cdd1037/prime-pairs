# 研究稿件索引

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [按失败原因查归档](archive/README.md) · [按程序查校验](../checks/README.md)

按研究问题查原文。每篇稿件在下方列一次。各稿正文保留写作时的判断，当前取舍以研究总纲为准。条件性结论依赖正文列出的前提，模型检验只覆盖相应的假设。归约、充分条件和有限样本都不能单独证明猜想。

| 要查什么 | 阅读入口 |
|---|---|
| 孪生素数的四组推导与停止点 | [当前方向](#当前方向) |
| 方向 A 的论文、源码和审阅说明 | [方向 A 暂存](#方向-a-暂存) |
| 精确差或指定和还差哪一项 | [归约与候选](#归约与候选) |
| 单靠乘积关系能否检出真配对 | [乘法结构与传播](#乘法结构与传播) |
| 哪些跨行偏差仍容许目标缺失 | [窗口与标记](#窗口与标记) |
| 哪些统计能被替代权复制 | [反例与相位](#反例与相位) |
| 以前调过哪些权和筛点 | [筛法与因子层](#筛法与因子层) |
| 为什么平均、反演或代数编码会失效 | [指定目标与反演](#指定目标与反演) |
| 哪些带符号估计仍待证明 | [符号与扣减](#符号与扣减) |
| 早期结论后来如何修正 | [研究审计](#研究审计) |

## 当前方向

当前目标为孪生素数的无穷性。下列四组按问题分类。每组最后一篇记录现有输入的局限。各项估计的精度见[研究总纲](../RESEARCH.md#无穷性需要什么)。

| 零点相关 | 研究状态 |
|---|---|
| [差 2 与黎曼 ζ 函数零点的带权和](current/zero_pairs.md) | 精确扣除高次素数幂、按函数方程配对的主项与其他零点的补偿 |
| [零点相关的正弦核检验与停止点](current/zero_sine_stop.md) | 原频段内至少一个固定差漏掉单对信号，扩展频段后两个权的模型值相差一个主项量级。暂停 |

| 带符号余项 | 研究状态 |
|---|---|
| [差 2 的带符号余项能集中在哪些合数对上](current/twin_projection.md) | 两端短除数消去、大素因子标记和负贡献的必要条件 |
| [差 2 的合数对抵消与两个截点之间的除数](current/twin_band.md) | 负项的稀疏支撑、两部分均很大的辅助和与合并截点的代价 |
| [从 U 到 V 的检验与停止点](current/twin_transfer_stop.md) | 右端小素因子层可消去，改权还能通过至四次方根的反向整除检验 |
| [保留两个截点的全部二次项能否检出差 2](current/twin_gram.md) | 真实合数对的矩阵下界、九个相关的限制及一个有限窗口的整数证书 |

| 指定差与完整性 | 研究状态 |
|---|---|
| [外层素数差值与原窗口的完整性](current/gap_cover.md) | 单点删失的独立代价、指定目标的等价计数和多差值对照 |
| [差 30、差 2 与差 4 能否从其他差值推出](current/fixed_gaps.md) | 平移组最短跨度、相邻差恒等式、局部因子限制和保留其他配对的代价 |
| [清空差 2 后，哪些相邻间距会改变](current/gap_relocation.md) | 区块内同余计数、带符号间距差和补入合数的完整性代价 |
| [假设有最后一对孪生素数，跨尺度整除能推出什么](current/global_marks.md) | 一张无限表、未冲突合数的二次上界与停止点 |

| 位置与关系 | 研究状态 |
|---|---|
| [加法位置与乘法关系](current/position_tests.md) | 6 步标记反例与候选检验方法 |
| [近邻信息的影响范围](current/nearby_offsets.md) | 同时加入短距离非目标邻边，对合数权的改变上界 |
| [远距离等和关系与整数位置](current/window_rigidity.md) | 三项等和式给出仿射约束，一条乘积式固定原点。删去真配对后仍能还原位置 |

## 方向 A 暂存

[五篇笔记的结论与范围](closure/README.md) · [奇素数移位的真素因子闭合与幂次上界](papers/shifted-closure/README.md) · [PDF](papers/shifted-closure/shifted-closure.pdf) · [LaTeX 源码](papers/shifted-closure/shifted-closure.tex)

| 研究记录 | 状态 |
|---|---|
| [收束记录与单侧树的容量](papers/shifted-closure/status.md) | 固定目标的上界无法直接用于增长目标 |
| [一般有限移位的闭合集与共同终点](closure/general_shifts.md) | 目标的必要条件、合数邻点选择、辅助素数与有限矩阵收缩 |
| [幂次上界复核与随窗口增长的终点](closure/terminal_cutoff.md) | 另一套矩阵收缩证明、单终点影响和固定三素数模式 |
| [闭合集合的幂次上界与递推终点](closure/closure_power.md) | 固定目标的双侧上界、单侧与终点的增长关系、有限起点生成法的限制 |
| [复核向下闭合，比较单侧与双侧的不同端点](closure/two_sided_closure.md) | 两层下降证明、双侧漏点上界及按不同孪生对去重 |
| [移位素因子的分配、同时可达性与闭合](closure/factor_closure.md) | 真实素数上的唯一分配、同时到达不同终点及闭合集合的倒数和 |

## 归约与候选

| 文章 | 用途与边界 |
|---|---|
| [平移与反射](core/unified_pairs.md) | 完整整数窗口下的双端 Vaughan 分解。固定差和指定和有不同的余项 |
| [长项的四部分分解](core/mixed_terms.md) | 检查舍去非负部分后的净余量 |
| [合数配对](core/composite_pairs.md) | 分开记录新增的合数下界和同步增加的扣减量 |
| [乘积直线](core/product_lines.md) | 区分两列各自的次数与在同一位置重合的次数 |
| [非负合数权](core/composite_weight_floor.md) | 常数 8 的限制只适用于文中规定的权和除数范围 |
| [二次型的两组半维筛](core/split_norms.md) | 五类候选合计下界，未单独控制素数类 |
| [二次型表示数的奇偶](core/quadratic_pair_parity.md) | 逐点计数与卷积后取奇偶的区别，和侧只涉及 8 的倍数 |

## 乘法结构与传播

纯乘法判据已暂停。原稿路径保留，复盘页说明各项结论对外部估计的依赖。

| 文章 | 用途与边界 |
|---|---|
| [乘法结构路线复盘](archive/multiplication.md) | 按适用范围区分有限反例、组合上界与有条件推论 |
| [同一窗口的乘积等式](core/window_products.md) | 四边形、任意长度的乘法关系，以及真实合数与素数可以互换的范围 |
| [移位素数的乘法半群](core/shift_monoid.md) | 可分解生成元的上界，原子计数的限制及有条件的无素元结论 |
| [比值群的复核与 Elliott 推论](core/ratio_review.md) | 外部定理的量词、商群特征平均和无需符号估计的短推导 |
| [移位合数的比值群](core/composite_ratios.md) | 同一远处窗口复制固定目标比值的范围，及完全积性函数的限制 |
| [素数负号与差 2 相关](core/liouville_bias.md) | 以 Hughes 定理 3 为输入，刻画改动部分素数符号后的可达极限 |
| [乘法关系与素数位置上的符号](core/shift_ratios.md) | 行列式与乘积的精确计数，以及从普通平均转到素数起点时的反例 |
| [差 2 与素因子树](core/shift_tree.md) | 一个固定起点可影响几乎所有大素数。叶子数检验又要求额外的素性 |

## 窗口与标记

| 文章 | 用途与边界 |
|---|---|
| [共用系数](core/repeated_coefficients.md) | 两题的行定义、正偏差与真实素数删点检验 |
| [带符号相关](core/signed_window_correlation.md) | 短除数消去、平方权和抽象奇偶数组 |
| [同一整数共用标记](models/shared_integer_labels.md) | 所有分解查同一张表，允许合数入选 |
| [两端固定幂次试除](core/rough_window_transfer.md) | 合数误收与目标缺额之间的关系 |
| [局部奇偶反例](core/local_parity.md) | 差 2 的分段能量。注意第 6 节的预印本前提 |
| [因子交换与尾部能量](core/factor_swap.md) | 差 2 的交换约束、稀疏标记和两层极限 |

## 反例与相位

| 文章 | 检验的输入 |
|---|---|
| [联合反例](models/joint_obstruction.md) | 整除分布、总差和频率等条件能否同时满足 |
| [内部审稿与补证](models/joint_obstruction_review.md) | 对前文假设、误差和证明步骤逐项复核 |
| [多段检验](models/joint_obstruction_stress.md) | 两段配平的误差与多组固定约数权 |
| [增长阶约数矩](models/growing_moments.md) | 约数权的阶数随尺度增大时的限制 |
| [Hughes 比较与窗口](phases/hughes_window.md) | 对照外部定理的精度与所需判据 |
| [高阶矩中的射影直线与根计数](phases/projective_roots.md) | 已收口。两种计数顺序、闭路径的换根误差与完整标签的限制 |
| [大模数路径中重新换入的素数](phases/prime_reentry.md) | 已收口。两步整除、共享素数的平均权重与删边后的闭路径 |
| [相位分解](phases/phase_split.md) | 移位莫比乌斯相位、中间素因子与协方差 |
| [大约数分层](phases/large_divisor_phase.md) | 两个大素因子的贡献和带符号生成函数 |
| [大素因子审计](phases/large_prime_audit.md) | 替代权能通过的检验及隐含孪生下界的风险 |

## 筛法与因子层

固定筛点的数值和连续指数模型的观察分界使用不同的假设。单靠调参的路线暂停。

| 问题 | 文章与顺序 |
|---|---|
| 原筛权、近平衡半素数、联合筛选 | [固定筛点](sieve/li_liu_cutoff.md) → [分带上界](sieve/switch_band.md) → [联合筛选](sieve/joint_sieve.md) |
| 同一窗口怎样扣减 | [联合配权](sieve/joint_weights.md) → [孪生侧重算](sieve/refit.md) |
| 加深试除后还有哪些偏差 | [深筛和分裂](sieve/deep_split.md) → [真实素数行](sieve/prime_rows.md) |
| 连续模型的结论及假设 | [分界汇总](sieve/model_summary.md) · [跨带替换](sieve/band_exchange.md) |
| 分层改变因子个数 | [三因子](sieve/triple_regions.md) · [四因子](sieve/factor_pairs.md) · [五因子](sieve/five_factors.md) · [六因子](sieve/six_factors.md) · [七因子](sieve/seven_factors.md) |
| 放开全部层后还需多少输入 | [全层模型](sieve/full_model.md) → [减少筛项](sieve/reduced_inputs.md) → [显式约数权](sieve/visible_weights.md) |

## 指定目标与反演

| 问题 | 文章与顺序 |
|---|---|
| 平移、例外集合与删点 | [例外集合的能量](archive/targets/exception_energy.md) · [改变系数](archive/targets/exceptional_coefficients.md) |
| 编码后的整除重数 | [结式](archive/targets/pair_resultant.md) · [跨行行列式](archive/targets/cross_determinant.md) |
| 模类与三端过滤 | [幂剩余](archive/targets/power_residues.md) · [模 421 的受限表示](archive/targets/restricted_pairs.md) |
| 反射和能否恢复固定差 | [精确反演](archive/correlations/reflection_transfer.md) → [反演误差](archive/correlations/reflection_errors.md) → [单位权](archive/correlations/unit_support.md) |
| 按位置共用标记 | [跨行标记](archive/correlations/shared_labels.md) · [周期标记](archive/correlations/periodic_labels.md) |
| 筛后偏差与频率 | [残留偏差](archive/correlations/residual_pairs.md) · [行内频率](archive/correlations/row_spectrum.md) |
| 欧拉函数的合数误收 | [一次命中](archive/totient/totient_hits.md) → [多次命中](archive/totient/totient_multiple.md) |

## 符号与扣减

| 问题 | 文章与顺序 |
|---|---|
| 调整筛点及陈氏换位 | [两个筛点](archive/signs/band_margin.md) · [两次使用莫比乌斯符号](archive/signs/parity_switch.md) |
| 差 2 的单侧估计 | [带符号估计](archive/signs/twin_signed_sum.md) → [合数首端](archive/signs/twin_composite_bound.md) |
| 模数的素因子个数与误差 | [联合符号](archive/signs/twin_factor_order.md) → [误差门槛](archive/signs/twin_factor_threshold.md) |
| 筛后剩余项能否只在合数上计算 | [两组莫比乌斯和](archive/signs/twin_sifted_composites.md) |
| 普通平均能否保留所需的符号 | [对数平均](archive/signs/twin_log_average.md) → [真因子和](archive/signs/twin_proper_divisors.md) |
| 为什么改进常数后真配对项仍会相消 | [半素数超额与补偿](archive/signs/twin_joint_balance.md) |

## 研究审计

| 文章 | 阅读时注意 |
|---|---|
| [数值门槛与适用条件](archive/thresholds.md) | 按原窗口查必要下限、未证条件及误收规模 |
| [原始长稿](archive/twin_prime_research.md) | 查单端 Type-II 归约及符号定义，旧路线优先级仅作历史记录 |
| [奇偶性障碍审计](archive/parity_route_audit.md) | 29 节历史检验。关于方法适用范围，结合下一篇阅读 |
| [逐条判定](archive/route_limits.md) | 区分推法无效、现有输入不足和关键估计未得 |
| [阶段复核](archive/route_reassessment.md) | 对照旧判断与已跟进的推导 |
| [外部资料与 Lean 仓库对照](archive/goldbach_tech_comparison.md) | 只反映该稿核对时的版本和范围 |
