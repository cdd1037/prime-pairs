# 孪生素数与强哥德巴赫猜想

[研究总纲](RESEARCH.md) · [平移与反射](notes/core/unified_pairs.md) · [复算指南](checks/README.md)

**当 $p$ 是素数时，$p+2$ 和 $N-p$ 的因子分解受到什么约束？** 现有筛权会给素数和一部分半素数完全相同的分数。项目研究怎样利用指定的差或和，取得额外的算术信息。两项猜想均未证明。

## 研究主线

| 问题 | 从哪里读起 |
|---|---|
| 哪些真实候选被现有筛权混在一起？ | [两题共用的整数例子](RESEARCH.md#1-用两个整数说明缺少的信息) |
| 两题怎样用同一组乘法系数表达？ | [双端 Vaughan 分解](notes/core/unified_pairs.md) |
| 为什么控制大多数目标仍可能漏掉差 2？ | [反演误差](notes/core/reflection_errors.md) · [替代权反例](notes/models/joint_obstruction.md) |
| 舍去非负的长项部分还能留下正下界吗？ | [四部分分解与估计](notes/core/mixed_terms.md) |
| 两端合数能独立估计多少？ | [指定因子区间的合数配对](notes/core/composite_pairs.md) |
| 两个乘积方程中，知道每条线两端的素数次数是否足够？ | [整数直线与重合数](notes/core/product_lines.md) |
| 同一整数在不同行、两题中共用标记，能否强制重合？ | [跨行约束与误差检验](notes/core/shared_labels.md) |

**阶段结果**　在 $X=10^7$ 的有限样本中，合用差 2 与指定和的外部行次数奇偶性，可以在留出的内区保证两边都有半素数配对。若每个外部次数允许误差 1，两题又能同时零重合。这个结果依赖精确的有限信息，尚不能给出无界尺度上的下界。详见[研究总纲](RESEARCH.md#跨行约束的精度)。

## 联合筛法作为对照

[同一批候选的判据与数值汇总](notes/sieve/joint_sieve.md)保留此前的条件性结果。新估计若要接入这套筛法，须对齐窗口、权重和误差。分项推导依次见[固定筛权](notes/sieve/li_liu_cutoff.md)、[分带上界](notes/sieve/switch_band.md)、[联合配权](notes/sieve/joint_weights.md)和[孪生侧重算](notes/sieve/refit.md)。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行。三条命令分别核对主线、筛法组与全部专题。脚本不能验证外部预印本的证明或无穷尺度上的误差估计。

~~~powershell
python checks/run_all.py mainline
python checks/run_all.py sieve
python checks/run_all.py
~~~

## 专题与历史稿

| 专题 | 稿件 |
|---|---|
| 深筛的其他条件 | [逐因子分裂](notes/sieve/deep_split.md) · [素数行](notes/sieve/prime_rows.md) |
| 连续指数模型 | [专题结论与适用条件](notes/sieve/model_summary.md) · [全部因子层](notes/sieve/full_model.md) · [减少精确筛项](notes/sieve/reduced_inputs.md) · [显式约数权重](notes/sieve/visible_weights.md) |
| 模型中的替换与分层 | [跨带替换](notes/sieve/band_exchange.md) · [三因子区域](notes/sieve/triple_regions.md) · [四因子](notes/sieve/factor_pairs.md) · [五因子](notes/sieve/five_factors.md) · [六因子](notes/sieve/six_factors.md) · [七因子](notes/sieve/seven_factors.md) |
| 配对 | [统一归约](notes/core/unified_pairs.md) → [精确反演](notes/core/reflection_transfer.md) → [正负抵消](notes/core/reflection_errors.md) → [单位权与半素数补位](notes/core/unit_support.md) |
| 相位 | [相位判据](notes/phases/hughes_window.md) → [协方差](notes/phases/phase_split.md) → [大约数分层](notes/phases/large_divisor_phase.md) → [大素因子审计](notes/phases/large_prime_audit.md) |
| 替代模型 | [联合模型](notes/models/joint_obstruction.md) → [补证](notes/models/joint_obstruction_review.md) → [多段检验](notes/models/joint_obstruction_stress.md) → [增长阶约数矩](notes/models/growing_moments.md) |
| 历史稿 | [早期长稿](notes/archive/twin_prime_research.md) · [原始审计](notes/archive/parity_route_audit.md) · [网站核对](notes/archive/goldbach_tech_comparison.md) · [阶段复核](notes/archive/route_reassessment.md) · [逐条判定](notes/archive/route_limits.md) |

历史稿中的研究建议按当时的条件保留。当前目标与各路线的适用范围以[研究总纲](RESEARCH.md)为准。
