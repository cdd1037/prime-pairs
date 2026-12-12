# 孪生素数与哥德巴赫猜想

[研究总纲](RESEARCH.md) · [最新结果](notes/sieve/joint_weights.md) · [复算指南](checks/README.md)

给定素数 $p$，怎样证明 $p+2$ 或 $N-p$ 在筛后仍有素数？**本项目尚未证明两项猜想。** 在目前的分带模型里，一类半素数可以替换全部素数，同时保留已有的统计量。下一步是找出能区分两者的算术约束。

## 主线 · 同一批候选上的加权筛与深筛

1. [联合筛选](notes/sieve/joint_sieve.md)给出同一窗口内的计数恒等式，说明还须扣除哪些半素数。
2. [固定筛权](notes/sieve/li_liu_cutoff.md)回到李嘉旻、刘建亚的原窗口，核算提高筛点的代价。
3. [联合配权](notes/sieve/joint_weights.md)给出模型内的最小值，说明额外的分带上界能改进哪一项。

## 专题索引

| 目录 | 阅读顺序 |
|---|---|
| `notes/sieve/` 相关估计 | [分带上界](notes/sieve/switch_band.md) · [逐因子分裂](notes/sieve/deep_split.md) · [素数行](notes/sieve/prime_rows.md) |
| `notes/core/` 配对 | [统一归约](notes/core/unified_pairs.md) → [精确反演](notes/core/reflection_transfer.md) → [正负抵消](notes/core/reflection_errors.md) → [单位权与半素数补位](notes/core/unit_support.md) |
| `notes/phases/` 相位 | [相位判据](notes/phases/hughes_window.md) → [协方差](notes/phases/phase_split.md) → [大约数分层](notes/phases/large_divisor_phase.md) → [大素因子审计](notes/phases/large_prime_audit.md) |
| `notes/models/` 替代模型 | [联合模型](notes/models/joint_obstruction.md) → [补证](notes/models/joint_obstruction_review.md) → [多段检验](notes/models/joint_obstruction_stress.md) → [增长阶约数矩](notes/models/growing_moments.md) |
| `notes/archive/` 历史稿 | [早期长稿](notes/archive/twin_prime_research.md) · [原始审计](notes/archive/parity_route_audit.md) · [网站核对](notes/archive/goldbach_tech_comparison.md) · [阶段复核](notes/archive/route_reassessment.md) · [逐条判定](notes/archive/route_limits.md) |

历史稿保留当时的假设和建议，当前取舍见[研究总纲](RESEARCH.md)。项目推导尚未经过独立同行评审或形式化验收。

## 复算

在项目根目录使用 Python 3.10+，仅需标准库。第一条运行筛法组，第二条运行全部有限核验。

~~~powershell
python checks/run_all.py sieve
python checks/run_all.py
~~~
