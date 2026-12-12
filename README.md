# 孪生素数与哥德巴赫猜想

[研究总纲](RESEARCH.md) · [当前推导](notes/sieve/reduced_inputs.md) · [复算指南](checks/README.md)

给定素数 $p$，怎样证明 $m=p+2$ 或 $m=N-p$ 在筛后仍有素数？**本项目尚未证明两项猜想。** 在列明的解析估计下，可以给出素数与受限半素数合计的正下界。要单独留下素数，还需控制半素数能占去多少。

## 从哪里读起

| 要查的问题 | 推荐稿件 |
|---|---|
| 同一批候选能否同时加权和深筛？ | [联合筛选](notes/sieve/joint_sieve.md) → [固定筛权](notes/sieve/li_liu_cutoff.md) → [联合配权](notes/sieve/joint_weights.md) |
| 哪些信息足以确定模型里的素数质量？ | [全部因子层](notes/sieve/full_model.md) → [减少精确筛项与共同扣减公式](notes/sieve/reduced_inputs.md) |
| 为什么同一份统计能容纳有素数和无素数两种分布？ | [跨带替换](notes/sieve/band_exchange.md)给出约数统计的定义，[三因子区域](notes/sieve/triple_regions.md)给出局部密度条件和共同背景。 |
| 怎样从少量因子推到全部因子？ | [四因子的分割表示](notes/sieve/factor_pairs.md) → [五因子](notes/sieve/five_factors.md) → [六因子](notes/sieve/six_factors.md) → [七因子](notes/sieve/seven_factors.md) |

当前重点是把两题共用的扣减公式写成可估计的约数加权和。模型中的观察指数只说明给定哪些统计，真实整数上的估计精度仍待研究。各项结论的适用条件和暂停路线见[研究总纲](RESEARCH.md)。

## 专题索引

| 目录 | 阅读顺序 |
|---|---|
| `notes/sieve/` 相关估计 | [分带上界](notes/sieve/switch_band.md) · [逐因子分裂](notes/sieve/deep_split.md) · [素数行](notes/sieve/prime_rows.md) |
| `notes/core/` 配对 | [统一归约](notes/core/unified_pairs.md) → [精确反演](notes/core/reflection_transfer.md) → [正负抵消](notes/core/reflection_errors.md) → [单位权与半素数补位](notes/core/unit_support.md) |
| `notes/phases/` 相位 | [相位判据](notes/phases/hughes_window.md) → [协方差](notes/phases/phase_split.md) → [大约数分层](notes/phases/large_divisor_phase.md) → [大素因子审计](notes/phases/large_prime_audit.md) |
| `notes/models/` 替代模型 | [联合模型](notes/models/joint_obstruction.md) → [补证](notes/models/joint_obstruction_review.md) → [多段检验](notes/models/joint_obstruction_stress.md) → [增长阶约数矩](notes/models/growing_moments.md) |
| `notes/archive/` 历史稿 | [早期长稿](notes/archive/twin_prime_research.md) · [原始审计](notes/archive/parity_route_audit.md) · [网站核对](notes/archive/goldbach_tech_comparison.md) · [阶段复核](notes/archive/route_reassessment.md) · [逐条判定](notes/archive/route_limits.md) |

历史稿保留当时的假设和建议。项目推导尚未经过独立同行评审或形式化验收。

## 复算

在项目根目录使用 Python 3.10+，仅需标准库。以下命令依次核对当前公式、运行筛法组和运行全部有限核验。

~~~powershell
python checks/check_reduced_inputs.py
python checks/run_all.py sieve
python checks/run_all.py
~~~
