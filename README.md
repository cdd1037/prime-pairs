# 孪生素数与哥德巴赫猜想

[研究总纲](RESEARCH.md) · [当前任务](notes/sieve/joint_sieve.md) · [复算指南](checks/README.md)　2026 年 12 月 13 日

**两项猜想在本项目中都未得到证明。** 现在研究同一个问题。给定素数 $p$，当 $m=p+2$ 或 $m=N-p$ 时，怎样证明筛后还留有素数 $m$？

## 主线

1. **固定配对。** [统一归约](notes/core/unified_pairs.md)写出平移和反射共享的主项结构。[基础报告](notes/core/twin_prime_research.md)给出差 2 的单侧下界判据。
2. **同时限制因子。** [联合筛选](notes/sieve/joint_sieve.md)将较小素因子的上界和深筛放在同一批候选上。下一步是复原原筛，逐步提高筛点，记录下界何时失效。
3. **扣除半素数。** [分带上界](notes/sieve/switch_band.md)与[逐因子分裂](notes/sieve/deep_split.md)核算扣减代价。[素数行](notes/sieve/prime_rows.md)检查筛得过深后符号是否仍有抵消。

## 交叉检验与历史记录

| 问题 | 按顺序阅读 |
|---|---|
| 和的表示数能否控制指定差？ | [精确反演](notes/core/reflection_transfer.md) → [正负抵消](notes/core/reflection_errors.md) → [单位权与半素数补位](notes/core/unit_support.md) |
| 素因子信息能否辨别奇偶性？ | [相位判据](notes/phases/hughes_window.md) → [协方差](notes/phases/phase_split.md) → [大约数分层](notes/phases/large_divisor_phase.md) → [大素因子审计](notes/phases/large_prime_audit.md) |
| 哪些统计条件允许零配对？ | [联合模型](notes/models/joint_obstruction.md)与[补证](notes/models/joint_obstruction_review.md) → [多段检验](notes/models/joint_obstruction_stress.md) → [增长阶约数矩](notes/models/growing_moments.md) |
| 此前为何暂停某些推法？ | [原始审计](notes/core/parity_route_audit.md) · [网站核对](notes/review/goldbach_tech_comparison.md) · [阶段复核](notes/review/route_reassessment.md) · [逐条判定](notes/review/route_limits.md) |

各稿保留当时的假设、版本与建议。路线优先级以[研究总纲](RESEARCH.md)为准。内部推导尚未经过独立同行评审或形式化验收。

## 复算

在项目根目录使用 Python 3.10 或更高版本，仅依赖标准库。第一条运行主线，第二条运行全部有限核验。

~~~powershell
python checks/run_all.py sieve
python checks/run_all.py
~~~
