# 有限核验

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [运行入口](run_all.py)

使用 Python 3.10+ 标准库，在项目根目录运行全部、指定组或单项。省略组名时自动运行全部以 `check_` 或 `audit_` 开头的脚本。每项在独立进程中启用断言，任一失败则整体返回非零退出码。

~~~powershell
python checks/run_all.py
python checks/run_all.py sieve
python checks/check_joint_sieve.py
~~~

| 组名 | 研究问题 | 脚本与对应稿件 |
|---|---|---|
| `sieve` | 同一批候选能否同时满足两项限制？ | [联合筛选](../notes/sieve/joint_sieve.md) · [check_joint_sieve.py](check_joint_sieve.py) |
| | 12 项权重、分带组合、扩大项积分与筛点零点 | [固定筛权核算](../notes/sieve/li_liu_cutoff.md) · [check_li_liu.py](check_li_liu.py) |
| | 分带模型的精确最小值、第三项积分与筛点零点 | [联合配权](../notes/sieve/joint_weights.md) · [check_joint_weights.py](check_joint_weights.py) |
| | 分带扣减的常数 | [半素数上界](../notes/sieve/switch_band.md) · [check_switch_band.py](check_switch_band.py) |
| | 余类、平方与互逆因子 | [分裂限制](../notes/sieve/deep_split.md) · [check_deep_split.py](check_deep_split.py) |
| | 行标重数和同号边界 | [素数行](../notes/sieve/prime_rows.md) · [check_prime_rows.py](check_prime_rows.py) |
| `pairs` | 平移、反射与双端 Vaughan 分解 | [统一归约](../notes/core/unified_pairs.md) · [check_unified_pairs.py](check_unified_pairs.py) |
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

[arithmetic.py](arithmetic.py) 提供素数表、带符号的 Möbius 表、粗筛和整数幂截断。[sieve_bounds.py](sieve_bounds.py) 集中维护两题的分带、12 项权重、有理数积分界与筛点二分计算。

单独运行脚本时不要关闭断言。核验只涉及有限恒等式、数值界和样本，不检查渐近误差、外部预印本证明或 Lean 工程。
