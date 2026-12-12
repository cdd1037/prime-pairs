# 有限核验

[项目首页](../README.md) · [研究总纲](../RESEARCH.md) · [统一入口](run_all.py)

在项目根目录运行。建议 Python 3.10 或更高版本，仅用标准库。第一条运行全部，第二条只复查大约数分解。

~~~powershell
python checks/run_all.py
python checks/check_large_divisor_phase.py
~~~

统一入口依次启动独立进程，启用断言，任一程序失败时最终返回非零退出码。单独运行也应启用断言。几个程序共用 [check_prime_rows.py](check_prime_rows.py) 的素数表和 Möbius 表，请保留相对位置。

| 程序 | 有限核验范围 | 对应稿件 |
|---|---|---|
| [check_switch_band.py](check_switch_band.py) | 指数余量、分带积分的有理数上下界、扣减常数 | [半素数上界](../notes/sieve/switch_band.md) |
| [check_deep_split.py](check_deep_split.py) | 局部因子、深筛枚举、模 11 等余类中的互逆对和平方 | [分裂限制](../notes/sieve/deep_split.md) |
| [check_prime_rows.py](check_prime_rows.py) | 行标重数、带符号行和、深筛同号边界 | [素数行](../notes/sieve/prime_rows.md) |
| [check_joint_obstruction.py](check_joint_obstruction.py) | 两段配平、抽样后的禁配关系 | [联合反例](../notes/models/joint_obstruction.md) |
| [audit_joint_checks.py](audit_joint_checks.py) | 独立试除、301 个反射目标、卷积截断、双线性相位与有限矩 | [自审](../notes/models/joint_obstruction_review.md) · [多段构造](../notes/models/joint_obstruction_stress.md) |
| [check_growing_moments.py](check_growing_moments.py) | 节点、矩、核的尾项和插值系数 | [增长阶约数矩](../notes/models/growing_moments.md) |
| [check_hughes_window.py](check_hughes_window.py) | 平方节点修正、单位根投影、有限窗口中的误差 | [相位判据](../notes/phases/hughes_window.md) |
| [check_phase_split.py](check_phase_split.py) | 子集反演、协方差、Parseval 恒等式和偏置模型 | [相位分解](../notes/phases/phase_split.md) |
| [check_large_divisor_phase.py](check_large_divisor_phase.py) | 分带截断、有限欧拉乘积、生成函数与逐层带符号展开 | [大约数分解](../notes/phases/large_divisor_phase.md) |

2026 年 12 月 12 日在 Python 3.14.2 下复跑，9 项全部通过。复查输出时请对准同一组筛点。例如 $X=10^7$ 的两份相位分解实验在 $y=5,z=31$ 下均有 111965 个候选，完整符号的加权均值约为 0.00040835。深筛程序的候选集另有定义。

部分实验使用固定的小筛点，部分直接代入有限 $X$。两类参数都可能尚未满足证明中的大小关系。程序不检查预印本定理、无穷尺度的误差或外部 Lean 工程。
