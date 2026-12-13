# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 这里记录固定差 $2$ 与指定偶数和 $N$ 的研究推导、反例模型和有限校验。渐近估计待独立复核。

| 想了解什么 | 从哪里读起 |
|---|---|
| 两个问题各缺哪一步 | [研究总纲](RESEARCH.md) |
| 在精确差与指定和上能算出多少合数误收 | [欧拉函数与大公因子](notes/core/totient_hits.md) · [多次命中](notes/core/totient_multiple.md) |
| 固定差 2 的估计还差多少 | [对数平均](notes/core/twin_log_average.md) · [真因子和的门槛](notes/core/twin_proper_divisors.md) · [半素数超额的抵消](notes/core/twin_joint_balance.md) |
| 一端已是素数，怎样判断另一端 | [二次型表示数](notes/core/split_norms.md) |
| 两端都是合数时能推回多少信息 | [合数配对](notes/core/composite_pairs.md) |
| 哪些方法已暂停，什么条件下值得重开 | [归档索引](notes/archive/README.md) |
| 如何复算某条恒等式或数值界 | [专题与校验索引](checks/README.md) |

对精确差 2 和每个充分大的偶数和，研究稿给出了放宽条件后的配对下界。一端为素数，另一端不被任何素数的平方整除，且有 1、2、4、8 或 16 个指定的二次型表示。在这组条件下，只有 **1 个表示** 的情形对应素数对，五类合计的下界无法保证这一类出现。

## 复算

在仓库根目录使用 Python 3.10+，只需标准库。

~~~powershell
python checks/run_all.py mainline
python checks/run_all.py
~~~

第一条运行主线校验，第二条运行全部专题，含归档稿件的校验。加 `-v` 查看计算过程。有限校验不验证渐近证明。
