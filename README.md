# 孪生素数与强哥德巴赫猜想

**两个猜想均未证明。** 本仓库研究固定差与指定和上的素数配对，记录归约、反例模型、未证估计和可复算的有限样本。

| 问题 | 需要证明 | 平均估计可能漏掉什么 |
|---|---|---|
| 孪生素数 | 无界尺度上出现差恰为 2 的素数对 | 其他差值的配对再多，也可能漏掉差 2 |
| 强哥德巴赫 | 每个大于 2 的偶数都能写成两个素数之和 | 几乎所有偶数的结果仍允许有例外 |

## 从哪里读起

1. [研究总纲](RESEARCH.md)给出两题的共同归约、各自的缺口和判断新估计是否有效的方法。
2. [两个整数的例子](RESEARCH.md#1-用两个整数说明缺少的信息)展示一枚素数和一个半素数如何在 12 个筛项上得到完全相同的结果。
3. [方法审计与归档](notes/archive/README.md)按失败原因归类，列出重开各路线需要的新信息。
4. [全部研究稿件](notes/README.md)按问题索引原文。[校验索引](checks/README.md)按程序查找对应稿件和样本。

## 当前取舍

保留真实素数权下的[统一归约](notes/core/unified_pairs.md)，以及能检验输入是否充分的[联合反例](notes/models/joint_obstruction.md)。暂停仅靠调筛点、换筛权、细分因子层或改写能量来争取正下界。各项限制只适用于相应的假设，详见[逐条复核](notes/archive/route_limits.md)。现有结果没有排除所有筛法。

研究分支的差 2 稿件包括[局部奇偶数组](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/local_parity.md)和[因子交换](https://github.com/cdd1037/prime-pairs/blob/0ed7de1aa1d8a7c1a8d4850418b493cf7a7a6315/notes/core/factor_swap.md)。两稿保留为方法检验，渐近推导待独立复核。压低尾部能量常数的路线已暂停。

## 复算

在仓库根目录使用 Python 3.10 或以上版本，只需标准库。

~~~sh
python -B checks/validate_docs.py
python -B checks/run_all.py mainline
python -B checks/run_all.py
~~~

依次检查仓库索引与内部链接、常用样本、全部有限样本。后两条命令加 `-v` 可查看计算过程。`mainline` 是沿用的校验组名，不表示研究优先级。所有脚本通过也不能验证渐近估计或外部论文。
