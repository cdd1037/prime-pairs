# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 已知 $p$ 是素数，固定差 $2$ 或指定偶数和 $N$，能否利用两端的因子分解，判断 $p+2$ 或 $N-p$ 中有多少是素数？

[研究总纲](RESEARCH.md) · [专题与校验索引](checks/README.md)

## 当前判断

先做[路线取舍与止损检验](RESEARCH.md#路线取舍与止损检验)。对每个猜想分别问，哪怕这一步取得理想结果，与已有估计合用能否推出所需的素数配对？若仍允许零配对，就暂停单独推进，写明缺少的输入。

[陈氏换位与莫比乌斯符号](notes/core/parity_switch.md)给出一条条件性路线，关键估计尚未证明。[平均值检验](notes/core/parity_switch.md#7-消去目标配对数后的门槛)排除了一种简化做法。消去素数对计数后的下界无法单独覆盖全部大偶数。差 2 不受这项检验限制，但现有均值估计精度不足。两侧均暂停推进。

[同窗口的四格比较](notes/core/composite_pairs.md#8-当前筛法究竟能推出多大的净差额)和[两个筛点合用](notes/core/band_margin.md)保留作检验工具。暂停细分因子区间和频段。

从[统一归约](notes/core/unified_pairs.md)可追溯两题的共同结构。[合数配对](notes/core/composite_pairs.md)给出精确差额，[乘积直线](notes/core/product_lines.md)解释半素数配对中的未知偏差。历史稿保留当时的判断。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行主线校验。

~~~powershell
python checks/run_all.py mainline
~~~

省略组名可运行全部校验，加 `-v` 查看计算明细。脚本只核对有限样本、恒等式与数值界。
