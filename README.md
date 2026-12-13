# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 已知 $p$ 是素数，固定差 $2$ 或指定偶数和 $N$，能否利用两端的因子分解，判断 $p+2$ 或 $N-p$ 中有多少是素数？

[研究总纲](RESEARCH.md) · [专题与校验索引](checks/README.md)

## 当前判断

最新的[结式检验](notes/core/pair_resultant.md)把两题的零配对假设转化为同一个非零整数构造。整除下界和大小上界可以比较，但直接取幂会同时放大两边，尚未产生矛盾。判断下一步是否值得做，关键在于能否独立证明额外的整除量。

[改变系数的检验](notes/core/exceptional_coefficients.md#6-把试除加深到固定次幂)已暂停。研究 $p+aq=N$ 和 $p=aq-2$ 时，若 $a=1$ 没有表示，许多个 $a>1$ 的表示数必须偏高。加深试除能排除先前的替代模型，但另一套标记可以通过试除、保持窗口总数，仍令目标行清零。两套模型保留的条件不同，均允许合数入选。

[陈氏换位与莫比乌斯符号](notes/core/parity_switch.md)已按[止损检验](RESEARCH.md#路线取舍与止损检验)暂停。原条件仍未证明，消去配对数后的简化下界无法单独覆盖全部大偶数。

[同窗口的四格比较](notes/core/composite_pairs.md#8-当前筛法究竟能推出多大的净差额)和[两个筛点合用](notes/core/band_margin.md)保留作检验工具。暂停细分因子区间和频段。

从[统一归约](notes/core/unified_pairs.md)可追溯两题的共同结构。[合数配对](notes/core/composite_pairs.md)给出精确差额，[乘积直线](notes/core/product_lines.md)解释半素数配对中的未知偏差。历史稿保留当时的判断。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行主线校验。

~~~powershell
python checks/run_all.py mainline
~~~

省略组名可运行全部校验，加 `-v` 查看计算明细。脚本只核对有限样本、恒等式与数值界。
