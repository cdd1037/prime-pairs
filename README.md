# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 已知 $p$ 是素数，固定差 $2$ 或指定偶数和 $N$，能否利用两端的因子分解，判断 $p+2$ 或 $N-p$ 中有多少是素数？

[研究总纲](RESEARCH.md) · [专题与校验索引](checks/README.md)

## 当前判断

[同窗口的四格比较](notes/core/composite_pairs.md#8-当前筛法究竟能推出多大的净差额)说明，单独解决半素数配对的偏差问题仍不足以保证出现素数对。[两个筛点合用](notes/core/band_margin.md)给出了另一种比较。它算出哪类合数配对能改善下界，以及还缺多强的估计。所需的三个输入尚未同时得到。

[路线取舍](RESEARCH.md#哪些估计能改变结论)说明为什么暂停扩展周期模型和行内频率分析。[反射相关对照](notes/core/composite_pairs.md#7-完整反射相关能处理哪些筛素数)核对了 goldbach.tech 的证明如何处理本项目关心的配对。

从[统一归约](notes/core/unified_pairs.md)可追溯两题的共同结构。[合数配对](notes/core/composite_pairs.md)给出精确差额，[乘积直线](notes/core/product_lines.md)解释半素数配对中的未知偏差。历史稿保留当时的判断。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行主线校验。

~~~powershell
python checks/run_all.py mainline
~~~

省略组名可运行全部校验，加 `-v` 查看计算明细。脚本只核对有限样本、恒等式与数值界。
