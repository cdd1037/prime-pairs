# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 已知 $p$ 是素数，固定差 $2$ 或指定偶数和 $N$，能否利用两端的因子分解，判断 $p+2$ 或 $N-p$ 中有多少是素数？

[研究总纲](RESEARCH.md) · [专题与校验索引](checks/README.md)

## 当前判断

[固定差 2 的合数下界](notes/core/twin_composite_bound.md)按原单位只能保证至少 $-3.522+o(1)$，尚未达到[充分条件](notes/core/twin_signed_sum.md#4-从放宽的首端回到素数)要求的 $-0.020$。对照模型保留了单端整除统计，仍可让素数配对量为零。暂停单靠这些统计推出正性。

[模 421 下共用一个素数的差与和](notes/core/restricted_pairs.md)给出一个部分结果。对几乎所有偶数，可在受限表示中让一个加数还有间距有界的素数邻点。所得间距是 421 的倍数。若强制差为 2 并要求三个素数都通过过滤，有 8 个模 2526 的偶数类必然无解。暂停用这个共同条件同时处理两题。

[幂剩余检验](notes/core/power_residues.md)用一组小模数识别两端的高次素数幂。扣减后只要严格为正，就能确认真素数对。它也可能误删真配对。目前缺少完整相关和非零的证明，以及两端同时受限时的偏差上界。

[跨行行列式](notes/core/cross_determinant.md)的交错求和确实增加了整除重数，但增量与删掉的因子在主项上相抵，行列式绝对值也不随目标改变。与[逐行多项式](notes/core/pair_resultant.md#4-逐行多项式能否只放大一段重数)一并暂停。保留[大模数估计](notes/core/cross_determinant.md#2-大素数模数上的非零差)，它扩大了可计算的范围，仍未给出素数对的正下界。

[改变系数的检验](notes/core/exceptional_coefficients.md#6-把试除加深到固定次幂)已暂停。研究 $p+aq=N$ 和 $p=aq-2$ 时，若 $a=1$ 没有表示，许多个 $a>1$ 的表示数必须偏高。加深试除能排除先前的替代模型，但另一套标记可以通过试除、保持窗口总数，仍令目标行清零。两套模型保留的条件不同，均允许合数入选。

[两次使用莫比乌斯符号的陈氏换位](notes/core/parity_switch.md)仍暂停。原条件未证明，消去配对数后的简化下界无法单独覆盖全部大偶数。

[同窗口的四格比较](notes/core/composite_pairs.md#8-当前筛法究竟能推出多大的净差额)和[两个筛点合用](notes/core/band_margin.md)保留作检验工具。暂停细分因子区间和频段。

从[统一归约](notes/core/unified_pairs.md)可追溯两题的共同结构。[合数配对](notes/core/composite_pairs.md)给出精确差额，[乘积直线](notes/core/product_lines.md)解释半素数配对中的未知偏差。历史稿保留当时的判断。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行主线校验。

~~~powershell
python checks/run_all.py mainline
~~~

省略组名可运行全部校验，加 `-v` 查看计算明细。脚本只核对有限样本、恒等式与数值界。
