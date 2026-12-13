# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 已知 $p$ 是素数，固定差 $2$ 或指定偶数和 $N$，能否利用两端的因子分解，判断 $p+2$ 或 $N-p$ 中有多少是素数？

[研究总纲](RESEARCH.md) · [专题与校验索引](checks/README.md)

## 从哪里读起

1. [统一归约](notes/core/unified_pairs.md)把两题写成同一列系数的自相关与自卷积。[四部分分解](notes/core/mixed_terms.md)说明为什么不能舍去两端都是过筛合数的部分。
2. [合数配对](notes/core/composite_pairs.md)给出精确差额。提高筛点时，删掉的合数贡献与扣减量的变化相等。
3. [乘积方程](notes/core/product_lines.md)把问题化为逐行计数。在 $X=10^7$ 的[跨行实验](notes/core/shared_labels.md)里，禁止把带不超过 97 的素因子的大因子标为素数后，外部次数逐项允许误差 1 仍能保证两题内区各有半素数配对，误差 2 则允许同时零重合。
4. [分块均方反例](notes/core/shared_labels.md#6-分块均方精度仍允许两题同时零重合)把标记集中在一个素数的倍数上。[周期标记](notes/core/periodic_labels.md)量化这种集中能损失多少重合。[真实素性偏差](notes/core/residual_pairs.md)算出提高筛点带来的修正。[行内频率分析](notes/core/row_spectrum.md)进一步分离可估计的小分母频段，其余频段仍缺下界。

[反射相关对照](notes/core/composite_pairs.md#7-完整反射相关能处理哪些筛素数)检查 goldbach.tech 的估计能否用于双端筛选。

[联合筛法](notes/sieve/joint_sieve.md)和[连续指数模型](notes/sieve/model_summary.md)汇总此前的条件与界。历史稿保留当时的判断。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行主线校验。

~~~powershell
python checks/run_all.py mainline
~~~

省略组名可运行全部校验，加 `-v` 查看计算明细。脚本只核对有限样本、恒等式与数值界。
