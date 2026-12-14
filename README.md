# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 本仓库研究能否在指定的差或和上，同时控制两个位置的素性。已整理出一套共同归约，逐目标的独立下界仍然缺失。

| 问题 | 必须覆盖的目标 | 现有平均估计的局限 |
|---|---|---|
| 孪生素数 | 在无界尺度上出现差恰为 2 的素数对 | 其他差值上的配对可以掩盖差 2 的缺失 |
| 强哥德巴赫 | 每个大于 2 的偶数都能写成两个素数之和 | 几乎所有偶数的结果仍允许有例外 |

## 现在研究什么

当前目标仍是孪生素数的固定差 2。[从 U 到 V 的检验](notes/current/twin_transfer_stop.md)已止损。右端有小素因子的部分可以消去，但一组改权对照表明，向右的短除数估计仍允许目标和改变一个主项量级。对照没有保留左端的精确公式，本结论只限制这组输入。

[两个截点与合数对的抵消](notes/current/twin_band.md)给出一组辅助和，正、负贡献各自至少为 $X\log X$ 量级，差有任意对数节省。真正决定孪生下界的另一项还未控制。该推导待独立复核。

[差 2 的带符号余项](notes/current/twin_projection.md)把未控制的部分集中到两端各有大素因子的合数对，并给出每个负项必须满足的两个因子条件。还缺这一范围内保留符号的独立下界。推导待复核。

[多个差值的比较](notes/current/fixed_gaps.md)证明了 $30,60,\ldots,2100$ 中至少有一个固定差出现无穷多次，仍未确定具体是哪一个。[清空差 2 的对照](notes/current/gap_relocation.md)用合数补点后保持区块内的同余计数，并定位相邻间距的变化。[完整性检验](notes/current/gap_cover.md)能发现这些补点，但最小误差仍由原有孪生对数决定。

暂停单靠调整筛点和筛权、压低同类尾部常数、增加乘积等式长度来求配对下界。保留这些方法在估计误收和构造反例时的用途。各项判断仅适用于相应的输入和推法。

## 方向 A · 暂存

[奇素数移位的真素因子闭合与幂次上界](notes/papers/shifted-closure/README.md) · [六页 PDF](notes/papers/shifted-closure/shifted-closure.pdf) · [LaTeX 源码](notes/papers/shifted-closure/shifted-closure.tex)

[收束记录与树容量界](notes/papers/shifted-closure/status.md)说明暂停原因。讨论稿 0.1 从闭合集本身出发，比较只看 $p+2$ 与同时看 $p\pm2$ 的差别。主定理、固定目标推论和模 35 的有限计算可独立阅读，证明待外部复核。

[后续研究 · 一般有限移位](notes/current/general_shifts.md)把规则推广到任意固定有限组非零整数移位。若目标素数不整除所有移位的最大公因数，漏点集有幂次节省与共同终点集有幂次节省等价。新推导用辅助素数替代模 35 的特殊估计，尚待独立复核。

## 阅读入口

| 想了解什么 | 从这里开始 |
|---|---|
| 两题各差哪条估计，下一步如何取舍 | [研究总纲](RESEARCH.md) · [统一归约](notes/core/unified_pairs.md) |
| 怎样检验一个新想法 | [当前研究与对照样本](notes/current/position_tests.md) · [反例与相位](notes/README.md#反例与相位) |
| 哪些路线暂停了，什么证据值得重开 | [按障碍查归档](notes/archive/README.md) · [乘法结构](notes/archive/multiplication.md) · [数值门槛](notes/archive/thresholds.md) |
| 找原稿、程序或数据 | [全部稿件](notes/README.md) · [校验与样本](checks/README.md) |

## 复算

在仓库根目录使用 Python 3.10 或以上版本，只需标准库。

~~~sh
python -B checks/validate_docs.py
python -B checks/run_all.py current
python -B checks/run_all.py --list
python -B checks/run_all.py
~~~

依次检查文档与索引、复算当前用到的对照、列出分组、运行全部有限校验。加 `-v` 可看计算过程。脚本不能验证渐近估计、外部论文或两项猜想。
